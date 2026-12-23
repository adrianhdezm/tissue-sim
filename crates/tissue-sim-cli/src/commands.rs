//! Implementation of the `run`, `sweep`, `figures` and `summarize` commands.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use serde::Serialize;
use serde_json::{Value, json};
use tissue_sim_core::analysis::{LogFit, fit_log10, mean_std};
use tissue_sim_core::correlation;
use tissue_sim_core::{
    AnalysisConfig, CellType, CellTypes, Initializer, Project, SimulationError, SimulationSnapshot,
};

use crate::export::{self, Crop, Table};
use crate::figures::{FitLine, LogTimePlot, Marker, Panel, Series, panel_grid_svg};
use crate::three_d;

/// CLI error: configuration problems or I/O failures.
#[derive(Debug)]
pub enum CliError {
    Simulation(SimulationError),
    Io(String),
    Usage(String),
}

impl std::fmt::Display for CliError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            CliError::Simulation(e) => write!(f, "{e}"),
            CliError::Io(e) => write!(f, "{e}"),
            CliError::Usage(e) => write!(f, "{e}"),
        }
    }
}

impl From<SimulationError> for CliError {
    fn from(e: SimulationError) -> Self {
        CliError::Simulation(e)
    }
}

impl From<io::Error> for CliError {
    fn from(e: io::Error) -> Self {
        CliError::Io(e.to_string())
    }
}

pub type Result<T> = std::result::Result<T, CliError>;

fn io_at(path: &Path) -> impl FnOnce(io::Error) -> CliError + '_ {
    move |e| CliError::Io(format!("{}: {e}", path.display()))
}

/// Implementation conventions recorded in every run's metadata.
pub const CONVENTIONS: &[&str] = &[
    "1 MCS = attempts_per_site_per_mcs x width x height copy attempts; null moves count",
    "Proposal: uniform random target site, uniform random neighbour direction (same neighbourhood as H)",
    "Acceptance: T>0 Metropolis exp(-dH/T); T=0 rule 1 / 0.5 / 0 for dH <0 / =0 / >0 (|dH|<=1e-9 counts as 0)",
    "Hamiltonian bonds: unordered neighbour pairs counted once, all weights 1; same-cell pairs contribute 0",
    "Area constraint: lambda*(a-A)^2 for every non-medium cell, including disappeared cells (a=0)",
    "No connectivity constraint; cell disappearance permitted and counted",
    "RNG: ChaCha8 seeded via SeedableRng::seed_from_u64(seed); exp from libm",
    "Annealing: measurements/snapshots taken on a copy annealed for annealing_mcs at T=0 with an independent RNG; the primary run continues unannealed",
    "Boundary length: Cauchy-Crofton weighted 8-neighbour pair count (axial pi/8, diagonal pi/(8 sqrt 2)), independent of the Hamiltonian neighbourhood",
    "Initial condition: jittered rectangular tiling of a square aggregate, homotypic equilibration, exact-count random typing, clock reset to t=0",
];

/// Added to [`CONVENTIONS`] for projects that set `initialization.region`.
pub const REGION_CONVENTION: &str = "Initial region: the aggregate tiles initialization.region instead of the centred square; rows = round(sqrt(N h / w))";

/// Added to [`CONVENTIONS`] for projects that set `initialization.scatter`.
pub const SCATTER_CONVENTION: &str = "Initial condition (scatter): cubic cells of a grid group at the centres of an n^d grid, then rods (sites within radius of a random segment, sites already claimed kept), then cubic cells at random positions on free sites; no equilibration or typing; clock starts at t=0";

/// Added to [`CONVENTIONS`] for projects with persistence or dendrites.
pub const MOTILITY_CONVENTIONS: &[&str] = &[
    "Frozen types: copies into or out of a frozen cell's sites are rejected before dH is computed",
    "Persistence: dH += -mu cos(alpha) for the gaining cell (and +mu cos(alpha) for the losing cell with retraction), alpha the angle between the cell's polarity and the copy direction; polarity = centre displacement over the last interval, mu = max exp(-decay (1 - cos beta))",
    "Dendrites: each bundle of a dendritic cell grows one site per MCS along its direction; a copy taking from the cell a site within the 3^d box of one of its bundle sites is rejected; dH -= E for a copy of the cell into such a site",
];

/// Added to [`CONVENTIONS`] for projects with a morphogenesis block.
pub const MORPHOGENESIS_CONVENTIONS: &[&str] = &[
    "Morphogenesis: biology runs once per whole MCS of the run (never during equilibration or annealing), in the order domain growth, RD, SAM, differentiation, growth/division",
    "Domain: copies into sites at distal distance >= the domain length are rejected before dH is computed (no acceptance draw)",
    "Haptotaxis: H += -sum over sites of mu(type) * SAM(site); dH = -(mu_new - mu_old) * SAM(target)",
    "RD: forward Euler, 5-point Laplacian, no-flux edges, only rows inside the domain / active zone integrated; bilinear sampling at site centres; initial state u*, v* times (1 + noise U(-1,1)) from the run RNG at t=0",
    "Differentiation: mean activator over a cell's sites >= threshold; division: at area >= 2 A, BFS from a random boundary site, the first floor(area/2) sites form the daughter",
];

/// The conventions recorded for `project`.
fn conventions(project: &Project) -> Vec<&'static str> {
    let mut all = CONVENTIONS.to_vec();
    if project.simulation.initialization.region.is_some() {
        all.push(REGION_CONVENTION);
    }
    if project.simulation.initialization.scatter.is_some() {
        all.push(SCATTER_CONVENTION);
    }
    if project.simulation.morphogenesis.is_some() {
        all.extend_from_slice(MORPHOGENESIS_CONVENTIONS);
    }
    if project.simulation.persistence.is_some() || project.simulation.dendrites.is_some() {
        all.extend_from_slice(MOTILITY_CONVENTIONS);
    }
    all
}

/// Wall-clock statistics of a run.
#[derive(Debug, Clone, Serialize)]
pub struct Performance {
    pub initialization_seconds: f64,
    pub equilibration_attempts: u64,
    pub sorting_seconds: f64,
    pub sorting_attempts: u64,
    pub attempts_per_second: f64,
    pub measurement_seconds: f64,
    pub samples: usize,
    pub total_seconds: f64,
}

/// Prints progress lines to stderr at most every `interval` seconds.
struct Progress {
    label: String,
    last: Instant,
    interval: f64,
}

impl Progress {
    fn new(label: String, interval: f64) -> Self {
        Self {
            label,
            last: Instant::now(),
            interval,
        }
    }
    fn report(&mut self, force: bool, message: impl FnOnce() -> String) {
        if force || self.last.elapsed().as_secs_f64() >= self.interval {
            eprintln!("[{}] {}", self.label, message());
            self.last = Instant::now();
        }
    }
}

/// Prepares an output directory; refuses to overwrite a non-empty one unless `force`.
pub fn prepare_output(dir: &Path, force: bool) -> Result<()> {
    if dir.exists() && fs::read_dir(dir).map_err(io_at(dir))?.next().is_some() && !force {
        return Err(CliError::Usage(format!(
            "output directory {} is not empty (use --force to overwrite)",
            dir.display()
        )));
    }
    fs::create_dir_all(dir.join("snapshots")).map_err(io_at(dir))?;
    fs::create_dir_all(dir.join("figures")).map_err(io_at(dir))?;
    Ok(())
}

/// Result of one project run.
#[derive(Debug, Clone)]
pub struct RunOutcome {
    pub seed: u64,
    pub annealed: Table,
    pub fits: Fits,
}

/// Runs `project` and writes every output into `dir`.
pub fn run_project(project: &Project, dir: &Path, quiet: bool) -> Result<RunOutcome> {
    project.validate()?;
    let started = Instant::now();
    let seed = project.simulation.seed;
    let mut progress = Progress::new(
        format!("{} seed {seed}", project.name),
        if quiet { f64::INFINITY } else { 5.0 },
    );
    let project_path = dir.join("project.yaml");
    let mut init = match &project.simulation.initialization.pif {
        // A PIF initial condition: copied into the run directory, which the saved project
        // then names, so the run directory is self-contained.
        Some(pif) => {
            let source = Path::new(pif);
            let text = fs::read_to_string(source).map_err(io_at(source))?;
            let copy = dir.join("initial.pif");
            fs::write(&copy, &text).map_err(io_at(&copy))?;
            let mut saved = project.clone();
            saved.simulation.initialization.pif = Some("initial.pif".into());
            fs::write(&project_path, saved.to_yaml()).map_err(io_at(&project_path))?;
            let sim = &project.simulation;
            let layout = tissue_sim_core::pif::parse(&text, &sim.geometry(), &sim.types())?;
            Initializer::from_layout(sim.clone(), layout)?
        }
        None => {
            fs::write(&project_path, project.to_yaml()).map_err(io_at(&project_path))?;
            // Initial condition (tiling + homotypic equilibration + typing).
            Initializer::new(project.simulation.clone())?
        }
    };
    let chunk = project.simulation.attempts_per_mcs() * 10;
    while !init.advance(chunk) {
        progress.report(false, || {
            format!("equilibration {:5.1}%", 100.0 * init.progress())
        });
    }
    let mut sim = init.finish();
    let three_d = project.simulation.is_3d();
    let mut last_volume: Option<(u64, SimulationSnapshot)> = None;
    let initialization_seconds = started.elapsed().as_secs_f64();
    progress.report(!quiet, || {
        format!("initial condition ready in {initialization_seconds:.1} s")
    });

    let protocol = &project.protocol;
    let times = protocol.sample_times();
    let (mut raw, mut annealed) = (Vec::new(), Vec::new());
    let mut morphogenesis = Vec::new();
    let mut biology = Vec::new();
    let mut field_snapshots: Vec<FieldSnapshot> = Vec::new();
    let mut snapshots: Vec<(u64, SimulationSnapshot, SimulationSnapshot)> = Vec::new();
    // Type–type correlation, for projects with more than one cell type.
    let correlate = project.simulation.types().len() > 1;
    let (mut correlation_raw, mut correlation_annealed) = (Vec::new(), Vec::new());
    let (mut sorting_seconds, mut measurement_seconds) = (0.0, 0.0);
    let end = protocol.simulation_mcs as f64;
    for &t in &times {
        let t0 = Instant::now();
        sim.run_until_mcs(t);
        sorting_seconds += t0.elapsed().as_secs_f64();

        let t1 = Instant::now();
        let copy = sim.annealed(protocol.annealing_mcs);
        raw.push(sim.measurements());
        annealed.push(copy.measurements());
        if correlate {
            let r = correlation::DEFAULT_MAX_DISTANCE;
            correlation_raw.push((t, correlation::type_correlation(&sim, r)));
            correlation_annealed.push((t, correlation::type_correlation(&copy, r)));
        }
        if let Some(m) = sim.morphogenesis() {
            morphogenesis.push(m);
        }
        if let Some(b) = sim.biology() {
            biology.push(b);
        }
        if protocol.snapshot_mcs.contains(&t) && !sim.field_names().is_empty() {
            let fields = sim
                .field_names()
                .into_iter()
                .filter_map(|name| {
                    let values = sim.field(&name)?;
                    // 3D: the middle layer, as for the lattice snapshots.
                    let c = sim.config();
                    let plane = c.width as usize * c.height as usize;
                    let start = (c.depth as usize / 2) * plane;
                    Some((name, values[start..start + plane].to_vec()))
                })
                .collect();
            field_snapshots.push((t, fields));
        }
        if protocol.snapshot_mcs.contains(&t) {
            let (r, a) = (sim.snapshot(), copy.snapshot());
            for (tag, s) in [("raw", &r), ("annealed", &a)] {
                three_d::write_snapshot(&three_d::snapshot_path(dir, t, tag, three_d), s)?;
                if three_d {
                    three_d::write_slices(dir, t, tag, s)?;
                }
            }
            // Figures show the middle layer of a 3D lattice.
            snapshots.push((t, r.mid_layer(), a.mid_layer()));
            if three_d {
                last_volume = Some((t, r));
            }
        }
        measurement_seconds += t1.elapsed().as_secs_f64();
        progress.report(false, || {
            let rate = sim.attempts() as f64 / sorting_seconds.max(1e-9);
            let eta = (end - t as f64) * sim.attempts_per_mcs() as f64 / rate;
            format!(
                "t = {t:>6} MCS ({:5.1}%), {:.1} M attempts/s, ETA {:.0} s",
                100.0 * t as f64 / end,
                rate / 1e6,
                eta
            )
        });
    }

    let types = project.simulation.types();
    export::write_measurements_csv(&dir.join("measurements_raw.csv"), &types, &raw)
        .map_err(io_at(dir))?;
    export::write_measurements_csv(&dir.join("measurements_annealed.csv"), &types, &annealed)
        .map_err(io_at(dir))?;
    if correlate {
        let n = correlation::distances(
            project.simulation.geometry().dims(),
            correlation::DEFAULT_MAX_DISTANCE,
        );
        for (name, rows) in [
            ("type_correlation_raw.csv", &correlation_raw),
            ("type_correlation_annealed.csv", &correlation_annealed),
        ] {
            let path = dir.join(name);
            export::write_correlation_csv(&path, n, rows).map_err(io_at(&path))?;
        }
    }
    if !biology.is_empty() {
        let path = dir.join("biology.csv");
        export::write_biology_csv(&path, &biology).map_err(io_at(&path))?;
    }
    if !morphogenesis.is_empty() {
        let path = dir.join("morphogenesis.csv");
        export::write_morphogenesis_csv(&path, &morphogenesis).map_err(io_at(&path))?;
        write_morphogenesis_figure(dir, project, &snapshots, &field_snapshots)?;
    }

    let performance = Performance {
        initialization_seconds,
        equilibration_attempts: sim.equilibration_attempts(),
        sorting_seconds,
        sorting_attempts: sim.attempts(),
        attempts_per_second: sim.attempts() as f64 / sorting_seconds.max(1e-9),
        measurement_seconds,
        samples: times.len(),
        total_seconds: started.elapsed().as_secs_f64(),
    };
    let metadata = json!({
        "software": "TissueSim",
        "version": tissue_sim_core::VERSION,
        "git_commit": env!("TISSUE_SIM_GIT_COMMIT"),
        "project": project.name,
        "reference": project.reference,
        "seed": seed,
        "attempts_per_mcs": sim.attempts_per_mcs(),
        "lattice": lattice_record(project, &sim),
        "sample_times_mcs": times,
        "final_state_hash": format!("{:016x}", sim.state_hash()),
        "conventions": conventions(project),
        "performance": performance,
        "platform": { "os": std::env::consts::OS, "arch": std::env::consts::ARCH },
    });
    export::write_json(&dir.join("metadata.json"), &metadata).map_err(io_at(dir))?;

    let fits = write_figures(
        dir,
        project,
        &Table::from_measurements(&types, &raw),
        &Table::from_measurements(&types, &annealed),
        &snapshots,
    )?;
    if let Some(last) = &last_volume {
        three_d::write_figures(dir, project, last)?;
    }
    progress.report(!quiet, || {
        format!(
            "done in {:.1} s ({:.1} M attempts/s); outputs in {}",
            started.elapsed().as_secs_f64(),
            performance.attempts_per_second / 1e6,
            dir.display()
        )
    });
    Ok(RunOutcome {
        seed,
        annealed: Table::from_measurements(&types, &annealed),
        fits,
    })
}

/// The lattice and neighbourhood a run used (`metadata.json`, key `lattice`).
fn lattice_record(project: &Project, sim: &tissue_sim_core::Simulation) -> Value {
    let c = &project.simulation;
    let b = c.boundary_condition;
    json!({
        "width": c.width,
        "height": c.height,
        "depth": c.depth,
        "dimension": if c.is_3d() { 3 } else { 2 },
        "boundary_condition": { "x": b.x, "y": b.y, "z": b.z },
        "neighbor_order": c.bond_order(),
        "proposal_neighbor_order": c.proposal_order(),
        "neighbor_lookup": if sim.uses_neighbor_table() { "table" } else { "offsets" },
        "neighbor_memory_bytes": sim.neighbor_memory(),
        "initial_condition": c.initialization.kind(),
    })
}

/// Fields sampled at every lattice site at one snapshot time.
type FieldSnapshot = (u64, Vec<(String, Vec<f64>)>);

/// Writes a PNG per field and snapshot time (`snapshots/tNNNNN_<field>.png`, black = the
/// largest value of that field over all snapshots) and `figures/morphogenesis.svg`: one
/// row per snapshot time with the cells, SAM and activator side by side (the layout of
/// Izaguirre et al. 2004, Fig. 2).
fn write_morphogenesis_figure(
    dir: &Path,
    project: &Project,
    snapshots: &[(u64, SimulationSnapshot, SimulationSnapshot)],
    fields: &[FieldSnapshot],
) -> Result<()> {
    let mut ranges: Vec<(&str, f64, f64)> = Vec::new();
    for (_, list) in fields {
        for (name, values) in list {
            let (lo, hi) = values
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| {
                    (a.min(v), b.max(v))
                });
            match ranges.iter_mut().find(|r| r.0 == *name) {
                Some(r) => (r.1, r.2) = (r.1.min(lo), r.2.max(hi)),
                None => ranges.push((name, lo, hi)),
            }
        }
    }
    let scale = 2;
    let mut panels = Vec::new();
    let mut columns = 1;
    for (t, raw, _) in snapshots {
        let crop = Crop::full(raw);
        let (w, h, rgb) = export::render_rgb(raw, crop, scale, true);
        let png = export::encode_png(w, h, &rgb)?;
        let mut row = vec![Panel {
            label: format!("cells, t = {t} MCS"),
            png,
            width: w,
            height: h,
        }];
        if let Some((_, list)) = fields.iter().find(|(ft, _)| ft == t) {
            for wanted in ["sam", "activator"] {
                let Some((name, values)) = list.iter().find(|(n, _)| *n == wanted) else {
                    continue;
                };
                let &(_, lo, hi) = ranges.iter().find(|r| r.0 == *name).expect("range");
                let (w, h, rgb) = export::render_field(
                    values, raw.width, raw.height, crop, scale, lo, hi, raw.hex,
                );
                let png = export::encode_png(w, h, &rgb)?;
                let path = dir.join(format!("snapshots/t{t:05}_{name}.png"));
                fs::write(&path, &png).map_err(io_at(&path))?;
                row.push(Panel {
                    label: format!("{}, t = {t} MCS", if *name == "sam" { "SAM" } else { name }),
                    png,
                    width: w,
                    height: h,
                });
            }
        }
        columns = columns.max(row.len());
        panels.extend(row);
    }
    let caption: Vec<String> = ranges
        .iter()
        .map(|(name, lo, hi)| format!("{name}: white = {lo:.3}, black = {hi:.3}"))
        .chain([format!(
            "{}: {}x{} lattice, seed {}; dark cells = condensing, light cells = non-condensing",
            project.name,
            project.simulation.width,
            project.simulation.height,
            project.simulation.seed
        )])
        .collect();
    let svg = panel_grid_svg(
        &format!("{}: cells, SAM and activator", project.name),
        &panels,
        columns,
        180.0,
        &caption,
    );
    let path = dir.join("figures/morphogenesis.svg");
    fs::write(&path, svg).map_err(io_at(&path))?;
    Ok(())
}

/// Logarithmic fits requested by `analysis.log_fits`, keyed by measurement column (in
/// the order of the project). Empty when the project requests no fits.
pub type Fits = Vec<(String, Option<LogFit>)>;

fn fits_of(project: &Project, table: &Table) -> Fits {
    let Some(config) = &project.analysis.log_fits else {
        return Vec::new();
    };
    let t = table.column("mcs").unwrap_or_default();
    let [lo, hi] = config.range_mcs;
    config
        .columns
        .iter()
        .map(|name| {
            let y = table.column(name).unwrap_or_default();
            (name.clone(), fit_log10(&t, &y, lo as f64, hi as f64))
        })
        .collect()
}

fn fits_json(fits: &Fits) -> Value {
    Value::Object(
        fits.iter()
            .map(|(k, f)| (k.clone(), serde_json::to_value(f).unwrap()))
            .collect(),
    )
}

fn fit_of<'a>(fits: &'a Fits, column: &str) -> Option<&'a LogFit> {
    fits.iter()
        .find(|(k, _)| k == column)
        .and_then(|(_, f)| f.as_ref())
}

/// One boundary-fraction series of the figures: column, label, marker, colour.
type BoundarySeries = (String, String, Marker, &'static str);

/// Short names of the cell types for figure labels: first letters if they are distinct
/// (`d`, `l` for the default types), else the full names.
fn short_type_names(types: &CellTypes) -> Vec<String> {
    let names = types.names();
    let initials: Vec<String> = names
        .iter()
        .map(|n| n.chars().next().map(String::from).unwrap_or_default())
        .collect();
    let distinct = initials
        .iter()
        .enumerate()
        .all(|(i, a)| initials[..i].iter().all(|b| a != b));
    if distinct { initials } else { names.to_vec() }
}

/// Colours of homotypic series, by declaration order (dark, light, …).
const HOMOTYPIC_COLOURS: [&str; 6] = ["#111", "#555", "#1f77b4", "#2ca02c", "#9467bd", "#8c564b"];
/// Colours of heterotypic series.
const HETEROTYPIC_COLOURS: [&str; 6] = [
    "#c0392b", "#e67e22", "#d35400", "#e84393", "#b8860b", "#16a085",
];

/// The internal (heterotypic, then homotypic) and edge (type–medium) boundary-fraction
/// series of `types`.
fn boundary_series(types: &CellTypes) -> (Vec<BoundarySeries>, Vec<BoundarySeries>) {
    let short = short_type_names(types);
    let name = |t: CellType| types.name(t).to_owned();
    let marker = |i: usize| {
        if i % 2 == 0 {
            Marker::FilledSquare
        } else {
            Marker::OpenSquare
        }
    };
    let colour = |i: usize| HOMOTYPIC_COLOURS[i % HOMOTYPIC_COLOURS.len()];
    let (mut hetero, mut homo, mut edge) = (Vec::new(), Vec::new(), Vec::new());
    for (a, b) in tissue_sim_core::measurements::boundary_categories(types) {
        let (i, j) = (a.index() - 1, b.index());
        let column = format!("fraction_{}_{}", name(a), name(b));
        if b == CellType::Medium {
            edge.push((column, format!("{}-medium", name(a)), marker(i), colour(i)));
        } else if a == b {
            let label = format!("{} homotypic ({}-{})", name(a), short[i], short[i]);
            homo.push((column, label, marker(i), colour(i)));
        } else {
            let label = format!("heterotypic ({}-{})", short[i], short[j - 1]);
            let c = HETEROTYPIC_COLOURS[hetero.len() % HETEROTYPIC_COLOURS.len()];
            hetero.push((column, label, Marker::Triangle, c));
        }
    }
    hetero.extend(homo);
    (hetero, edge)
}

/// The contact energies of the figure captions: `J(d,d)=… J(d,l)=… J(l,l)=… J(d,M)=…
/// J(l,M)=…` for the default types (homotypic and heterotypic pairs in row order, then
/// the medium pairs).
fn contact_energies(project: &Project) -> String {
    let s = &project.simulation;
    let types = s.types();
    let short = short_type_names(&types);
    let label = |t: CellType| {
        if t == CellType::Medium {
            "M".to_owned()
        } else {
            short[t.index() - 1].clone()
        }
    };
    let mut parts = Vec::new();
    for a in types.biological() {
        for b in types.biological().filter(|b| *b >= a) {
            parts.push((a, b));
        }
    }
    parts.extend(types.biological().map(|t| (t, CellType::Medium)));
    parts
        .iter()
        .map(|&(a, b)| {
            format!(
                "J({},{})={}",
                label(a),
                label(b),
                s.adhesion_matrix.get(a, b)
            )
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn series(
    table: &Table,
    column: &str,
    label: &str,
    marker: Marker,
    colour: &'static str,
) -> Series {
    let t = table.column("mcs").unwrap_or_default();
    let v = table.column(column).unwrap_or_default();
    Series {
        label: label.into(),
        points: t.into_iter().zip(v).collect(),
        marker,
        colour,
        opacity: 1.0,
    }
}

/// Writes `fits.json` (if the project requests fits), the lattice snapshot grid and the
/// boundary-fraction plots (annealed and raw) into `dir/figures`.
pub fn write_figures(
    dir: &Path,
    project: &Project,
    raw: &Table,
    annealed: &Table,
    snapshots: &[(u64, SimulationSnapshot, SimulationSnapshot)],
) -> Result<Fits> {
    let fits = fits_of(project, annealed);
    let raw_fits = fits_of(project, raw);
    let fits_path = dir.join("fits.json");
    match &project.analysis.log_fits {
        Some(config) => export::write_json(
            &fits_path,
            &json!({
                "model": "y = intercept + slope * log10(t / MCS)",
                "range_mcs": config.range_mcs,
                "series": "annealed",
                "annealed": fits_json(&fits),
                "raw": fits_json(&raw_fits),
                "seed": project.simulation.seed,
            }),
        )
        .map_err(io_at(dir))?,
        None if fits_path.exists() => fs::remove_file(&fits_path).map_err(io_at(&fits_path))?,
        None => {}
    }

    let s = &project.simulation;
    let params = format!(
        "{}: {} cells, {} lattice, T = {}, lambda = {}, A = {}, {}, seed {}",
        project.name,
        s.planned_cell_count(),
        s.size_label(),
        s.temperature,
        s.lambda_area,
        s.target_cell_area,
        contact_energies(project),
        s.seed
    );
    let (internal, edge) = boundary_series(&s.types());
    let t_max = project.protocol.simulation_mcs as f64;
    let annealing = project.protocol.annealing_mcs;
    for (table, tag, f) in [(annealed, "", &fits), (raw, "_raw", &raw_fits)] {
        let state = if tag.is_empty() {
            format!("after {annealing} T=0 annealing MCS")
        } else {
            "raw (unannealed)".to_owned()
        };
        let mut fit_lines = Vec::new();
        let mut caption = vec!["t = 0 not shown (log axis).".to_owned()];
        if let Some(config) = &project.analysis.log_fits {
            caption[0] = format!(
                "Lines: log fits over [{}, {}] MCS. t = 0 not shown (log axis).",
                config.range_mcs[0], config.range_mcs[1]
            );
        }
        for (column, label, _, colour) in &internal {
            if let Some(fit) = fit_of(f, column) {
                fit_lines.push(FitLine { fit: *fit, colour });
                caption.push(format!(
                    "{label}: {:.4} + {:.4} log10 t, R^2 = {:.3} (n = {})",
                    fit.intercept, fit.slope, fit.r_squared, fit.observations
                ));
            }
        }
        caption.push(params.clone());
        let plot_internal = LogTimePlot {
            title: format!("Internal boundary length, {state}"),
            y_label: "boundary length / total".into(),
            series: internal
                .iter()
                .map(|(column, label, marker, colour)| {
                    series(table, column, label, *marker, colour)
                })
                .collect(),
            fits: fit_lines,
            t_max,
            caption,
        };
        let plot_edge = LogTimePlot {
            title: format!("Edge boundary length, {state}"),
            y_label: "boundary length / total".into(),
            series: edge
                .iter()
                .map(|(column, label, marker, colour)| {
                    series(table, column, label, *marker, colour)
                })
                .collect(),
            fits: vec![],
            t_max,
            caption: vec!["t = 0 not shown (log axis).".into(), params.clone()],
        };
        for (name, plot) in [
            ("boundaries_internal", plot_internal),
            ("boundaries_edge", plot_edge),
        ] {
            let path = dir.join(format!("figures/{name}{tag}.svg"));
            fs::write(&path, plot.to_svg()).map_err(io_at(&path))?;
        }
    }

    if !snapshots.is_empty() {
        let all: Vec<&SimulationSnapshot> = snapshots.iter().flat_map(|(_, r, a)| [r, a]).collect();
        let crop = Crop::union_bbox(&all, 4);
        // An even scale on a hexagonal lattice, so that the half-site shift of an even
        // row is a whole number of pixels.
        let scale = if all[0].hex { 4 } else { 3 };
        for (tag, pick) in [("annealed", 1usize), ("raw", 0usize)] {
            let mut panels = Vec::new();
            for (i, (t, r, a)) in snapshots.iter().enumerate() {
                let snap = if pick == 1 { a } else { r };
                let (w, h, rgb) = export::render_rgb(snap, crop, scale, true);
                let png = export::encode_png(w, h, &rgb)?;
                let path = dir.join(format!("snapshots/t{t:05}_{tag}.png"));
                fs::write(&path, &png).map_err(io_at(&path))?;
                let letter = (b'a' + (i % 26) as u8) as char;
                panels.push(Panel {
                    label: format!("({letter}) {t} MCS"),
                    png,
                    width: w,
                    height: h,
                });
            }
            let caption = vec![
                format!(
                    "Dark cells black, light cells grey, medium white; {}.",
                    if pick == 1 {
                        format!(
                            "each pattern shown after {annealing} T=0 annealing MCS (on a copy)"
                        )
                    } else {
                        "raw patterns, no annealing".to_owned()
                    }
                ),
                params.clone(),
            ];
            let svg = panel_grid_svg(
                &format!("Lattice snapshots ({tag})"),
                &panels,
                2,
                300.0,
                &caption,
            );
            let suffix = if pick == 1 { "" } else { "_raw" };
            let path = dir.join(format!("figures/snapshots{suffix}.svg"));
            fs::write(&path, svg).map_err(io_at(&path))?;
        }
    }
    Ok(fits)
}

/// Regenerates fits and figures of a finished run from its saved files.
pub fn regenerate_figures(dir: &Path) -> Result<()> {
    let read = |name: &str| -> Result<String> {
        let p = dir.join(name);
        fs::read_to_string(&p).map_err(io_at(&p))
    };
    let project = Project::from_yaml(&read("project.yaml")?)?;
    let raw = Table::read_csv(&dir.join("measurements_raw.csv"))?;
    let annealed = Table::read_csv(&dir.join("measurements_annealed.csv"))?;
    let mut snapshots = Vec::new();
    let mut last_volume = None;
    for &t in &project.protocol.snapshot_mcs {
        let (r, a) = (
            three_d::read_run_snapshot(dir, t, "raw")?,
            three_d::read_run_snapshot(dir, t, "annealed")?,
        );
        snapshots.push((t, r.mid_layer(), a.mid_layer()));
        if r.depth > 1 {
            last_volume = Some((t, r));
        }
    }
    fs::create_dir_all(dir.join("figures")).map_err(io_at(dir))?;
    write_figures(dir, &project, &raw, &annealed, &snapshots)?;
    if let Some(last) = &last_volume {
        three_d::write_figures(dir, &project, last)?;
    }
    eprintln!("figures regenerated in {}", dir.join("figures").display());
    Ok(())
}

/// Runs the project once per seed (in parallel) and writes a variability summary.
pub fn sweep(base: &Project, seeds: &[u64], dir: &Path, jobs: usize, force: bool) -> Result<()> {
    base.validate()?;
    if seeds.is_empty() {
        return Err(CliError::Usage(
            "--seeds must list at least one seed".into(),
        ));
    }
    fs::create_dir_all(dir).map_err(io_at(dir))?;
    let mut configs = Vec::new();
    for &seed in seeds {
        let mut c = base.clone();
        c.simulation.seed = seed;
        c.validate()?;
        let run_dir = dir.join(format!("seed-{seed}"));
        prepare_output(&run_dir, force)?;
        configs.push((c, run_dir));
    }
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<Result<RunOutcome>>> = Mutex::new(Vec::new());
    let jobs = jobs.clamp(1, configs.len());
    eprintln!("sweep: {} runs on {jobs} threads", configs.len());
    std::thread::scope(|scope| {
        for _ in 0..jobs {
            scope.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::SeqCst);
                    let Some((c, d)) = configs.get(i) else { break };
                    let r = run_project(c, d, false);
                    results.lock().unwrap().push(r);
                }
            });
        }
    });
    let mut outcomes = Vec::new();
    for r in results.into_inner().unwrap() {
        outcomes.push(r?);
    }
    outcomes.sort_by_key(|o| o.seed);
    write_sweep_summary(base, &outcomes, dir)
}

fn write_sweep_summary(base: &Project, outcomes: &[RunOutcome], dir: &Path) -> Result<()> {
    // Report fractions at every decade (1, 10, 100, … MCS) and at the end of the run,
    // snapped to the nearest sampled time; column names use the actual time.
    let sampled: Vec<u64> = outcomes
        .first()
        .and_then(|o| o.annealed.column("mcs"))
        .map(|t| t.iter().map(|m| m.round() as u64).collect())
        .unwrap_or_default();
    let nearest = |t: u64| {
        sampled
            .iter()
            .copied()
            .filter(|&s| s > 0)
            .min_by(|&a, &b| {
                let d = |x: u64| ((x as f64).ln() - (t as f64).ln()).abs();
                d(a).total_cmp(&d(b))
            })
            .unwrap_or(t)
    };
    let end = base.protocol.simulation_mcs;
    let requested: Vec<u64> = match &base.analysis.summary_mcs {
        Some(times) => times.clone(),
        None => std::iter::successors(Some(1u64), |&t| t.checked_mul(10))
            .take_while(|&t| t <= end)
            .chain([end])
            .collect(),
    };
    let checkpoints: Vec<u64> = requested
        .into_iter()
        .map(nearest)
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    let types = base.simulation.types();
    let fractions: Vec<String> = tissue_sim_core::measurements::boundary_categories(&types)
        .iter()
        .map(|&(a, b)| format!("fraction_{}_{}", types.name(a), types.name(b)))
        .collect();
    let tables: Vec<&Table> = outcomes.iter().map(|o| &o.annealed).collect();

    let fit_columns: Vec<String> = base
        .analysis
        .log_fits
        .as_ref()
        .map(|f| f.columns.clone())
        .unwrap_or_default();
    let short = |c: &str| c.trim_start_matches("fraction_").to_owned();
    let mut csv = String::from("seed");
    for column in &fit_columns {
        let name = short(column);
        csv += &format!(",fit_{name}_intercept,fit_{name}_slope,fit_{name}_r2,fit_{name}_n");
    }
    for &t in &checkpoints {
        for f in &fractions {
            csv += &format!(",{f}_t{t}");
        }
    }
    csv.push('\n');
    let mut stats: Vec<(String, Vec<f64>)> = Vec::new();
    let push_stat = |key: String, v: f64, stats: &mut Vec<(String, Vec<f64>)>| match stats
        .iter_mut()
        .find(|(k, _)| *k == key)
    {
        Some((_, list)) => list.push(v),
        None => stats.push((key, vec![v])),
    };
    for (o, table) in outcomes.iter().zip(tables.iter().copied()) {
        csv += &o.seed.to_string();
        for column in &fit_columns {
            let name = short(column);
            match fit_of(&o.fits, column) {
                Some(f) => {
                    csv += &format!(
                        ",{},{},{},{}",
                        f.intercept, f.slope, f.r_squared, f.observations
                    );
                    push_stat(format!("fit_{name}_slope"), f.slope, &mut stats);
                    push_stat(format!("fit_{name}_intercept"), f.intercept, &mut stats);
                    push_stat(format!("fit_{name}_r2"), f.r_squared, &mut stats);
                }
                None => csv += ",,,,",
            }
        }
        for &t in &checkpoints {
            for f in &fractions {
                let v = table.value_at(f, t as f64).unwrap_or(f64::NAN);
                csv += &format!(",{v}");
                push_stat(format!("{f}_t{t}"), v, &mut stats);
            }
        }
        csv.push('\n');
    }
    let summary_path = dir.join("summary.csv");
    fs::write(&summary_path, csv).map_err(io_at(&summary_path))?;

    let aggregate: serde_json::Map<String, Value> = stats
        .iter()
        .map(|(k, v)| {
            let (mean, std) = mean_std(v);
            let min = v.iter().copied().fold(f64::INFINITY, f64::min);
            let max = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            (
                k.clone(),
                json!({ "mean": mean, "std": std, "min": min, "max": max, "n": v.len() }),
            )
        })
        .collect();
    export::write_json(
        &dir.join("summary.json"),
        &json!({
            "project": base.name,
            "seeds": outcomes.iter().map(|o| o.seed).collect::<Vec<_>>(),
            "statistics_over_seeds": aggregate,
            "series": "annealed",
            "note": "std is the sample standard deviation over seeds (n-1)",
        }),
    )
    .map_err(io_at(dir))?;

    // Overlay of all seeds.
    // Homotypic and edge series in the colours of their type; heterotypic in red.
    let (internal, edge) = boundary_series(&types);
    let sweep_colour = |colour: &'static str| match colour {
        "#111" => "#111111",
        "#555" => "#7f8c8d",
        other => other,
    };
    let colours: Vec<(String, &'static str)> = internal
        .iter()
        .chain(&edge)
        .map(|(column, _, _, colour)| (column.clone(), sweep_colour(colour)))
        .collect();
    let make = |names: &[String], title: &str| {
        let mut series = Vec::new();
        for name in names {
            let colour = colours.iter().find(|(n, _)| n == name).unwrap().1;
            for (i, table) in tables.iter().enumerate() {
                let mut s = self::series(table, name, "", Marker::Line, colour);
                s.opacity = 0.55;
                if i == 0 {
                    s.label = name.trim_start_matches("fraction_").replace('_', "-");
                }
                series.push(s);
            }
        }
        LogTimePlot {
            title: title.into(),
            y_label: "boundary length / total".into(),
            series,
            fits: vec![],
            t_max: base.protocol.simulation_mcs as f64,
            caption: vec![format!(
                "{} seeds: {:?}; annealed statistics.",
                outcomes.len(),
                outcomes.iter().map(|o| o.seed).collect::<Vec<_>>()
            )],
        }
    };
    let columns = |list: &[BoundarySeries]| list.iter().map(|s| s.0.clone()).collect::<Vec<_>>();
    let a = make(&columns(&internal), "Internal boundary length across seeds");
    let b = make(&columns(&edge), "Edge boundary length across seeds");
    fs::write(dir.join("boundaries_internal_seeds.svg"), a.to_svg()).map_err(io_at(dir))?;
    fs::write(dir.join("boundaries_edge_seeds.svg"), b.to_svg()).map_err(io_at(dir))?;
    eprintln!("sweep summary written to {}", dir.display());
    Ok(())
}

/// Rebuilds `summary.{csv,json}` and the overlay figures of a sweep from its `seed-*`
/// sub-directories (fits are recomputed from the saved annealed series).
/// Rebuilds a sweep summary from its per-seed outputs. With `analysis`, the fits and
/// summary times of that analysis replace the ones saved with the runs (analysis never
/// changes a trajectory, so the saved measurements stay valid).
pub fn summarize(dir: &Path, analysis: Option<&AnalysisConfig>) -> Result<()> {
    let mut outcomes = Vec::new();
    let mut base: Option<Project> = None;
    for entry in fs::read_dir(dir).map_err(io_at(dir))? {
        let path = entry.map_err(io_at(dir))?.path();
        let is_seed_dir = path
            .file_name()
            .and_then(|n| n.to_str())
            .is_some_and(|n| n.starts_with("seed-"));
        if !is_seed_dir || !path.join("measurements_annealed.csv").is_file() {
            continue;
        }
        let project_path = path.join("project.yaml");
        let text = fs::read_to_string(&project_path).map_err(io_at(&project_path))?;
        let mut project = Project::from_yaml(&text)?;
        if let Some(analysis) = analysis {
            project.analysis = analysis.clone();
            project.validate()?;
        }
        let table = Table::read_csv(&path.join("measurements_annealed.csv"))?;
        let fits = fits_of(&project, &table);
        outcomes.push(RunOutcome {
            seed: project.simulation.seed,
            annealed: table,
            fits,
        });
        base.get_or_insert(project);
    }
    let Some(base) = base else {
        return Err(CliError::Usage(format!(
            "{} contains no completed seed-* runs",
            dir.display()
        )));
    };
    outcomes.sort_by_key(|o| o.seed);
    write_sweep_summary(&base, &outcomes, dir)
}

/// Default output directory for a run: `results/<project-slug>-seed<seed>`.
pub fn default_output(project: &Project) -> PathBuf {
    PathBuf::from("results").join(format!(
        "{}-seed{}",
        project.slug(),
        project.simulation.seed
    ))
}
