//! Implementation of the `run`, `reproduce`, `sweep`, `figures` and `preset` commands.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

use serde::Serialize;
use serde_json::{Value, json};
use tissue_sim_core::analysis::{LogFit, fit_log10, mean_std};
use tissue_sim_core::{ExperimentConfig, Initializer, SimulationError, SimulationSnapshot};

use crate::export::{self, Crop, Table};
use crate::figures::{FitLine, LogTimePlot, Marker, Panel, Series, panel_grid_svg};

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

type Result<T> = std::result::Result<T, CliError>;

fn io_at(path: &Path) -> impl FnOnce(io::Error) -> CliError + '_ {
    move |e| CliError::Io(format!("{}: {e}", path.display()))
}

/// Parameters that, when changed, make a run an *exploration* rather than a reproduction
/// of the paper (published values).
const PAPER_PARAMETERS: &[&str] = &[
    "simulation.temperature",
    "simulation.lambda_area",
    "simulation.target_cell_area",
    "simulation.adhesion_matrix",
    "simulation.neighborhood",
    "simulation.attempts_per_site_per_mcs",
    "simulation.initialization.equilibration_mcs",
    "protocol.annealing_mcs",
    "protocol.fit_range_mcs",
];

/// Implementation conventions recorded in every run's metadata.
pub const CONVENTIONS: &[&str] = &[
    "1 MCS = attempts_per_site_per_mcs x width x height copy attempts (paper: 16 per site); null moves count",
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

/// Lists the paths of JSON leaves that differ between two values.
fn diff_paths(a: &Value, b: &Value, prefix: &str, out: &mut Vec<String>) {
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            for (k, va) in x {
                let p = if prefix.is_empty() {
                    k.clone()
                } else {
                    format!("{prefix}.{k}")
                };
                match y.get(k) {
                    Some(vb) => diff_paths(va, vb, &p, out),
                    None => out.push(p),
                }
            }
        }
        _ if a != b => out.push(prefix.to_owned()),
        _ => {}
    }
}

/// Classification of a configuration relative to the reference preset.
#[derive(Debug, Clone, Serialize)]
pub struct Classification {
    /// `reproduction` if every published parameter matches the paper, else `exploration`.
    pub mode: &'static str,
    /// Published parameters that were changed.
    pub protocol_deviations: Vec<String>,
    /// Implementation defaults that differ from the reference preset (not protocol changes).
    pub implementation_changes: Vec<String>,
}

/// Compares a configuration against the Graner–Glazier reference preset.
pub fn classify(config: &ExperimentConfig) -> Classification {
    let reference = serde_json::to_value(ExperimentConfig::graner_glazier_1992()).unwrap();
    let current = serde_json::to_value(config).unwrap();
    let mut changed = Vec::new();
    diff_paths(&current, &reference, "", &mut changed);
    changed.retain(|p| p != "name" && p != "description");
    let (deviations, other): (Vec<_>, Vec<_>) = changed
        .into_iter()
        .partition(|p| PAPER_PARAMETERS.iter().any(|q| p.starts_with(q)));
    Classification {
        mode: if deviations.is_empty() {
            "reproduction"
        } else {
            "exploration"
        },
        protocol_deviations: deviations,
        implementation_changes: other,
    }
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

/// Result of one experiment run.
#[derive(Debug, Clone)]
pub struct RunOutcome {
    pub seed: u64,
    pub annealed: Table,
    pub fits: Fits,
}

/// Executes the full protocol of `config` and writes every output into `dir`.
pub fn run_experiment(config: &ExperimentConfig, dir: &Path, quiet: bool) -> Result<RunOutcome> {
    config.validate()?;
    let started = Instant::now();
    let seed = config.simulation.seed;
    let mut progress = Progress::new(
        format!("{} seed {seed}", config.name),
        if quiet { f64::INFINITY } else { 5.0 },
    );
    export::write_json(&dir.join("config.json"), config).map_err(io_at(dir))?;

    // Initial condition (tiling + homotypic equilibration + typing).
    let mut init = Initializer::new(config.simulation.clone())?;
    let chunk = config.simulation.attempts_per_mcs() * 10;
    while !init.advance(chunk) {
        progress.report(false, || {
            format!("equilibration {:5.1}%", 100.0 * init.progress())
        });
    }
    let mut sim = init.finish();
    let initialization_seconds = started.elapsed().as_secs_f64();
    progress.report(!quiet, || {
        format!("initial condition ready in {initialization_seconds:.1} s")
    });

    let protocol = &config.protocol;
    let times = protocol.sample_times();
    let (mut raw, mut annealed) = (Vec::new(), Vec::new());
    let mut snapshots: Vec<(u64, SimulationSnapshot, SimulationSnapshot)> = Vec::new();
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
        if protocol.snapshot_mcs.contains(&t) {
            let (r, a) = (sim.snapshot(), copy.snapshot());
            for (tag, s) in [("raw", &r), ("annealed", &a)] {
                let path = dir.join(format!("snapshots/t{t:05}_{tag}.json"));
                export::write_json(&path, s).map_err(io_at(&path))?;
            }
            snapshots.push((t, r, a));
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

    export::write_measurements_csv(&dir.join("measurements_raw.csv"), &raw).map_err(io_at(dir))?;
    export::write_measurements_csv(&dir.join("measurements_annealed.csv"), &annealed)
        .map_err(io_at(dir))?;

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
    let classification = classify(config);
    let metadata = json!({
        "software": "TissueSim",
        "version": tissue_sim_core::VERSION,
        "git_commit": env!("TISSUE_SIM_GIT_COMMIT"),
        "experiment": config.name,
        "seed": seed,
        "mode": classification.mode,
        "protocol_deviations": classification.protocol_deviations,
        "implementation_changes": classification.implementation_changes,
        "reference": "F. Graner and J. A. Glazier, Phys. Rev. Lett. 69, 2013 (1992), doi:10.1103/PhysRevLett.69.2013",
        "attempts_per_mcs": sim.attempts_per_mcs(),
        "sample_times_mcs": times,
        "final_state_hash": format!("{:016x}", sim.state_hash()),
        "conventions": CONVENTIONS,
        "performance": performance,
        "platform": { "os": std::env::consts::OS, "arch": std::env::consts::ARCH },
    });
    export::write_json(&dir.join("metadata.json"), &metadata).map_err(io_at(dir))?;

    let fits = write_figures(
        dir,
        config,
        &Table::from_measurements(&raw),
        &Table::from_measurements(&annealed),
        &snapshots,
    )?;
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
        annealed: Table::from_measurements(&annealed),
        fits,
    })
}

/// Logarithmic fits of the internal boundary fractions (Fig. 2a).
#[derive(Debug, Clone, Serialize)]
pub struct Fits {
    pub dark_dark: Option<LogFit>,
    pub light_light: Option<LogFit>,
    pub dark_light: Option<LogFit>,
}

fn fits_of(table: &Table, range: [u64; 2]) -> Fits {
    let t = table.column("mcs").unwrap_or_default();
    let fit = |name: &str| {
        fit_log10(
            &t,
            &table.column(name).unwrap_or_default(),
            range[0] as f64,
            range[1] as f64,
        )
    };
    Fits {
        dark_dark: fit("fraction_dark_dark"),
        light_light: fit("fraction_light_light"),
        dark_light: fit("fraction_dark_light"),
    }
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

/// Writes `fits.json`, Figure 1 (annealed and raw) and Figure 2 (a, b) into `dir/figures`.
pub fn write_figures(
    dir: &Path,
    config: &ExperimentConfig,
    raw: &Table,
    annealed: &Table,
    snapshots: &[(u64, SimulationSnapshot, SimulationSnapshot)],
) -> Result<Fits> {
    let range = config.protocol.fit_range_mcs;
    let fits = fits_of(annealed, range);
    let raw_fits = fits_of(raw, range);
    export::write_json(
        &dir.join("fits.json"),
        &json!({
            "model": "fraction = intercept + slope * log10(t / MCS)",
            "range_mcs": range,
            "series": "annealed",
            "annealed": fits,
            "raw": raw_fits,
            "paper_reference": "Graner & Glazier (1992) report R^2 > 0.97 for fits between 5 and 4000 MCS",
            "seed": config.simulation.seed,
        }),
    )
    .map_err(io_at(dir))?;

    let s = &config.simulation;
    let params = format!(
        "{} cells, {}x{} lattice, T = {}, lambda = {}, A = {}, J(d,d)={} J(d,l)={} J(l,l)={} J(d,M)={} J(l,M)={}, seed {}",
        s.initialization.cell_count,
        s.width,
        s.height,
        s.temperature,
        s.lambda_area,
        s.target_cell_area,
        s.adhesion_matrix.rows()[1][1],
        s.adhesion_matrix.rows()[1][2],
        s.adhesion_matrix.rows()[2][2],
        s.adhesion_matrix.rows()[0][1],
        s.adhesion_matrix.rows()[0][2],
        s.seed
    );
    let t_max = config.protocol.simulation_mcs as f64;
    let annealing = config.protocol.annealing_mcs;
    for (table, tag, f) in [(annealed, "", &fits), (raw, "_raw", &raw_fits)] {
        let state = if tag.is_empty() {
            format!("after {annealing} T=0 annealing MCS")
        } else {
            "raw (unannealed)".to_owned()
        };
        let fit_note = |name: &str, fit: &Option<LogFit>| match fit {
            Some(f) => format!(
                "{name}: {:.4} + {:.4} log10 t, R^2 = {:.3} (n = {})",
                f.intercept, f.slope, f.r_squared, f.observations
            ),
            None => format!("{name}: no fit"),
        };
        let mut fit_lines = Vec::new();
        for (fit, colour) in [
            (&f.dark_light, "#c0392b"),
            (&f.dark_dark, "#111"),
            (&f.light_light, "#555"),
        ] {
            if let Some(fit) = fit {
                fit_lines.push(FitLine { fit: *fit, colour });
            }
        }
        let plot_a = LogTimePlot {
            title: format!("Fig. 2(a) bulk boundary length, {state}"),
            y_label: "boundary length / total".into(),
            series: vec![
                series(
                    table,
                    "fraction_dark_light",
                    "heterotypic (d-l)",
                    Marker::Triangle,
                    "#c0392b",
                ),
                series(
                    table,
                    "fraction_dark_dark",
                    "dark homotypic (d-d)",
                    Marker::FilledSquare,
                    "#111",
                ),
                series(
                    table,
                    "fraction_light_light",
                    "light homotypic (l-l)",
                    Marker::OpenSquare,
                    "#555",
                ),
            ],
            fits: fit_lines,
            t_max,
            caption: vec![
                format!(
                    "Lines: log fits over [{}, {}] MCS. t = 0 not shown (log axis).",
                    range[0], range[1]
                ),
                fit_note("d-l", &f.dark_light),
                fit_note("d-d", &f.dark_dark),
                fit_note("l-l", &f.light_light),
                params.clone(),
            ],
        };
        let plot_b = LogTimePlot {
            title: format!("Fig. 2(b) edge boundary length, {state}"),
            y_label: "boundary length / total".into(),
            series: vec![
                series(
                    table,
                    "fraction_dark_medium",
                    "dark-medium",
                    Marker::FilledSquare,
                    "#111",
                ),
                series(
                    table,
                    "fraction_light_medium",
                    "light-medium",
                    Marker::OpenSquare,
                    "#555",
                ),
            ],
            fits: vec![],
            t_max,
            caption: vec!["t = 0 not shown (log axis).".into(), params.clone()],
        };
        for (name, plot) in [("figure2a", plot_a), ("figure2b", plot_b)] {
            let path = dir.join(format!("figures/{name}{tag}.svg"));
            fs::write(&path, plot.to_svg()).map_err(io_at(&path))?;
        }
    }

    if !snapshots.is_empty() {
        let all: Vec<&SimulationSnapshot> = snapshots.iter().flat_map(|(_, r, a)| [r, a]).collect();
        let crop = Crop::union_bbox(&all, 4);
        let scale = 3;
        for (tag, pick) in [("annealed", 1usize), ("raw", 0usize)] {
            let mut panels = Vec::new();
            for (i, (t, r, a)) in snapshots.iter().enumerate() {
                let snap = if pick == 1 { a } else { r };
                let (w, h, rgb) = export::render_rgb(snap, crop, scale, true);
                let png = export::encode_png(w, h, &rgb)?;
                let path = dir.join(format!("snapshots/t{t:05}_{tag}.png"));
                fs::write(&path, &png).map_err(io_at(&path))?;
                let letter = (b'a' + i as u8) as char;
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
                &format!("Fig. 1 cell-sorting time series ({tag})"),
                &panels,
                2,
                300.0,
                &caption,
            );
            let suffix = if pick == 1 { "" } else { "_raw" };
            let path = dir.join(format!("figures/figure1{suffix}.svg"));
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
    let config = ExperimentConfig::from_json(&read("config.json")?)?;
    let raw = Table::read_csv(&dir.join("measurements_raw.csv"))?;
    let annealed = Table::read_csv(&dir.join("measurements_annealed.csv"))?;
    let mut snapshots = Vec::new();
    for &t in &config.protocol.snapshot_mcs {
        let load = |tag: &str| -> Result<SimulationSnapshot> {
            let text = read(&format!("snapshots/t{t:05}_{tag}.json"))?;
            serde_json::from_str(&text).map_err(|e| CliError::Io(e.to_string()))
        };
        snapshots.push((t, load("raw")?, load("annealed")?));
    }
    fs::create_dir_all(dir.join("figures")).map_err(io_at(dir))?;
    write_figures(dir, &config, &raw, &annealed, &snapshots)?;
    eprintln!("figures regenerated in {}", dir.join("figures").display());
    Ok(())
}

/// Runs one experiment per seed (in parallel) and writes a variability summary.
pub fn sweep(
    base: &ExperimentConfig,
    seeds: &[u64],
    dir: &Path,
    jobs: usize,
    force: bool,
) -> Result<()> {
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
                    let r = run_experiment(c, d, false);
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

fn write_sweep_summary(base: &ExperimentConfig, outcomes: &[RunOutcome], dir: &Path) -> Result<()> {
    // Report fractions at a few landmark times, snapped to the nearest sampled time on
    // the logarithmic grid (e.g. 300 MCS → 316 MCS); column names use the actual time.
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
    let checkpoints: Vec<u64> = [1u64, 5, 100, 300, 1000, 4000, base.protocol.simulation_mcs]
        .into_iter()
        .filter(|&t| t <= base.protocol.simulation_mcs)
        .map(nearest)
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    let fractions = [
        "fraction_dark_dark",
        "fraction_light_light",
        "fraction_dark_light",
        "fraction_dark_medium",
        "fraction_light_medium",
    ];
    let tables: Vec<&Table> = outcomes.iter().map(|o| &o.annealed).collect();

    let mut csv = String::from("seed");
    for name in ["dark_dark", "light_light", "dark_light"] {
        csv += &format!(",fit_{name}_intercept,fit_{name}_slope,fit_{name}_r2,fit_{name}_n");
    }
    for &t in &checkpoints {
        for f in fractions {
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
        for (name, fit) in [
            ("dark_dark", &o.fits.dark_dark),
            ("light_light", &o.fits.light_light),
            ("dark_light", &o.fits.dark_light),
        ] {
            match fit {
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
            for f in fractions {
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
            "experiment": base.name,
            "seeds": outcomes.iter().map(|o| o.seed).collect::<Vec<_>>(),
            "mode": classify(base).mode,
            "statistics_over_seeds": aggregate,
            "series": "annealed",
            "note": "std is the sample standard deviation over seeds (n-1)",
        }),
    )
    .map_err(io_at(dir))?;

    // Overlay of all seeds (Fig. 2 a and b).
    let colours: [(&str, &'static str); 5] = [
        ("fraction_dark_light", "#c0392b"),
        ("fraction_dark_dark", "#111111"),
        ("fraction_light_light", "#7f8c8d"),
        ("fraction_dark_medium", "#111111"),
        ("fraction_light_medium", "#7f8c8d"),
    ];
    let make = |names: &[&str], title: &str| {
        let mut series = Vec::new();
        for &name in names {
            let colour = colours.iter().find(|(n, _)| *n == name).unwrap().1;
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
    let a = make(
        &[
            "fraction_dark_light",
            "fraction_dark_dark",
            "fraction_light_light",
        ],
        "Fig. 2(a) across seeds",
    );
    let b = make(
        &["fraction_dark_medium", "fraction_light_medium"],
        "Fig. 2(b) across seeds",
    );
    fs::write(dir.join("figure2a_seeds.svg"), a.to_svg()).map_err(io_at(dir))?;
    fs::write(dir.join("figure2b_seeds.svg"), b.to_svg()).map_err(io_at(dir))?;
    eprintln!("sweep summary written to {}", dir.display());
    Ok(())
}

/// Rebuilds `summary.{csv,json}` and the overlay figures of a sweep from its `seed-*`
/// sub-directories (fits are recomputed from the saved annealed series).
pub fn summarize(dir: &Path) -> Result<()> {
    let mut outcomes = Vec::new();
    let mut base: Option<ExperimentConfig> = None;
    for entry in fs::read_dir(dir).map_err(io_at(dir))? {
        let path = entry.map_err(io_at(dir))?.path();
        let is_seed_dir = path
            .file_name()
            .and_then(|n| n.to_str())
            .is_some_and(|n| n.starts_with("seed-"));
        if !is_seed_dir || !path.join("measurements_annealed.csv").is_file() {
            continue;
        }
        let config_path = path.join("config.json");
        let text = fs::read_to_string(&config_path).map_err(io_at(&config_path))?;
        let config = ExperimentConfig::from_json(&text)?;
        let table = Table::read_csv(&path.join("measurements_annealed.csv"))?;
        let fits = fits_of(&table, config.protocol.fit_range_mcs);
        outcomes.push(RunOutcome {
            seed: config.simulation.seed,
            annealed: table,
            fits,
        });
        base.get_or_insert(config);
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

/// Default output directory for a run.
pub fn default_output(config: &ExperimentConfig) -> PathBuf {
    PathBuf::from("results").join(format!("{}-seed{}", config.name, config.simulation.seed))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reference_preset_is_a_reproduction() {
        let c = classify(&ExperimentConfig::graner_glazier_1992());
        assert_eq!(c.mode, "reproduction");
        assert!(c.protocol_deviations.is_empty() && c.implementation_changes.is_empty());
    }

    #[test]
    fn changed_physics_is_exploration_but_size_is_not() {
        let mut c = ExperimentConfig::graner_glazier_1992();
        c.simulation.seed = 7;
        c.simulation.width = 200;
        let k = classify(&c);
        assert_eq!(k.mode, "reproduction");
        assert!(
            k.implementation_changes
                .contains(&"simulation.width".to_owned())
        );
        assert!(
            k.implementation_changes
                .contains(&"simulation.seed".to_owned())
        );
        c.simulation.temperature = 5.0;
        let k = classify(&c);
        assert_eq!(k.mode, "exploration");
        assert_eq!(
            k.protocol_deviations,
            vec!["simulation.temperature".to_owned()]
        );
    }
}
