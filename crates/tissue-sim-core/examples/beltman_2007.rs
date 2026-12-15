//! The lymph node case study of Beltman et al. (2007, *J. Exp. Med.* **204**, 771): runs
//! a project of `projects/beltman-2007/` and records what the paper measures.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example beltman_2007 -- \
//!     PROJECT.yaml OUT_DIR [--seed N] [--mcs N] [--start N]
//! ```
//!
//! 1 site = 1 µm, 1 MCS = 1 s. Measurements start at MCS `start` (default 400, the
//! paper's time 00:00) and the run ends at `mcs` (default: the project's
//! `simulation_mcs`). Outputs, in OUT_DIR:
//!
//! * `tracks.csv`: `t_s,id,type,x,y,z` every 10 s from `start` for every T cell and DC,
//!   the centre of mass unwrapped across the periodic edges (minimum image between
//!   consecutive samples), in µm; `t_s` counts from `start`.
//! * `contacts.csv`: `dc,t_cell,start_s,end_s,censored`, one row per contact: a T cell
//!   and a DC are in contact while a site of one has a site of the other among its 26
//!   neighbours (those of the Hamiltonian), checked every MCS. A contact lasts
//!   `end_s − start_s` seconds (at least 1); `censored` is 1 when it was still open at
//!   the end of the run. `contacts_faces.csv`: the same with face neighbours only.
//! * `dc_surface.csv`: `t_s,t_cells_per_dc,surface_fraction_t,dc_surface` every 10 s:
//!   the mean number of T cells touching a DC, the fraction of the DCs' surface (bonds
//!   of the 26-neighbourhood to other cells) made of bonds to T cells, and the mean DC
//!   surface.
//! * `slice_<t>.csv`: the cell types of the xy plane z = 50 (rows y) at `start`,
//!   `start` + 1080 (the paper's 18:00, Fig. 1B) and the end; `projection_<t>.csv`:
//!   for each (x, y) the type and id seen first along z by a top view of 30 T cells and
//!   10 DCs (Fig. 1A; other cells are transparent).
//! * `headings.csv`: `t_s,mu_mean,mu_p10,mu_p50,mu_p90` every 10 s: the directional
//!   propensity μ of the T cells (mean and quantiles).
//! * `run.json`: the parameters as run, wall time and engine version.

use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::time::Instant;

use tissue_sim_core::{CellId, Project, Simulation};

type Error = Box<dyn std::error::Error>;

struct Options {
    project: String,
    out: std::path::PathBuf,
    seed: Option<u64>,
    mcs: Option<u64>,
    start: u64,
}

fn parse() -> Result<Options, Error> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        return Err(
            "usage: beltman_2007 PROJECT.yaml OUT_DIR [--seed N] [--mcs N] \
                    [--start N] [--contact-order 1|3]"
                .into(),
        );
    }
    let mut o = Options {
        project: args[0].clone(),
        out: args[1].clone().into(),
        seed: None,
        mcs: None,
        start: 400,
    };
    let mut i = 2;
    while i < args.len() {
        let value = args.get(i + 1).ok_or("missing value")?;
        match args[i].as_str() {
            "--seed" => o.seed = Some(value.parse()?),
            "--mcs" => o.mcs = Some(value.parse()?),
            "--start" => o.start = value.parse()?,
            other => return Err(format!("unknown option {other}").into()),
        }
        i += 2;
    }
    Ok(o)
}

/// The contacts of one definition: the pairs in contact now, the open contacts and
/// their start, and the file of finished contacts.
struct ContactLog {
    now: Vec<(u32, u32)>,
    open: HashMap<(u32, u32), u64>,
    file: BufWriter<std::fs::File>,
}

impl ContactLog {
    fn create(path: &std::path::Path) -> Result<Self, Error> {
        let mut file = BufWriter::new(std::fs::File::create(path)?);
        writeln!(file, "dc,t_cell,start_s,end_s,censored")?;
        Ok(Self {
            now: Vec::new(),
            open: HashMap::new(),
            file,
        })
    }

    /// Closes the contacts absent from `now` (sorted) at time `t`, opens the new ones.
    fn advance(&mut self, t: u64) -> Result<(), Error> {
        let mut ended: Vec<((u32, u32), u64)> = self
            .open
            .iter()
            .filter(|(pair, _)| self.now.binary_search(pair).is_err())
            .map(|(&pair, &start)| (pair, start))
            .collect();
        ended.sort_unstable();
        for (pair, start) in ended {
            self.open.remove(&pair);
            writeln!(self.file, "{},{},{start},{t},0", pair.0, pair.1)?;
        }
        for &pair in &self.now {
            self.open.entry(pair).or_insert(t);
        }
        Ok(())
    }

    /// Writes the contacts still open at `t` as censored.
    fn finish(self, t: u64) -> Result<(), Error> {
        let Self { open, mut file, .. } = self;
        let mut rest: Vec<_> = open.into_iter().collect();
        rest.sort_unstable();
        for ((a, b), start) in rest {
            writeln!(file, "{a},{b},{start},{t},1")?;
        }
        Ok(())
    }
}

/// Offsets of the faces (order 1) or of all 26 neighbours (order 3).
fn offsets(order: u32) -> Vec<[i64; 3]> {
    let mut out = Vec::new();
    for dz in -1..=1i64 {
        for dy in -1..=1i64 {
            for dx in -1..=1i64 {
                let n = dx.abs() + dy.abs() + dz.abs();
                if n > 0 && (order == 3 || n == 1) {
                    out.push([dx, dy, dz]);
                }
            }
        }
    }
    out
}

/// A periodic lattice with the wrapped coordinate of every position ± 1 precomputed.
struct Geometry {
    dims: [i64; 3],
    /// `wrap[a][c + 1]` is coordinate `c` wrapped along axis `a`, for c in −1..=n.
    wrap: [Vec<usize>; 3],
}

impl Geometry {
    fn new(dims: [i64; 3]) -> Self {
        let wrap = dims.map(|n| (-1..=n).map(|c| c.rem_euclid(n) as usize).collect());
        Self { dims, wrap }
    }

    /// The neighbour at offset `d` of the site at (x, y, z).
    #[inline]
    fn neighbour(&self, [x, y, z]: [usize; 3], d: [i64; 3]) -> usize {
        let at = |a: usize, c: usize| self.wrap[a][(c as i64 + d[a] + 1) as usize];
        let (w, h) = (self.dims[0] as usize, self.dims[1] as usize);
        (at(2, z) * h + at(1, y)) * w + at(0, x)
    }
}

fn main() -> Result<(), Error> {
    let o = parse()?;
    let mut project = Project::from_yaml(&std::fs::read_to_string(&o.project)?)?;
    if let Some(seed) = o.seed {
        project.simulation.seed = seed;
    }
    let end = o.mcs.unwrap_or(project.protocol.simulation_mcs);
    std::fs::create_dir_all(&o.out)?;
    let clock = Instant::now();
    let mut sim = Simulation::new(project.simulation.clone())?;
    let types = sim.types();
    let t_cell = types.id("t_cell").ok_or("no t_cell type")?;
    let dc = types.id("dc").ok_or("no dc type")?;
    let l = sim.lattice();
    let geo = Geometry::new([l.width() as i64, l.height() as i64, l.depth() as i64]);
    let size = geo.dims.map(|n| n as f64);
    let all26 = offsets(3);

    // T cells and DCs, in id order.
    let tracked: Vec<(CellId, &str)> = sim
        .cells()
        .ids()
        .filter_map(|id| {
            let t = sim.cells().cell_type(id);
            (t == t_cell)
                .then_some((id, "t"))
                .or((t == dc).then_some((id, "dc")))
        })
        .collect();

    let mut tracks = BufWriter::new(std::fs::File::create(o.out.join("tracks.csv"))?);
    writeln!(tracks, "t_s,id,type,x,y,z")?;
    let mut contacts = ContactLog::create(&o.out.join("contacts.csv"))?;
    let mut faces = ContactLog::create(&o.out.join("contacts_faces.csv"))?;
    let mut surface = BufWriter::new(std::fs::File::create(o.out.join("dc_surface.csv"))?);
    writeln!(surface, "t_s,t_cells_per_dc,surface_fraction_t,dc_surface")?;
    let mut headings = BufWriter::new(std::fs::File::create(o.out.join("headings.csv"))?);
    writeln!(headings, "t_s,mu_mean,mu_p10,mu_p50,mu_p90")?;

    // Last wrapped centre and unwrapped position of each tracked cell (`None` until it
    // has a site; a cell that loses its last site stops being tracked).
    let mut last: Vec<Option<[f64; 3]>> = vec![None; tracked.len()];
    let mut unwrapped: Vec<[f64; 3]> = vec![[0.0; 3]; tracked.len()];
    let slices = [o.start, o.start + 1080, end];

    sim.run_until_mcs(o.start.min(end));
    let mut mcs = o.start;
    loop {
        let t = mcs - o.start;
        let sites = sim.lattice().sites();
        let cells = sim.cells();
        // Contacts (every MCS) and the DC surface (every 10 s).
        let sample = t % 10 == 0;
        contacts.now.clear();
        faces.now.clear();
        let (mut bonds, mut bonds_t) = (0u64, 0u64);
        let [w, h, _] = geo.dims.map(|n| n as usize);
        for (s, &id) in sites.iter().enumerate() {
            if id.is_medium() || cells.cell_type(id) != dc {
                continue;
            }
            let at = [s % w, (s / w) % h, s / (w * h)];
            for &d in &all26 {
                let other = sites[geo.neighbour(at, d)];
                if !other.is_medium() && cells.cell_type(other) == t_cell {
                    contacts.now.push((id.get(), other.get()));
                    if d[0].abs() + d[1].abs() + d[2].abs() == 1 {
                        faces.now.push((id.get(), other.get()));
                    }
                }
            }
            if sample {
                for &d in &all26 {
                    let other = sites[geo.neighbour(at, d)];
                    if other != id {
                        bonds += 1;
                        if !other.is_medium() && cells.cell_type(other) == t_cell {
                            bonds_t += 1;
                        }
                    }
                }
            }
        }
        contacts.now.sort_unstable();
        contacts.now.dedup();
        faces.now.sort_unstable();
        faces.now.dedup();
        if sample {
            let n_dc = tracked.iter().filter(|(_, k)| *k == "dc").count().max(1) as f64;
            writeln!(
                surface,
                "{t},{:.4},{:.5},{:.1}",
                contacts.now.len() as f64 / n_dc,
                bonds_t as f64 / bonds.max(1) as f64,
                bonds as f64 / n_dc
            )?;
        }
        contacts.advance(t)?;
        faces.advance(t)?;
        // Directional propensity μ of the T cells.
        if sample {
            let mut mu: Vec<f64> = tracked
                .iter()
                .filter(|(_, k)| *k == "t")
                .filter_map(|(id, _)| sim.heading(*id).map(|h| h.1))
                .collect();
            if !mu.is_empty() {
                mu.sort_by(f64::total_cmp);
                let q = |f: f64| mu[((mu.len() - 1) as f64 * f).round() as usize];
                let mean = mu.iter().sum::<f64>() / mu.len() as f64;
                writeln!(
                    headings,
                    "{t},{mean:.6e},{:.6e},{:.6e},{:.6e}",
                    q(0.1),
                    q(0.5),
                    q(0.9)
                )?;
            }
        }
        // Tracks.
        if sample {
            for (k, &(id, kind)) in tracked.iter().enumerate() {
                let Some(p) = sim.cell_centre(id) else {
                    continue;
                };
                if let Some(previous) = last[k] {
                    for a in 0..3 {
                        let mut d = p[a] - previous[a];
                        if 2.0 * d > size[a] {
                            d -= size[a];
                        } else if 2.0 * d < -size[a] {
                            d += size[a];
                        }
                        unwrapped[k][a] += d;
                    }
                } else {
                    unwrapped[k] = p;
                }
                last[k] = Some(p);
                let u = unwrapped[k];
                writeln!(
                    tracks,
                    "{t},{},{kind},{:.3},{:.3},{:.3}",
                    id.get(),
                    u[0],
                    u[1],
                    u[2]
                )?;
            }
        }
        if slices.contains(&mcs) {
            write_views(&sim, &o.out, mcs, &tracked)?;
        }
        if mcs >= end {
            break;
        }
        sim.step();
        mcs += 1;
        if mcs % 200 == 0 {
            eprintln!(
                "[{}] t = {mcs} MCS, {:.0} s",
                project.name,
                clock.elapsed().as_secs_f64()
            );
        }
    }
    contacts.finish(end - o.start)?;
    faces.finish(end - o.start)?;
    // A failed check is recorded, not fatal: the outputs up to here stay usable.
    let invariants = match sim.verify_invariants() {
        Ok(()) => "ok".to_string(),
        Err(e) => {
            eprintln!("[{}] warning: invariants: {e}", project.name);
            e
        }
    };
    let info = serde_json::json!({
        "project": o.project,
        "name": project.name,
        "seed": project.simulation.seed,
        "start_mcs": o.start,
        "end_mcs": end,
        "t_cells": tracked.iter().filter(|(_, k)| *k == "t").count(),
        "dcs": tracked.iter().filter(|(_, k)| *k == "dc").count(),
        "vanished_cells": tracked
            .iter()
            .filter(|(id, _)| sim.cell_centre(*id).is_none())
            .count(),
        "wall_seconds": clock.elapsed().as_secs_f64(),
        "engine_version": tissue_sim_core::VERSION,
        "state_hash": format!("{:016x}", sim.state_hash()),
        "invariants": invariants,
        "simulation": project.simulation,
    });
    std::fs::write(o.out.join("run.json"), serde_json::to_string_pretty(&info)?)?;
    eprintln!(
        "[{}] done in {:.0} s",
        project.name,
        clock.elapsed().as_secs_f64()
    );
    Ok(())
}

/// The slice z = 50 and the top view of 30 T cells and 10 DCs (Fig. 1A and B).
fn write_views(
    sim: &Simulation,
    out: &std::path::Path,
    mcs: u64,
    tracked: &[(CellId, &str)],
) -> Result<(), Error> {
    let l = sim.lattice();
    let (w, h, d) = (l.width(), l.height(), l.depth());
    let cells = sim.cells();
    let code = |id: CellId| cells.cell_type(id).index();
    let mut slice = String::new();
    let z = d / 2;
    for y in 0..h {
        let row: Vec<String> = (0..w)
            .map(|x| code(l.get(l.index3(x, y, z))).to_string())
            .collect();
        slice.push_str(&row.join(","));
        slice.push('\n');
    }
    std::fs::write(out.join(format!("slice_{mcs}.csv")), slice)?;
    // "Labelled" cells: the first 30 T cells and the first 10 DCs.
    let labelled: std::collections::HashSet<u32> = tracked
        .iter()
        .filter(|(_, k)| *k == "t")
        .take(30)
        .chain(tracked.iter().filter(|(_, k)| *k == "dc").take(10))
        .map(|(id, _)| id.get())
        .collect();
    let mut view = String::from("x,y,type,id\n");
    for y in 0..h {
        for x in 0..w {
            for z in 0..d {
                let id = l.get(l.index3(x, y, z));
                if labelled.contains(&id.get()) {
                    view.push_str(&format!("{x},{y},{},{}\n", code(id), id.get()));
                    break;
                }
            }
        }
    }
    std::fs::write(out.join(format!("projection_{mcs}.csv")), view)?;
    Ok(())
}
