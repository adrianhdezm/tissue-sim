//! The vascular tumour case study of Shirinifard et al. (2009, *PLoS ONE* 4, e7190):
//! runs the projects in `projects/shirinifard-2009/` and writes the observables of the
//! paper's Figs. 1–3, and the oxygen calibration of Methods.
//!
//! ```text
//! # The host tissue's mean pO2 for several tissue uptake maxima O_max (tumour uptake =
//! # 30 × O_max, as in the paper), on the vasculature of a snapshot, run in parallel;
//! # Methods set O_max so that it settles at 20 mmHg:
//! cargo run --release -p tissue-sim-core --example shirinifard_2009 -- \
//!     calibrate PROJECT.yaml SNAPSHOT.tsnap MCS O_MAX...
//! # A run: observables.csv (one row per `every` MCS, written as it goes), type
//! # snapshots (.tsnap) every 5 days (SNAPSHOT_MCS) and a checkpoint every day
//! # (CHECKPOINT_MCS), in OUT_DIR. Run again
//! # with the same arguments, it resumes from the checkpoint:
//! cargo run --release -p tissue-sim-core --example shirinifard_2009 -- \
//!     run PROJECT.yaml OUT_DIR [until_mcs] [every_mcs] [seed]
//! ```
//!
//! Observables per row (1 MCS = 86.4 s, 1000 MCS = 1 day, 1 site = 5 µm):
//!
//! * the biology columns of the engine (cells and volume of each type, deaths,
//!   transitions, divisions, links, ruptured links, field means);
//! * `live_tumour_cells` (normal + hypoxic, the paper's Fig. 3A);
//! * the tumour (normal, hypoxic and necrotic sites): `tumour_sites`, its extents along
//!   its three principal axes `extent_1..3_um` (largest first; the paper's "diameter" is
//!   the extent of a sphere, the cross-section of a cylinder) and the radii of gyration
//!   `gyration_1..3_um`;
//! * the normal layer: the distance from normal-cell sites to the nearest endothelial
//!   site, `normal_to_vessel_p95_um` and `normal_to_vessel_max_um` (the paper: normal
//!   cells form a layer at most 75 µm thick around the vessels).

use std::io::Write;
use std::time::Instant;

use tissue_sim_core::initialization::Initializer;
use tissue_sim_core::{Project, Simulation, SimulationConfig, SimulationSnapshot};

const UM_PER_SITE: f64 = 5.0;

fn build(
    config: SimulationConfig,
    pif_text: &str,
) -> Result<Simulation, Box<dyn std::error::Error>> {
    let layout = tissue_sim_core::pif::parse(pif_text, &config.geometry(), &config.types())?;
    let mut init = Initializer::from_layout(config, layout)?;
    while !init.advance(u64::MAX) {}
    Ok(init.finish())
}

fn load(path: &str) -> Result<(Project, String), Box<dyn std::error::Error>> {
    let project = Project::from_yaml(&std::fs::read_to_string(path)?)?;
    let pif = project
        .simulation
        .initialization
        .pif
        .clone()
        .ok_or("the project has no PIF initial condition")?;
    let dir = std::path::Path::new(path)
        .parent()
        .unwrap_or(std::path::Path::new("."));
    let text = std::fs::read_to_string(dir.join(pif))?;
    Ok((project, text))
}

/// Sets the oxygen uptake maxima: `tissue` in the medium, 30 × `tissue` in tumour cells.
fn set_uptake(config: &mut SimulationConfig, tissue: f64) {
    let oxygen = config
        .fields
        .iter_mut()
        .find(|f| f.name == "oxygen")
        .expect("an oxygen field");
    let entries = oxygen.uptake.entries().to_vec();
    for (name, mut u) in entries {
        match name.as_str() {
            "medium" => u.max = tissue,
            "normal" | "hypoxic" => u.max = 30.0 * tissue,
            _ => continue,
        }
        oxygen.uptake.set(&name, u);
    }
}

fn calibrate(args: &[String]) -> Result<(), Box<dyn std::error::Error>> {
    let (project, _) = load(&args[0])?;
    let snapshot = SimulationSnapshot::from_binary(&std::fs::read(&args[1])?)?;
    let mcs: u64 = args[2].parse()?;
    let values: Vec<f64> = args[3..]
        .iter()
        .map(|s| s.parse())
        .collect::<Result<_, _>>()?;
    let pif = tissue_sim_core::pif::write(&snapshot);
    let checkpoints: Vec<u64> = (1..=12).map(|k| k * mcs / 12).collect();
    // One run per value, in parallel: the tissue's mean pO2 at three times.
    let rows: Vec<Vec<f64>> = std::thread::scope(|scope| {
        let handles: Vec<_> = values
            .iter()
            .map(|&m| {
                let (project, pif, checkpoints) = (&project, &pif, &checkpoints);
                scope.spawn(move || {
                    let mut config = project.simulation.clone();
                    set_uptake(&mut config, m);
                    let mut sim = build(config, pif).expect("valid project");
                    let mut out = Vec::new();
                    let mut t = 0;
                    for &c in checkpoints {
                        sim.run(c - t);
                        t = c;
                        out.push(sim.biology().unwrap().get("oxygen_mean_medium").unwrap());
                    }
                    out
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let header: Vec<String> = checkpoints.iter().map(|c| format!("{c}")).collect();
    println!(
        "| tissue O_max | tumour O_max | tissue pO2 at MCS {} |",
        header.join(" | ")
    );
    println!("|---|---|{}", "---|".repeat(checkpoints.len()));
    for (m, row) in values.iter().zip(rows) {
        let cells: Vec<String> = row.iter().map(|v| format!("{v:.2}")).collect();
        println!("| {m:.4} | {:.3} | {} |", 30.0 * m, cells.join(" | "));
    }
    Ok(())
}

/// Squared Euclidean distance transform along one line (Felzenszwalb & Huttenlocher).
fn edt_line(f: &mut [f64], v: &mut [usize], z: &mut [f64], d: &mut [f64]) {
    let n = f.len();
    let mut k = 0usize;
    v[0] = 0;
    z[0] = f64::NEG_INFINITY;
    z[1] = f64::INFINITY;
    for q in 1..n {
        if f[q].is_infinite() && f[v[k]].is_infinite() {
            continue;
        }
        loop {
            let p = v[k];
            let s = ((f[q] + (q * q) as f64) - (f[p] + (p * p) as f64)) / (2.0 * (q - p) as f64);
            if s <= z[k] && k > 0 {
                k -= 1;
            } else if s <= z[k] {
                // k == 0 and the new parabola dominates everywhere.
                v[0] = q;
                z[0] = f64::NEG_INFINITY;
                z[1] = f64::INFINITY;
                break;
            } else {
                k += 1;
                v[k] = q;
                z[k] = s;
                z[k + 1] = f64::INFINITY;
                break;
            }
        }
    }
    if f[v[0]].is_infinite() {
        return;
    }
    let mut k = 0;
    for (q, out) in d.iter_mut().enumerate().take(n) {
        while z[k + 1] < q as f64 {
            k += 1;
        }
        let p = v[k];
        *out = (q as f64 - p as f64).powi(2) + f[p];
    }
    f.copy_from_slice(&d[..n]);
}

/// Squared distance from every site to the nearest site where `seed` holds.
fn distance2(dims: [usize; 3], seed: impl Fn(usize) -> bool) -> Vec<f64> {
    let [w, h, d] = dims;
    let mut g: Vec<f64> = (0..w * h * d)
        .map(|s| if seed(s) { 0.0 } else { f64::INFINITY })
        .collect();
    let n = w.max(h).max(d);
    let (mut f, mut v, mut z, mut out) = (vec![0.0; n], vec![0; n], vec![0.0; n + 1], vec![0.0; n]);
    let mut pass =
        |len: usize, index: &dyn Fn(usize, usize) -> usize, lines: usize, g: &mut Vec<f64>| {
            for line in 0..lines {
                for i in 0..len {
                    f[i] = g[index(line, i)];
                }
                edt_line(&mut f[..len], &mut v, &mut z, &mut out);
                for i in 0..len {
                    g[index(line, i)] = f[i];
                }
            }
        };
    pass(w, &|line, i| line * w + i, h * d, &mut g);
    pass(
        h,
        &|line, i| (line / w) * w * h + i * w + line % w,
        w * d,
        &mut g,
    );
    pass(d, &|line, i| i * w * h + line, w * h, &mut g);
    g
}

/// Eigenvalues of a symmetric 3 × 3 matrix, largest first (cyclic Jacobi).
#[allow(clippy::needless_range_loop)] // index form mirrors the rotation formulas
fn eigenvalues(mut a: [[f64; 3]; 3]) -> [f64; 3] {
    for _ in 0..60 {
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q].abs() < 1e-15 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
            let t = if theta == 0.0 { 1.0 } else { t };
            let (c, s) = (1.0 / (t * t + 1.0).sqrt(), t / (t * t + 1.0).sqrt());
            for k in 0..3 {
                let (akp, akq) = (a[k][p], a[k][q]);
                a[k][p] = c * akp - s * akq;
                a[k][q] = s * akp + c * akq;
            }
            for k in 0..3 {
                let (apk, aqk) = (a[p][k], a[q][k]);
                a[p][k] = c * apk - s * aqk;
                a[q][k] = s * apk + c * aqk;
            }
        }
    }
    let mut e = [a[0][0], a[1][1], a[2][2]];
    e.sort_by(|x, y| y.total_cmp(x));
    e
}

/// Principal axes (unit vectors, by decreasing eigenvalue) of a symmetric 3 × 3 matrix.
fn axes(m: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let e = eigenvalues(m);
    // Each eigenvector: the largest cross product of two rows of (M − λI).
    e.map(|l| {
        let r: [[f64; 3]; 3] = std::array::from_fn(|i| {
            std::array::from_fn(|j| m[i][j] - if i == j { l } else { 0.0 })
        });
        let cross = |a: [f64; 3], b: [f64; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let best = [cross(r[0], r[1]), cross(r[0], r[2]), cross(r[1], r[2])]
            .into_iter()
            .max_by(|a, b| {
                let n = |v: &[f64; 3]| v.iter().map(|x| x * x).sum::<f64>();
                n(a).total_cmp(&n(b))
            })
            .unwrap();
        let n = best.iter().map(|x| x * x).sum::<f64>().sqrt();
        if n > 0.0 {
            best.map(|x| x / n)
        } else {
            [1.0, 0.0, 0.0]
        }
    })
}

struct Shape {
    sites: usize,
    extents: [f64; 3],
    gyration: [f64; 3],
    normal_p95: f64,
    normal_max: f64,
}

#[allow(clippy::needless_range_loop)]
fn shape(sim: &Simulation, tumour: &[bool], normal: u8, endothelial: &[bool]) -> Shape {
    let l = sim.lattice();
    let dims = [l.width() as usize, l.height() as usize, l.depth() as usize];
    let codes = sim.cell_type_codes();
    let types: Vec<u8> = l.sites().iter().map(|id| codes[id.index()]).collect();
    let centre = dims.map(|n| n as f64 / 2.0);
    let mut points = Vec::new();
    for (s, &t) in types.iter().enumerate() {
        if tumour[t as usize] {
            let p = [
                s % dims[0],
                (s / dims[0]) % dims[1],
                s / (dims[0] * dims[1]),
            ];
            // Minimum image about the lattice centre (the tumour starts there).
            points.push(std::array::from_fn::<f64, 3, _>(|a| {
                let mut x = p[a] as f64 - centre[a];
                let n = dims[a] as f64;
                if x > n / 2.0 {
                    x -= n;
                } else if x < -n / 2.0 {
                    x += n;
                }
                x
            }));
        }
    }
    let n = points.len();
    let (mut extents, mut gyration) = ([0.0; 3], [0.0; 3]);
    if n > 1 {
        let mut c = [0.0; 3];
        for p in &points {
            for a in 0..3 {
                c[a] += p[a] / n as f64;
            }
        }
        let mut m = [[0.0; 3]; 3];
        for p in &points {
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += (p[i] - c[i]) * (p[j] - c[j]) / n as f64;
                }
            }
        }
        let e = eigenvalues(m);
        gyration = e.map(|x| x.max(0.0).sqrt() * UM_PER_SITE);
        for (k, axis) in axes(m).into_iter().enumerate() {
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in &points {
                let x: f64 = (0..3).map(|a| (p[a] - c[a]) * axis[a]).sum();
                lo = lo.min(x);
                hi = hi.max(x);
            }
            // Sites are unit cubes: the extent spans their faces.
            extents[k] = (hi - lo + 1.0) * UM_PER_SITE;
        }
    }
    let mut d: Vec<f64> = Vec::new();
    if types.contains(&normal) {
        let g = distance2(dims, |s| endothelial[types[s] as usize]);
        d = types
            .iter()
            .zip(&g)
            .filter(|(t, _)| **t == normal)
            .map(|(_, x)| x.sqrt() * UM_PER_SITE)
            .collect();
        d.sort_by(f64::total_cmp);
    }
    let pick = |q: f64| {
        if d.is_empty() {
            0.0
        } else {
            d[((d.len() - 1) as f64 * q).round() as usize]
        }
    };
    Shape {
        sites: n,
        extents,
        gyration,
        normal_p95: pick(0.95),
        normal_max: pick(1.0),
    }
}

fn run(args: &[String]) -> Result<(), Box<dyn std::error::Error>> {
    let (mut project, pif) = load(&args[0])?;
    let out = std::path::PathBuf::from(&args[1]);
    let until: u64 = args
        .get(2)
        .map_or(Ok(project.protocol.simulation_mcs), |s| s.parse())?;
    let every: u64 = args.get(3).map_or(Ok(100), |s| s.parse())?;
    if let Some(seed) = args.get(4) {
        project.simulation.seed = seed.parse()?;
    }
    std::fs::create_dir_all(&out)?;
    let types = project.simulation.types();
    let code = |name: &str| types.id(name).map(|t| t.code());
    let mut tumour = [false; 256];
    let mut endothelial = [false; 256];
    for name in ["normal", "hypoxic", "necrotic"] {
        tumour[code(name).ok_or(name)? as usize] = true;
    }
    for name in ["vascular", "active_neovascular", "inactive_neovascular"] {
        if let Some(c) = code(name) {
            endothelial[c as usize] = true;
        }
    }
    let normal = code("normal").ok_or("normal")?;
    let start = Instant::now();
    let checkpoint = out.join("checkpoint.bin");
    let observables = out.join("observables.csv");
    // Resume from the last checkpoint if there is one: keep the rows up to it.
    let (mut sim, mut t, mut csv) = if checkpoint.exists() {
        let sim = Simulation::resume(&std::fs::read(&checkpoint)?)?;
        let t = sim.completed_mcs();
        let text = std::fs::read_to_string(&observables)?;
        let mut kept = String::new();
        for (k, line) in text.lines().enumerate() {
            let mcs: Option<u64> = line.split(',').next().and_then(|v| v.parse().ok());
            if k == 0 || mcs.is_some_and(|m| m < t) {
                kept.push_str(line);
                kept.push('\n');
            }
        }
        std::fs::write(&observables, kept)?;
        let csv = std::fs::OpenOptions::new()
            .append(true)
            .open(&observables)?;
        eprintln!("resumed at {t} MCS");
        (sim, t, csv)
    } else {
        std::fs::write(out.join("project.yaml"), project.to_yaml())?;
        let sim = build(project.simulation.clone(), &pif)?;
        (sim, 0, std::fs::File::create(&observables)?)
    };
    let header = t == 0;
    let checkpoint_every: u64 = std::env::var("CHECKPOINT_MCS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(1000);
    let snapshot_every: u64 = std::env::var("SNAPSHOT_MCS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(5000);
    loop {
        let b = sim.biology().ok_or("no biology")?;
        let s = shape(&sim, &tumour, normal, &endothelial);
        if t == 0 && header {
            writeln!(
                csv,
                "{},day,live_tumour_cells,tumour_sites,extent_1_um,extent_2_um,extent_3_um,\
                 gyration_1_um,gyration_2_um,gyration_3_um,normal_to_vessel_p95_um,\
                 normal_to_vessel_max_um,wall_clock_s",
                b.csv_header()
            )?;
        }
        let live = b.get("cells_normal").unwrap_or(0.0) + b.get("cells_hypoxic").unwrap_or(0.0);
        writeln!(
            csv,
            "{},{},{live},{},{:.1},{:.1},{:.1},{:.1},{:.1},{:.1},{:.1},{:.1},{:.0}",
            b.csv_row(),
            t as f64 / 1000.0,
            s.sites,
            s.extents[0],
            s.extents[1],
            s.extents[2],
            s.gyration[0],
            s.gyration[1],
            s.gyration[2],
            s.normal_p95,
            s.normal_max,
            start.elapsed().as_secs_f64()
        )?;
        csv.flush()?;
        if t % checkpoint_every == 0 && t > 0 {
            // Written aside, then renamed: a stopped process never leaves half a file.
            let partial = out.join("checkpoint.bin.partial");
            std::fs::write(&partial, sim.checkpoint()?)?;
            std::fs::rename(&partial, &checkpoint)?;
        }
        if t % snapshot_every == 0 {
            std::fs::write(
                out.join(format!("t{t:06}.tsnap")),
                sim.snapshot().to_binary(),
            )?;
        }
        if t >= until {
            break;
        }
        let step = every.min(until - t);
        sim.run(step);
        t += step;
    }
    Ok(())
}

/// Per-cell numbers of one type from a checkpoint: area, a field's mean and maximum over
/// the cell's sites, and the faces it shares with endothelial cells.
fn probe(args: &[String]) -> Result<(), Box<dyn std::error::Error>> {
    let sim = Simulation::resume(&std::fs::read(&args[0])?)?;
    let field = sim.field(&args[1]).ok_or("no such field")?;
    let types = sim.config().types();
    let wanted = types.id(&args[2]).ok_or("no such type")?;
    let endothelial: Vec<_> = ["vascular", "active_neovascular", "inactive_neovascular"]
        .iter()
        .filter_map(|n| types.id(n))
        .collect();
    let (w, h, d) = (
        sim.config().width as usize,
        sim.config().height as usize,
        sim.config().depth as usize,
    );
    let ids: Vec<u32> = sim.lattice().sites().iter().map(|c| c.get()).collect();
    let cells = sim.cells();
    let n = cells.len();
    let (mut sum, mut max, mut faces) = (vec![0.0; n], vec![f64::MIN; n], vec![0u32; n]);
    for (s, &id) in ids.iter().enumerate() {
        let id = id as usize;
        if id == 0 || cells.cell_type(tissue_sim_core::CellId::new(id as u32)) != wanted {
            continue;
        }
        sum[id] += field[s];
        max[id] = max[id].max(field[s]);
        let (x, y, z) = (s % w, (s / w) % h, s / (w * h));
        for (dx, dy, dz) in [
            (1, 0, 0),
            (w - 1, 0, 0),
            (0, 1, 0),
            (0, h - 1, 0),
            (0, 0, 1),
            (0, 0, d - 1),
        ] {
            let t = (x + dx) % w + w * ((y + dy) % h + h * ((z + dz) % d));
            let other = ids[t] as usize;
            if other != id
                && other != 0
                && endothelial
                    .contains(&cells.cell_type(tissue_sim_core::CellId::new(other as u32)))
            {
                faces[id] += 1;
            }
        }
    }
    println!("mcs {}", sim.mcs());
    println!(
        "| cell | area | {f} mean | {f} max | endothelial faces |",
        f = args[1]
    );
    for id in cells.ids() {
        if cells.cell_type(id) == wanted && cells.area(id) > 0 {
            let i = id.index();
            println!(
                "| {} | {} | {:.3} | {:.3} | {} |",
                i,
                cells.area(id),
                sum[i] / cells.area(id) as f64,
                max[i],
                faces[i]
            );
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("calibrate") if args.len() >= 5 => calibrate(&args[1..]),
        Some("run") if args.len() >= 3 => run(&args[1..]),
        Some("probe") if args.len() >= 4 => probe(&args[1..]),
        _ => Err(
            "usage: shirinifard_2009 calibrate PROJECT.yaml SNAPSHOT.tsnap MCS O_MAX... | \
                  run PROJECT.yaml OUT_DIR [until_mcs] [every_mcs] [seed]"
                .into(),
        ),
    }
}
