//! The Poissonian cellular Potts case study of Belousov et al. (2024, *Phys. Rev. Lett.*
//! 132, 248401): grows an inner cell mass from one cell, then sorts its EPI and PrE cells,
//! recording what the paper measures, for `docs/case-studies/belousov-2024/analyze.py`.
//!
//! ```text
//! # 1. Grow an aggregate of N cells from one cell; assign fates; write a PIF file
//! cargo run --release -p tissue-sim-core --example belousov_2024 -- \
//!     grow GROW.yaml OUT.pif --seed 1 --cells 26 --fraction 0.6 --types epi,pre [--set ...]
//! # 2. Sort: run PROJECT from the PIF file and record every --sample MCS
//! cargo run --release -p tissue-sim-core --example belousov_2024 -- \
//!     sort PROJECT.yaml IC.pif OUT_DIR --seed 1 [--sample 20] [--until MCS] [--refate 0.6] \
//!     [--set key=value ...] [--lattice 0,1920]
//! ```
//!
//! `--refate F` draws the fates afresh from the seed (a fraction F of `pre`), so that seeds
//! sharing an aggregate are independent samples.
//!
//! `sort` writes in OUT_DIR:
//!
//! * `series.csv` (`mcs,time,cells_epi,cells_pre,volume_epi,volume_pre,score,ar_epi,ar_pre,
//!   ar2_epi,ar2_pre`): the sorting score (PrE outside, EPI inside), the mean aspect ratio
//!   √(λ_min/λ_max) of each type's gyration tensors (`ar`) and √(λ_mid/λ_max) (`ar2`);
//! * `lattice-MCS.bin`: at the `--lattice` times, the lattice as u32 cell ids (x fastest)
//!   followed by the type index of every cell id (u8, id 0 the medium);
//! * `timing.txt`: wall time (s).
//!
//! `--set` overrides project values after reading it: `alpha.medium`, `alpha.TYPE`,
//! `volume_rate`, `temperature`, `active_exponent`, `time_step`, `connectivity_exact`,
//! `connectivity_faces`, `continue_cycles`, `connectivity_strict`, `connectivity_off`, `lambda_volume` (both
//! types).

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use rand_chacha::ChaCha8Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};
use tissue_sim_core::{CellId, Initializer, Project, Simulation, cell_shapes, pif, sorting_score};

type Error = Box<dyn std::error::Error>;

fn flag<'a>(args: &'a [String], name: &str) -> Option<&'a str> {
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1))
        .map(String::as_str)
}

fn flags<'a>(args: &'a [String], name: &str) -> Vec<&'a str> {
    args.iter()
        .enumerate()
        .filter(|(_, a)| *a == name)
        .filter_map(|(i, _)| args.get(i + 1).map(String::as_str))
        .collect()
}

fn main() -> Result<(), Error> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("grow") => grow(&args[1..]),
        Some("sort") => sort(&args[1..]),
        _ => Err("usage: belousov_2024 grow|sort ...".into()),
    }
}

fn load(path: &str, seed: u64) -> Result<Project, Error> {
    let mut project = Project::from_yaml(&fs::read_to_string(path)?)?;
    project.simulation.seed = seed;
    Ok(project)
}

/// Grows the aggregate until it has `--cells` cells, then writes a PIF file with
/// round(fraction · N) cells of the second type, chosen at random, the rest of the first.
fn grow(args: &[String]) -> Result<(), Error> {
    let (path, out) = (&args[0], &args[1]);
    let seed: u64 = flag(args, "--seed").unwrap_or("1").parse()?;
    let want: usize = flag(args, "--cells").unwrap_or("26").parse()?;
    let fraction: f64 = flag(args, "--fraction").unwrap_or("0.6").parse()?;
    let names: Vec<&str> = flag(args, "--types")
        .unwrap_or("epi,pre")
        .split(',')
        .collect();
    let mut project = load(path, seed)?;
    apply_sets(&mut project.simulation, args)?;
    let mut sim = Simulation::new(project.simulation)?;
    let live = |sim: &Simulation| {
        let c = sim.cells();
        (1..c.len() as u32)
            .filter(|&i| c.area(CellId::new(i)) > 0)
            .count()
    };
    let start = Instant::now();
    while live(&sim) < want {
        sim.step();
        if sim.completed_mcs() > 200_000 {
            return Err("the aggregate did not reach the cell count".into());
        }
    }
    let lattice = sim.lattice();
    let cells = sim.cells();
    let ids: Vec<u32> = (1..cells.len() as u32)
        .filter(|&i| cells.area(CellId::new(i)) > 0)
        .collect();
    let mut rng = ChaCha8Rng::seed_from_u64(seed ^ 0x5eed_fa7e);
    let mut order = ids.clone();
    for i in (1..order.len()).rev() {
        let j = (rng.next_u64() % (i as u64 + 1)) as usize;
        order.swap(i, j);
    }
    let n_second = (fraction * ids.len() as f64).round() as usize;
    let mut kind = std::collections::HashMap::new();
    for (k, id) in order.iter().enumerate() {
        kind.insert(*id, if k < n_second { names[1] } else { names[0] });
    }
    let (w, h, d) = (lattice.width(), lattice.height(), lattice.depth());
    let sites = lattice.sites();
    let mut text = String::new();
    for z in 0..d {
        for y in 0..h {
            let mut x = 0;
            while x < w {
                let s = ((z * h + y) * w + x) as usize;
                let id = sites[s];
                let mut end = x;
                while end + 1 < w && sites[s + (end + 1 - x) as usize] == id {
                    end += 1;
                }
                if !id.is_medium() {
                    let k = id.get();
                    text += &format!("{k} {} {x} {end} {y} {y} {z} {z}\n", kind[&k]);
                }
                x = end + 1;
            }
        }
    }
    fs::write(out, text)?;
    eprintln!(
        "grown: {} cells after {} MCS ({:.1} s), {} of type {}",
        ids.len(),
        sim.completed_mcs(),
        start.elapsed().as_secs_f64(),
        n_second,
        names[1]
    );
    Ok(())
}

/// The PIF text with fates drawn afresh: round(fraction · N) cells, chosen at random with
/// `seed`, become `pre`, the rest `epi`.
fn refate(text: &str, fraction: f64, seed: u64) -> String {
    let mut ids: Vec<&str> = Vec::new();
    for line in text.lines() {
        let id = line.split_whitespace().next().unwrap_or("");
        if !id.is_empty() && !ids.contains(&id) {
            ids.push(id);
        }
    }
    let mut rng = ChaCha8Rng::seed_from_u64(seed ^ 0xfa7e_5eed);
    for i in (1..ids.len()).rev() {
        let j = (rng.next_u64() % (i as u64 + 1)) as usize;
        ids.swap(i, j);
    }
    let n_pre = (fraction * ids.len() as f64).round() as usize;
    let pre: std::collections::HashSet<&str> = ids[..n_pre].iter().copied().collect();
    let mut out = String::new();
    for line in text.lines() {
        let mut parts = line.split_whitespace();
        let (Some(id), Some(_)) = (parts.next(), parts.next()) else {
            continue;
        };
        let fate = if pre.contains(id) { "pre" } else { "epi" };
        out += &format!("{id} {fate} {}\n", parts.collect::<Vec<_>>().join(" "));
    }
    out
}

/// Applies the `--set key=value` flags (see the module documentation).
fn apply_sets(
    sim_cfg: &mut tissue_sim_core::SimulationConfig,
    args: &[String],
) -> Result<(), Error> {
    for set in flags(args, "--set") {
        let (key, value) = set.split_once('=').ok_or("--set key=value")?;
        let v: f64 = value.parse()?;
        let kin = sim_cfg.kinetics.as_mut().ok_or("no kinetics")?;
        match key {
            "alpha.medium" => kin.medium_action_rate = v,
            "active_exponent" => kin.active_exponent = v,
            "time_step" => kin.time_step = v,
            "temperature" => sim_cfg.temperature = v,
            "volume_rate" => {
                sim_cfg
                    .proliferation
                    .as_mut()
                    .ok_or("no proliferation")?
                    .volume_rate = v
            }
            "no_proliferation" => sim_cfg.proliferation = None,
            "connectivity_exact" => {
                sim_cfg.connectivity_strict = false;
                sim_cfg.connectivity_exact = v != 0.0
            }
            "connectivity_faces" => {
                sim_cfg.connectivity_strict = false;
                sim_cfg.connectivity_faces = v != 0.0
            }
            "continue_cycles" => {
                let p = sim_cfg.proliferation.as_mut().expect("proliferation");
                p.continue_cycles = v != 0.0
            }
            "connectivity_strict" => sim_cfg.connectivity_strict = v != 0.0,
            "connectivity_off" => {
                sim_cfg.connectivity_strict = false;
                sim_cfg.connectivity.clear()
            }
            "lambda_volume" => {
                let vc = sim_cfg
                    .volume_constraint
                    .as_mut()
                    .ok_or("no volume constraint")?;
                for t in ["epi", "pre"] {
                    vc.lambda.set(t, v);
                }
            }
            k if k.starts_with("alpha.") => kin.action_rates.set(&k[6..], v),
            _ => return Err(format!("unknown --set key {key}").into()),
        }
    }
    Ok(())
}

fn sort(args: &[String]) -> Result<(), Error> {
    let (path, ic, out) = (&args[0], &args[1], PathBuf::from(&args[2]));
    let seed: u64 = flag(args, "--seed").unwrap_or("1").parse()?;
    let sample: u64 = flag(args, "--sample").unwrap_or("20").parse()?;
    let mut project = load(path, seed)?;
    apply_sets(&mut project.simulation, args)?;
    let until: u64 = match flag(args, "--until") {
        Some(v) => v.parse()?,
        None => project.protocol.simulation_mcs,
    };
    let lattice_at: Vec<u64> = flag(args, "--lattice")
        .map(|v| v.split(',').filter_map(|s| s.parse().ok()).collect())
        .unwrap_or_default();
    let config = project.simulation.clone();
    let time_step = config.kinetics.as_ref().map_or(1.0, |k| k.time_step);
    let mut text = fs::read_to_string(ic)?;
    if let Some(f) = flag(args, "--refate") {
        text = refate(&text, f.parse()?, seed);
    }
    let layout = pif::parse(&text, &config.geometry(), &config.types())?;
    let mut sim = Initializer::from_layout(config.clone(), layout)?.finish();
    fs::create_dir_all(&out)?;
    let types = config.types();
    let epi = types.id("epi").ok_or("no type epi")?;
    let pre = types.id("pre").ok_or("no type pre")?;
    let mut series = BufWriter::new(File::create(out.join("series.csv"))?);
    writeln!(
        series,
        "mcs,time,cells_epi,cells_pre,volume_epi,volume_pre,score,ar_epi,ar_pre,ar2_epi,ar2_pre"
    )?;
    let start = Instant::now();
    loop {
        let t = sim.completed_mcs();
        if t % sample == 0 {
            let (lattice, cells) = (sim.lattice(), sim.cells());
            let shapes = cell_shapes(lattice, cells);
            let mut acc = [[0.0f64; 4]; 2]; // count, volume, ar, ar2
            for (k, s) in shapes.iter().enumerate() {
                let Some(s) = s else { continue };
                let ty = cells.cell_type(CellId::new(k as u32));
                let j = if ty == epi {
                    0
                } else if ty == pre {
                    1
                } else {
                    continue;
                };
                acc[j][0] += 1.0;
                acc[j][1] += s.volume as f64;
                acc[j][2] += s.aspect_ratio();
                acc[j][3] += s.aspect_ratio_mid();
            }
            let mean = |j: usize, i: usize| {
                if acc[j][0] > 0.0 {
                    acc[j][i] / acc[j][0]
                } else {
                    f64::NAN
                }
            };
            let score = sorting_score(lattice, cells, epi, pre).unwrap_or(f64::NAN);
            writeln!(
                series,
                "{t},{:.3},{},{},{:.1},{:.1},{score:.5},{:.4},{:.4},{:.4},{:.4}",
                t as f64 * time_step,
                acc[0][0],
                acc[1][0],
                mean(0, 1),
                mean(1, 1),
                mean(0, 2),
                mean(1, 2),
                mean(0, 3),
                mean(1, 3)
            )?;
        }
        if lattice_at.contains(&t) {
            let mut bytes = Vec::new();
            for id in sim.lattice().sites() {
                bytes.extend_from_slice(&id.get().to_le_bytes());
            }
            let cells = sim.cells();
            for k in 0..cells.len() as u32 {
                bytes.push(cells.cell_type(CellId::new(k)).index() as u8);
            }
            fs::write(out.join(format!("lattice-{t:06}.bin")), bytes)?;
        }
        if t >= until {
            break;
        }
        sim.step();
    }
    series.flush()?;
    fs::write(
        out.join("timing.txt"),
        format!("{:.1} {}\n", start.elapsed().as_secs_f64(), until),
    )?;
    Ok(())
}
