//! What the connectivity constraint does to a project: runs it with the constraint as
//! written, without it, or strict, and prints at regular times the cells split into more
//! than one piece (face-connected, as the engine's `fragmented_cells`, and 26-connected;
//! 8-connected in 2D) among the types the project constrains, with the run speed.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example connectivity_3d -- \
//!     PROJECT.yaml [every_mcs] [until_mcs] [off|on|strict|exact] [proposal_order]
//! ```
//!
//! `on` keeps the project's `connectivity` (or constrains every type if it has none),
//! `off` removes it, `strict` adds `connectivity_strict`, `exact` `connectivity_exact`. `proposal_order` overrides
//! `proposal_neighbor_order`.

use std::collections::{HashMap, HashSet};
use std::time::Instant;

use tissue_sim_core::neighborhood::BoundaryCondition;
use tissue_sim_core::{CellId, Project, Simulation};

type Error = Box<dyn std::error::Error>;

/// Cells of the watched types (by type index) whose sites, joined through shared faces
/// (`faces`) or through any of the 26 (2D: 8) box neighbours, form more than one piece
/// (union–find, periodic axes wrapped).
fn split(sim: &Simulation, faces: bool, watched: &[bool]) -> u32 {
    let l = sim.lattice();
    let cells = sim.cells();
    let g = sim.config().geometry();
    let dims = g.dims();
    let n = l.len();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn find(p: &mut [u32], mut x: u32) -> u32 {
        while p[x as usize] != x {
            p[x as usize] = p[p[x as usize] as usize];
            x = p[x as usize];
        }
        x
    }
    let zs: &[i64] = if g.dim() == 3 { &[-1, 0, 1] } else { &[0] };
    let mut offsets = Vec::new();
    for &dz in zs {
        for dy in -1..=1i64 {
            for dx in -1..=1i64 {
                let norm = dx.abs() + dy.abs() + dz.abs();
                if norm > 0 && (!faces || norm == 1) {
                    offsets.push([dx, dy, dz]);
                }
            }
        }
    }
    let watch = |id: CellId| !id.is_medium() && watched[cells.cell_type(id).index()];
    for i in 0..n {
        let id = l.get(i);
        if !watch(id) {
            continue;
        }
        let (x, y, z) = g.coords3(i);
        'offsets: for o in &offsets {
            let mut c = [0u32; 3];
            for a in 0..3 {
                let v = [x, y, z][a] as i64 + o[a];
                let m = dims[a] as i64;
                if (v < 0 || v >= m) && g.boundaries.axis(a) == BoundaryCondition::NonPeriodic {
                    continue 'offsets;
                }
                c[a] = v.rem_euclid(m) as u32;
            }
            let j = g.index(c[0], c[1], c[2]);
            if j > i && l.get(j) == id {
                let (a, b) = (find(&mut parent, i as u32), find(&mut parent, j as u32));
                if a != b {
                    parent[a.max(b) as usize] = a.min(b);
                }
            }
        }
    }
    let mut root = HashMap::new();
    let mut split = HashSet::new();
    for i in 0..n {
        let id = l.get(i);
        if !watch(id) {
            continue;
        }
        let r = find(&mut parent, i as u32);
        if *root.entry(id).or_insert(r) != r {
            split.insert(id);
        }
    }
    split.len() as u32
}

fn main() -> Result<(), Error> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let path = args.first().ok_or(
        "usage: connectivity_3d PROJECT.yaml [every] [until] [off|on|strict|exact] [proposal_order]",
    )?;
    let every: u64 = args.get(1).map_or(Ok(100), |s| s.parse())?;
    let until: u64 = args.get(2).map_or(Ok(1000), |s| s.parse())?;
    let mode = args.get(3).map_or("on", String::as_str);
    let mut project = Project::from_yaml(&std::fs::read_to_string(path)?)?;
    let s = &mut project.simulation;
    // The types watched: the project's constrained types, or every type.
    let listed = if s.connectivity.is_empty() {
        s.cell_types.clone()
    } else {
        s.connectivity.clone()
    };
    let mut watched = vec![false; 256];
    for (k, name) in s.cell_types.iter().enumerate() {
        watched[k + 1] = listed.contains(name);
    }
    match mode {
        "off" => {
            s.connectivity.clear();
            s.connectivity_penalty = 0.0;
        }
        "on" | "strict" | "exact" => {
            if s.connectivity.is_empty() {
                s.connectivity = s.cell_types.clone();
            }
            s.connectivity_strict = mode == "strict";
            s.connectivity_exact = mode == "exact";
        }
        other => return Err(format!("unknown mode {other}").into()),
    }
    if let Some(p) = args.get(4) {
        s.proposal_neighbor_order = Some(p.parse()?);
    }
    let mut sim = Simulation::new(project.simulation)?;
    println!(
        "mode {mode}; types {}; mcs, cells, split (faces), split (26 / 8), MCS/s",
        listed.join(" ")
    );
    let started = Instant::now();
    let report = |sim: &Simulation, done: u64, rate: f64| {
        let cells = sim.cells();
        let count = (1..cells.len() as u32)
            .map(CellId::new)
            .filter(|&id| cells.area(id) > 0 && watched[cells.cell_type(id).index()])
            .count();
        println!(
            "{}, {}, {}, {}, {:.2}",
            done,
            count,
            split(sim, true, &watched),
            split(sim, false, &watched),
            rate
        );
    };
    report(&sim, 0, 0.0);
    let mut done = 0u64;
    while done < until {
        let step = every.min(until - done);
        let t = Instant::now();
        sim.run(step);
        done += step;
        report(&sim, done, step as f64 / t.elapsed().as_secs_f64());
    }
    println!("wall clock {:.1} s", started.elapsed().as_secs_f64());
    Ok(())
}
