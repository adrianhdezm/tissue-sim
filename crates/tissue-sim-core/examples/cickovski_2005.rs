//! The limb case study of Cickovski et al. (2005): runs the projects in
//! `projects/cickovski-2005/` and prints, at regular times, the domain and tissue
//! lengths, the cells, the condensing fraction, the condensations and the connectivity
//! of the non-condensing zone, then the wall clock time.
//!
//! The non-condensing zone is every site of the current domain that no condensing cell
//! occupies (non-condensing cells and the medium between them), so it splits only where
//! condensations cut through the limb: the observable behind the paper's Fig. 7 claim
//! that it disconnects in 2D without the apical zone but stays connected in 3D. Two
//! numbers describe it: the parts of the whole zone, and the parts of its distal end (the
//! last 20 sites of the domain), where a condensation that reaches the tip splits the
//! growing front in two. `docs/case-studies/cickovski-2005/` quotes the output.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example cickovski_2005 -- \
//!     projects/cickovski-2005/cickovski-2005-limb-3d.yaml [every_mcs] [until_mcs] [seed]
//! ```

use std::time::Instant;

use tissue_sim_core::{Project, Side, Simulation, SimulationSnapshot};

/// Distal end of the domain examined for a split growing front (sites).
const TIP: u32 = 20;

/// The sites between `from` and `to` sites from the proximal side (to the domain tip).
fn band(snapshot: &SimulationSnapshot, side: Side, from: u32, to: u32) -> SimulationSnapshot {
    let (w, h, d) = (snapshot.width, snapshot.height, snapshot.depth.max(1));
    let mut cropped = snapshot.clone();
    match side {
        Side::Front => {
            let (a, b) = (from.min(d), to.min(d));
            let plane = (w * h) as usize;
            cropped.lattice = snapshot.lattice[a as usize * plane..b as usize * plane].to_vec();
            cropped.depth = b - a;
        }
        Side::Bottom if d == 1 => {
            let (a, b) = (from.min(h), to.min(h));
            cropped.lattice =
                snapshot.lattice[((h - b) * w) as usize..((h - a) * w) as usize].to_vec();
            cropped.height = b - a;
        }
        _ => unimplemented!("the case study grows from the front (3D) or the bottom (2D)"),
    }
    cropped
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let path = args
        .first()
        .ok_or("usage: cickovski_2005 PROJECT.yaml [every_mcs] [until_mcs] [seed]")?;
    let mut project = Project::from_yaml(&std::fs::read_to_string(path)?)?;
    let every: u64 = args.get(1).map_or(Ok(250), |s| s.parse())?;
    let until: u64 = args
        .get(2)
        .map_or(Ok(project.protocol.simulation_mcs), |s| s.parse())?;
    if let Some(seed) = args.get(3) {
        project.simulation.seed = seed.parse()?;
    }
    let types = project.simulation.types();
    let non_condensing = types.id("non_condensing").ok_or("no non_condensing type")?;
    let condensing = types.id("condensing").ok_or("no condensing type")?;
    let side = project
        .simulation
        .morphogenesis
        .as_ref()
        .ok_or("not a morphogenesis project")?
        .proximal_side;
    let start = Instant::now();
    let mut sim = Simulation::new(project.simulation)?;
    let init = start.elapsed().as_secs_f64();
    println!(
        "# {} (seed {}), initial condition in {init:.1} s",
        project.name,
        sim.config().seed
    );
    println!(
        "| MCS | domain | cells | condensing cells | condensations | non-condensing zone: parts (≥ 1 %) | largest part | parts at the tip | wall clock (s) |"
    );
    println!("|---|---|---|---|---|---|---|---|---|");
    let mut t = 0;
    loop {
        let m = sim.measurements();
        let morph = sim.morphogenesis().ok_or("not a morphogenesis project")?;
        let snapshot = sim.snapshot();
        let length = morph.domain_length.ceil() as u32;
        let limb = band(&snapshot, side, 0, length);
        let tip = band(&snapshot, side, length.saturating_sub(TIP), length);
        let zone_types = [0, non_condensing.code()];
        let zone = limb.type_components(&zone_types);
        let tip_zone = tip.type_components(&zone_types);
        let condensations = limb.type_components(&[condensing.code()]);
        let count = |c: tissue_sim_core::CellType| {
            m.get(&format!("{}_cells", types.name(c))).unwrap_or(0.0)
        };
        println!(
            "| {t} | {:.0} | {} | {:.3} | {} | {} | {:.3} | {} | {:.0} |",
            morph.domain_length,
            m.active_cells,
            count(condensing) / m.active_cells as f64,
            condensations.count_at_least(0.02),
            zone.count_at_least(0.01),
            zone.largest_fraction(),
            tip_zone.count_at_least(0.01),
            start.elapsed().as_secs_f64(),
        );
        if t >= until {
            break;
        }
        let step = every.min(until - t);
        sim.run(step);
        t += step;
    }
    println!(
        "\n{} MCS in {:.1} s ({:.1} M attempts/s)",
        until,
        start.elapsed().as_secs_f64(),
        sim.attempts() as f64 / start.elapsed().as_secs_f64() / 1e6
    );
    Ok(())
}
