//! Compares the two neighbour-lookup strategies on a 2D and on 3D lattices: attempts per second and
//! bytes per site (see `docs/performance.md`).
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example neighbor_lookup [-- SIDE...]
//! ```

use std::time::Instant;

use tissue_sim_core::neighborhood::NeighborLookup;
use tissue_sim_core::{Simulation, SimulationConfig};

fn config(side: u32, order: u32, lookup: NeighborLookup) -> SimulationConfig {
    let mut c = SimulationConfig::default();
    (c.width, c.height, c.depth) = (side, side, side);
    c.neighbor_order = Some(order);
    c.neighbor_lookup = lookup;
    c.temperature = 40.0;
    c.lambda_area = 5.0;
    c.target_cell_area = 125;
    c.attempts_per_site_per_mcs = 1;
    // An aggregate filling about a third of the box.
    c.initialization.cell_count = (side * side * side / 3 / 125).max(1);
    c.initialization.equilibration_mcs = 0;
    c
}

fn main() {
    let sides: Vec<u32> = std::env::args()
        .skip(1)
        .map(|a| a.parse().expect("side"))
        .collect();
    let sides = if sides.is_empty() {
        vec![64, 128]
    } else {
        sides
    };
    println!("| Lattice | Order | Lookup | Bytes/site | M attempts/s |");
    println!("|---|---|---|---|---|");
    // 2D: the 400-cell Graner–Glazier setting on 300².
    for order in 1..=2 {
        for lookup in [NeighborLookup::Table, NeighborLookup::Offsets] {
            let mut c = SimulationConfig::default();
            (c.width, c.height) = (300, 300);
            c.neighbor_order = Some(order);
            c.neighbor_lookup = lookup;
            c.initialization.equilibration_mcs = 0;
            let mut sim = Simulation::new(c).unwrap();
            sim.run(1);
            let start = Instant::now();
            sim.run(20);
            let rate = (20 * sim.attempts_per_mcs()) as f64 / start.elapsed().as_secs_f64();
            let bytes = sim.neighbor_memory() as f64 / 90_000.0;
            println!(
                "| 300² | {order} | {lookup:?} | {bytes:.1} | {:.1} |",
                rate / 1e6
            );
        }
    }
    for side in sides {
        for order in 1..=3 {
            for lookup in [NeighborLookup::Table, NeighborLookup::Offsets] {
                let c = config(side, order, lookup);
                c.validate().unwrap();
                let mut sim = Simulation::new(c).unwrap();
                sim.run(1); // warm-up
                let mcs = (8_000_000 / (side as u64).pow(3)).max(2);
                let start = Instant::now();
                sim.run(mcs);
                let rate = (mcs * sim.attempts_per_mcs()) as f64 / start.elapsed().as_secs_f64();
                let bytes = sim.neighbor_memory() as f64 / (side as f64).powi(3);
                println!(
                    "| {side}³ | {order} | {lookup:?} | {bytes:.1} | {:.1} |",
                    rate / 1e6
                );
            }
        }
    }
}
