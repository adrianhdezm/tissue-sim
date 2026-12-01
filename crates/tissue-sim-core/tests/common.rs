//! Shared helpers for integration tests (included with `mod common;`).

#![allow(dead_code)]

use tissue_sim_core::{ExperimentConfig, SimulationConfig};

/// Reference physics on a small, fast lattice.
pub fn small_config(seed: u64, cells: u32, side: u32, equilibration_mcs: u32) -> SimulationConfig {
    let mut c = ExperimentConfig::graner_glazier_1992().simulation;
    c.seed = seed;
    c.width = side;
    c.height = side;
    c.initialization.cell_count = cells;
    c.initialization.equilibration_mcs = equilibration_mcs;
    c
}

/// Configuration of the cross-platform determinism fixture (shared with the WASM tests).
pub fn determinism_config() -> SimulationConfig {
    serde_json::from_str(include_str!("fixtures/determinism_config.json")).unwrap()
}
