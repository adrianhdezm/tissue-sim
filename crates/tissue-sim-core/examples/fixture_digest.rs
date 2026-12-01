//! Prints the digests recorded in `tests/fixtures/determinism_expected.json`.
//!
//! `cargo run -p tissue-sim-core --example fixture_digest`

use tissue_sim_core::{Simulation, SimulationConfig};

fn main() {
    let config: SimulationConfig =
        serde_json::from_str(include_str!("../tests/fixtures/determinism_config.json")).unwrap();
    let run_mcs = 20;
    let mut sim = Simulation::new(config).unwrap();
    let init = sim.state_hash();
    sim.run(run_mcs);
    println!(
        "{{\n  \"run_mcs\": {run_mcs},\n  \"hash_after_init\": \"{init:016x}\",\n  \"hash_after_run\": \"{:016x}\",\n  \"accepted_after_run\": {}\n}}",
        sim.state_hash(),
        sim.accepted()
    );
}
