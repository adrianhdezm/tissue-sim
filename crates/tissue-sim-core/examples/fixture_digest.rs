//! Prints state digests of a simulation configuration.
//!
//! * No arguments: the digests recorded in `tests/fixtures/determinism_expected.json`.
//! * `fixture_digest morphogenesis`: the digests recorded in
//!   `tests/fixtures/morphogenesis_expected.json`.
//! * `fixture_digest <project.yaml> <mcs>`: digests of a project after
//!   initialisation and after `<mcs>` MCS (to compare with the web app's "State digest").
//!
//! `cargo run --release -p tissue-sim-core --example fixture_digest`

use tissue_sim_core::{Project, Simulation, SimulationConfig};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (config, run_mcs): (SimulationConfig, u64) = match args.as_slice() {
        [_, which] if which == "morphogenesis" => (
            serde_json::from_str(include_str!("../tests/fixtures/morphogenesis_config.json"))
                .unwrap(),
            12,
        ),
        [_, path, mcs] => {
            let text = std::fs::read_to_string(path).expect("readable project");
            let project = Project::from_yaml(&text).expect("valid project");
            (project.simulation, mcs.parse().expect("integer MCS"))
        }
        _ => (
            serde_json::from_str(include_str!("../tests/fixtures/determinism_config.json"))
                .unwrap(),
            20,
        ),
    };
    let mut sim = Simulation::new(config).unwrap();
    let init = sim.state_hash();
    sim.run(run_mcs);
    println!(
        "{{\n  \"run_mcs\": {run_mcs},\n  \"hash_after_init\": \"{init:016x}\",\n  \"hash_after_run\": \"{:016x}\",\n  \"accepted_after_run\": {}\n}}",
        sim.state_hash(),
        sim.accepted()
    );
}
