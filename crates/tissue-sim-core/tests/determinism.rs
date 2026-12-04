//! Reproducibility: identical seeds give identical trajectories, and the trajectory of
//! the fixture configuration is pinned so that native and WebAssembly builds (and future
//! versions) can be compared against the same digest.

mod common;

use tissue_sim_core::Simulation;

#[derive(serde::Deserialize)]
struct Expected {
    run_mcs: u64,
    hash_after_init: String,
    hash_after_run: String,
    accepted_after_run: u64,
}

fn expected() -> Expected {
    serde_json::from_str(include_str!("fixtures/determinism_expected.json")).unwrap()
}

#[test]
fn fixture_trajectory_is_pinned() {
    let exp = expected();
    let mut sim = Simulation::new(common::determinism_config()).unwrap();
    assert_eq!(format!("{:016x}", sim.state_hash()), exp.hash_after_init);
    sim.run(exp.run_mcs);
    assert_eq!(format!("{:016x}", sim.state_hash()), exp.hash_after_run);
    assert_eq!(sim.accepted(), exp.accepted_after_run);
}

#[test]
fn same_seed_same_measurement_series() {
    let series = |seed| {
        let mut sim = Simulation::new(common::small_config(seed, 36, 60, 10)).unwrap();
        (0..5)
            .map(|_| {
                sim.run(2);
                sim.annealed(2).measurements()
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(series(11), series(11));
    assert_ne!(series(11), series(12));
}

#[test]
fn morphogenesis_fixture_trajectory_is_pinned() {
    // Reaction–diffusion, SAM, haptotaxis, growth, division, differentiation and a growing
    // domain; the WebAssembly tests check the same digests.
    let exp: Expected =
        serde_json::from_str(include_str!("fixtures/morphogenesis_expected.json")).unwrap();
    let config = serde_json::from_str(include_str!("fixtures/morphogenesis_config.json")).unwrap();
    let mut sim = Simulation::new(config).unwrap();
    assert_eq!(format!("{:016x}", sim.state_hash()), exp.hash_after_init);
    sim.run(exp.run_mcs);
    assert_eq!(format!("{:016x}", sim.state_hash()), exp.hash_after_run);
    assert_eq!(sim.accepted(), exp.accepted_after_run);
    let m = sim.morphogenesis().unwrap();
    assert!(m.divisions > 0 && m.differentiations > 0, "{m:?}");
}
