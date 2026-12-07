//! Runs under Node via `wasm-pack test --node crates/tissue-sim-wasm`.
//!
//! The determinism fixture is shared with the native integration tests, so a pass here
//! means the WebAssembly build follows bit-for-bit the same trajectory as the native one.

#![cfg(target_arch = "wasm32")]

use tissue_sim_wasm::{TissueSimulation, default_project, parse_project, project_to_yaml};
use wasm_bindgen_test::*;

const CONFIG: &str = include_str!("../../tissue-sim-core/tests/fixtures/determinism_config.json");
const EXPECTED: &str =
    include_str!("../../tissue-sim-core/tests/fixtures/determinism_expected.json");

fn expected(key: &str) -> String {
    let v: serde_json::Value = serde_json::from_str(EXPECTED).unwrap();
    v[key].to_string().trim_matches('"').to_owned()
}

#[wasm_bindgen_test]
fn matches_native_determinism_fixture() {
    let mut sim = TissueSimulation::new(CONFIG).unwrap();
    assert!(!sim.is_ready());
    // Equilibrate in small batches, as the Web Worker does.
    while !sim.advance_initialization(10_000.0).unwrap() {}
    assert!(sim.is_ready());
    assert_eq!(sim.state_hash(), expected("hash_after_init"));
    let run_mcs: f64 = expected("run_mcs").parse().unwrap();
    // Split the run into uneven batches: the trajectory must not depend on batching.
    sim.run_attempts(12_345.0).unwrap();
    sim.run_until_mcs(run_mcs).unwrap();
    assert_eq!(sim.state_hash(), expected("hash_after_run"));
    assert_eq!(sim.accepted().to_string(), expected("accepted_after_run"));
}

#[wasm_bindgen_test]
fn matches_native_morphogenesis_fixture() {
    let config = include_str!("../../tissue-sim-core/tests/fixtures/morphogenesis_config.json");
    let expected: serde_json::Value = serde_json::from_str(include_str!(
        "../../tissue-sim-core/tests/fixtures/morphogenesis_expected.json"
    ))
    .unwrap();
    let key = |k: &str| expected[k].to_string().trim_matches('"').to_owned();
    let mut sim = TissueSimulation::new(config).unwrap();
    while !sim.advance_initialization(777.0).unwrap() {}
    assert_eq!(sim.state_hash(), key("hash_after_init"));
    sim.run_attempts(1_234.0).unwrap();
    sim.run_until_mcs(key("run_mcs").parse().unwrap()).unwrap();
    assert_eq!(sim.state_hash(), key("hash_after_run"));
    assert_eq!(sim.accepted().to_string(), key("accepted_after_run"));
    assert_eq!(sim.field_names(), vec!["activator", "inhibitor", "sam"]);
    assert_eq!(sim.get_field("activator").unwrap().length(), 40 * 60);
    assert!(sim.get_field("nope").is_none());
    assert!(!sim.get_morphogenesis().unwrap().is_null());
}

#[wasm_bindgen_test]
fn lattice_and_types_have_expected_shape() {
    let mut sim = TissueSimulation::new(CONFIG).unwrap();
    while !sim.advance_initialization(1e7).unwrap() {}
    let lattice = sim.get_lattice();
    assert_eq!(lattice.length(), 60 * 60);
    let types = sim.get_cell_types();
    assert_eq!(types.len(), 50);
    assert_eq!(types[0], 0);
    assert!(types[1..].iter().all(|&t| t == 1 || t == 2));
    sim.step(1.0).unwrap();
    assert_eq!(sim.mcs(), 1.0);
    assert_eq!(sim.attempts(), 16.0 * 3600.0);
}

#[wasm_bindgen_test]
fn rejects_invalid_arguments() {
    assert!(TissueSimulation::new("{\"bogus\": 1}").is_err());
    assert!(TissueSimulation::new("{\"width\": 2}").is_err());
    let mut sim = TissueSimulation::new(CONFIG).unwrap();
    // Not ready yet.
    assert!(sim.run_attempts(10.0).is_err());
    while !sim.advance_initialization(1e7).unwrap() {}
    assert!(sim.run_attempts(-1.0).is_err());
    assert!(sim.run_attempts(1.5).is_err());
    assert!(sim.run_attempts(f64::NAN).is_err());
    assert!(sim.run_attempts(1e300).is_err());
    assert!(sim.set_temperature(-2.0).is_err());
    assert!(sim.set_area_constraint(f64::INFINITY).is_err());
    let hash = sim.state_hash();
    assert!(sim.reset("{\"width\": 2}").is_err());
    assert_eq!(sim.state_hash(), hash);
}

#[wasm_bindgen_test]
fn projects_round_trip_between_yaml_and_json() {
    let yaml = include_str!("../../../projects/quick-demo.yaml");
    let json = parse_project(yaml).unwrap();
    let parsed: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(parsed["name"], "quick-demo");
    assert_eq!(parsed["simulation"]["width"], 120);
    let saved = project_to_yaml(&json).unwrap();
    assert!(saved.starts_with("# TissueSim project\n"));
    assert_eq!(parse_project(&saved).unwrap(), json);

    // The simulation part of a project drives the engine directly.
    let sim = TissueSimulation::new(&parsed["simulation"].to_string()).unwrap();
    assert_eq!(sim.width(), 120);

    let default: serde_json::Value = serde_json::from_str(&default_project()).unwrap();
    assert_eq!(default["version"], 1);
    assert!(parse_project("name: x\nsimulation:\n  temprature: 3\n").is_err());
    assert!(project_to_yaml("{\"name\": \"\"}").is_err());
}

#[wasm_bindgen_test]
fn matches_native_golden_digests() {
    // The option-coverage cases of the native golden test: the WebAssembly build must
    // reproduce every digest, including the measured values.
    let doc: serde_json::Value = serde_json::from_str(include_str!(
        "../../tissue-sim-core/tests/fixtures/golden_options.json"
    ))
    .unwrap();
    for case in doc["cases"].as_array().unwrap() {
        let config = serde_json::from_value(case["simulation"].clone()).unwrap();
        let got = tissue_sim_core::regression::RunDigest::compute(
            config,
            case["run_mcs"].as_u64().unwrap(),
        )
        .unwrap();
        let expected: tissue_sim_core::regression::RunDigest =
            serde_json::from_value(case["expected"].clone()).unwrap();
        assert_eq!(got, expected, "{}", case["name"]);
    }
}
