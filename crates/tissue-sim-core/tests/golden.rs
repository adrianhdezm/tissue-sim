//! Golden run digests: every option the engine supports and every example project must
//! keep its trajectory and its measured values bit for bit. See
//! `tissue_sim_core::regression` and `examples/golden.rs` (which regenerates the digests
//! after a deliberate physics change).

use std::path::Path;

use serde_json::Value;
use tissue_sim_core::regression::RunDigest;
use tissue_sim_core::{Project, SimulationConfig};

fn config_of(case: &Value) -> SimulationConfig {
    if let Some(sim) = case.get("simulation") {
        serde_json::from_value(sim.clone()).expect("valid simulation config")
    } else {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let text = std::fs::read_to_string(root.join(case["project"].as_str().unwrap()))
            .expect("readable project");
        Project::from_yaml(&text).expect("valid project").simulation
    }
}

fn check(doc: &str) {
    let doc: Value = serde_json::from_str(doc).unwrap();
    let cases = doc["cases"].as_array().unwrap();
    let failures: Vec<String> = std::thread::scope(|scope| {
        let handles: Vec<_> = cases
            .iter()
            .map(|case| {
                scope.spawn(move || {
                    let name = case.get("name").or_else(|| case.get("project")).unwrap();
                    let expected: RunDigest =
                        serde_json::from_value(case["expected"].clone()).expect("expected");
                    let got =
                        RunDigest::compute(config_of(case), case["run_mcs"].as_u64().unwrap())
                            .unwrap();
                    (got != expected).then(|| format!("{name}: expected {expected:?}, got {got:?}"))
                })
            })
            .collect();
        handles
            .into_iter()
            .filter_map(|h| h.join().unwrap())
            .collect()
    });
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn every_option_keeps_its_golden_digest() {
    check(include_str!("fixtures/golden_options.json"));
}

/// Every example project, initialised in full and run for a few MCS. Slow in debug builds:
/// CI runs it with `cargo test --release -p tissue-sim-core --test golden -- --ignored`.
#[test]
#[ignore = "slow; run in release"]
fn every_example_project_keeps_its_golden_digest() {
    check(include_str!("fixtures/golden_projects.json"));
}
