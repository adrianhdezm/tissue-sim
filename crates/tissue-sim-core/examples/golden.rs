//! Computes the golden run digests of `tests/fixtures/golden_options.json` and
//! `tests/fixtures/golden_projects.json`, compares them with the stored ones and, with
//! `--write`, stores the new values.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example golden              # options, check
//! cargo run --release -p tissue-sim-core --example golden -- --projects
//! cargo run --release -p tissue-sim-core --example golden -- --all --write
//! ```
//!
//! `--write` is for deliberate changes to the physics only: a commit that rewrites a
//! golden digest must say why the trajectory changed.

use std::path::{Path, PathBuf};

use serde_json::Value;
use tissue_sim_core::regression::RunDigest;
use tissue_sim_core::{Project, SimulationConfig};

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn config_of(case: &Value) -> SimulationConfig {
    if let Some(sim) = case.get("simulation") {
        serde_json::from_value(sim.clone()).expect("valid simulation config")
    } else {
        let path = repo_root().join(case["project"].as_str().expect("project path"));
        let text = std::fs::read_to_string(&path).expect("readable project");
        Project::from_yaml(&text).expect("valid project").simulation
    }
}

fn process(file: &str, write: bool) -> bool {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(file);
    let mut doc: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let cases = doc["cases"].as_array_mut().unwrap();
    let digests: Vec<RunDigest> = std::thread::scope(|scope| {
        let handles: Vec<_> = cases
            .iter()
            .map(|case| {
                let config = config_of(case);
                let mcs = case["run_mcs"].as_u64().unwrap();
                scope.spawn(move || RunDigest::compute(config, mcs).unwrap())
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut same = true;
    for (case, digest) in cases.iter_mut().zip(digests) {
        let name = case
            .get("name")
            .or_else(|| case.get("project"))
            .unwrap()
            .as_str()
            .unwrap()
            .to_owned();
        let new = serde_json::to_value(&digest).unwrap();
        let status = match case.get("expected") {
            Some(old) if *old == new => "same",
            Some(_) => {
                same = false;
                "CHANGED"
            }
            None => {
                same = false;
                "new"
            }
        };
        println!("{status:8} {name}: {new}");
        if write {
            case["expected"] = new;
        }
    }
    if write {
        std::fs::write(&path, serde_json::to_string_pretty(&doc).unwrap() + "\n").unwrap();
    }
    same
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let write = args.iter().any(|a| a == "--write");
    let all = args.iter().any(|a| a == "--all");
    let projects = all || args.iter().any(|a| a == "--projects");
    let options = all || !projects;
    let mut same = true;
    if options {
        same &= process("golden_options.json", write);
    }
    if projects {
        same &= process("golden_projects.json", write);
    }
    if !same && !write {
        std::process::exit(1);
    }
}
