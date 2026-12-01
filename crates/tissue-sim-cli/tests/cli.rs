//! End-to-end tests of the `tissue-sim` binary on tiny systems.

use std::path::PathBuf;
use std::process::Command;

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_tissue-sim"))
}

fn temp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("tissue-sim-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

const TINY: &[&str] = &[
    "--width",
    "60",
    "--height",
    "60",
    "--cells",
    "25",
    "--equilibration-mcs",
    "5",
    "--mcs",
    "20",
    "--quiet",
];

#[test]
fn reproduce_writes_all_outputs_and_figures_can_be_regenerated() {
    let out = temp_dir("reproduce");
    let status = bin()
        .args([
            "reproduce",
            "--experiment",
            "graner-glazier-1992",
            "--seed",
            "7",
            "--output",
        ])
        .arg(&out)
        .args(TINY)
        .status()
        .unwrap();
    assert!(status.success());
    for f in [
        "config.json",
        "metadata.json",
        "fits.json",
        "measurements_raw.csv",
        "measurements_annealed.csv",
        "figures/figure1.svg",
        "figures/figure2a.svg",
        "figures/figure2b.svg",
        "snapshots/t00000_annealed.json",
        "snapshots/t00001_annealed.png",
        "snapshots/t00020_raw.json",
    ] {
        assert!(out.join(f).is_file(), "missing {f}");
    }
    let meta: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("metadata.json")).unwrap()).unwrap();
    assert_eq!(meta["seed"], 7);
    // The tiny system shortens the published 400 MCS equilibration: not a reproduction.
    assert_eq!(meta["mode"], "exploration");
    assert_eq!(
        meta["protocol_deviations"],
        serde_json::json!(["simulation.initialization.equilibration_mcs"])
    );
    assert_eq!(meta["version"], env!("CARGO_PKG_VERSION"));
    assert!(meta["performance"]["attempts_per_second"].as_f64().unwrap() > 0.0);

    // The CSV holds actual observations: attempts grow by 16 × 3600 per MCS.
    let csv = std::fs::read_to_string(out.join("measurements_raw.csv")).unwrap();
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let (i_mcs, i_att) = (
        header.iter().position(|&c| c == "mcs").unwrap(),
        header.iter().position(|&c| c == "attempts").unwrap(),
    );
    for line in lines {
        let v: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        assert_eq!(v[i_att], v[i_mcs] * 16.0 * 3600.0);
    }

    // Re-running with the same seed reproduces the trajectory exactly.
    let again = temp_dir("reproduce-again");
    assert!(
        bin()
            .args(["reproduce", "--seed", "7", "--output"])
            .arg(&again)
            .args(TINY)
            .status()
            .unwrap()
            .success()
    );
    let hash = |d: &PathBuf| {
        let m: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(d.join("metadata.json")).unwrap())
                .unwrap();
        m["final_state_hash"].clone()
    };
    assert_eq!(hash(&out), hash(&again));
    assert_eq!(
        std::fs::read_to_string(out.join("measurements_annealed.csv")).unwrap(),
        std::fs::read_to_string(again.join("measurements_annealed.csv")).unwrap()
    );

    std::fs::remove_dir_all(out.join("figures")).unwrap();
    assert!(
        bin()
            .arg("figures")
            .arg("--run")
            .arg(&out)
            .status()
            .unwrap()
            .success()
    );
    assert!(out.join("figures/figure2a.svg").is_file());

    // Refuses to overwrite without --force.
    let refused = bin()
        .args(["reproduce", "--output"])
        .arg(&out)
        .args(TINY)
        .output()
        .unwrap();
    assert!(!refused.status.success());
    assert!(String::from_utf8_lossy(&refused.stderr).contains("--force"));

    let _ = std::fs::remove_dir_all(out);
    let _ = std::fs::remove_dir_all(again);
}

#[test]
fn changed_physics_is_labelled_exploration() {
    let out = temp_dir("explore");
    let status = bin()
        .args(["reproduce", "--temperature", "4", "--output"])
        .arg(&out)
        .args(TINY)
        .status()
        .unwrap();
    assert!(status.success());
    let meta: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("metadata.json")).unwrap()).unwrap();
    assert_eq!(meta["mode"], "exploration");
    let deviations = meta["protocol_deviations"].as_array().unwrap();
    assert!(deviations.contains(&serde_json::json!("simulation.temperature")));
    let _ = std::fs::remove_dir_all(out);
}

#[test]
fn sweep_runs_each_seed_and_summarises() {
    let out = temp_dir("sweep");
    let status = bin()
        .args(["sweep", "--seeds", "1,2", "--jobs", "2", "--output"])
        .arg(&out)
        .args(TINY)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(out.join("seed-1/measurements_annealed.csv").is_file());
    assert!(out.join("seed-2/figures/figure1.svg").is_file());
    let summary: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["seeds"], serde_json::json!([1, 2]));
    assert_eq!(
        summary["statistics_over_seeds"]["fraction_dark_light_t20"]["n"],
        2
    );
    // The summary can be rebuilt from the saved per-seed outputs alone.
    let before = std::fs::read_to_string(out.join("summary.csv")).unwrap();
    std::fs::remove_file(out.join("summary.csv")).unwrap();
    assert!(
        bin()
            .arg("summarize")
            .arg("--sweep")
            .arg(&out)
            .status()
            .unwrap()
            .success()
    );
    assert_eq!(
        std::fs::read_to_string(out.join("summary.csv")).unwrap(),
        before
    );
    let _ = std::fs::remove_dir_all(out);
}

#[test]
fn invalid_input_reports_clear_errors() {
    let out = bin()
        .args(["reproduce", "--experiment", "nope"])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("unknown experiment preset `nope`"), "{err}");

    let out = bin()
        .args(["reproduce", "--temperature=-1", "--quiet", "--output"])
        .arg(temp_dir("bad"))
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("temperature"));

    let cfg = temp_dir("badcfg");
    std::fs::create_dir_all(&cfg).unwrap();
    let path = cfg.join("c.json");
    std::fs::write(&path, r#"{"name": "x"}"#).unwrap();
    let out = bin()
        .arg("run")
        .arg("--config")
        .arg(&path)
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("could not parse configuration"));
    let _ = std::fs::remove_dir_all(cfg);
}

#[test]
fn preset_prints_valid_configuration() {
    let out = bin()
        .args(["preset", "graner-glazier-1992"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    let parsed = tissue_sim_core::ExperimentConfig::from_json(&text).unwrap();
    assert_eq!(
        parsed,
        tissue_sim_core::ExperimentConfig::graner_glazier_1992()
    );
}
