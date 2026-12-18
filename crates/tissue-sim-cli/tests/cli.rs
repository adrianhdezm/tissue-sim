//! End-to-end tests of the `tissue-sim` binary on tiny systems.

use std::path::{Path, PathBuf};
use std::process::Command;

use tissue_sim_core::{Project, ProtocolConfig, SimulationConfig};

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_tissue-sim"))
}

fn temp_dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("tissue-sim-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn projects_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../projects")
}

fn example(name: &str) -> PathBuf {
    projects_dir().join(format!("{name}.yaml"))
}

fn read_json(path: &Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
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
fn example_projects_are_valid() {
    // Projects directly in `projects/` (the web app's examples) and one level down (the
    // projects of a case study, e.g. `projects/glazier-graner-1993/`).
    let mut paths = Vec::new();
    for entry in std::fs::read_dir(projects_dir()).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            paths.extend(std::fs::read_dir(&path).unwrap().map(|e| e.unwrap().path()));
        } else {
            paths.push(path);
        }
    }
    let mut names = Vec::new();
    for path in paths {
        if path.extension().is_some_and(|e| e == "yaml") {
            let project = Project::from_yaml(&std::fs::read_to_string(&path).unwrap())
                .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            assert_eq!(
                Some(project.slug().as_str()),
                path.file_stem().and_then(|s| s.to_str()),
                "file name should match the project name"
            );
            names.push(project.name);
        }
    }
    assert!(names.len() >= 3, "{names:?}");
    assert!(
        names.iter().any(|n| n.starts_with("glazier-graner-1993-")),
        "case-study projects in subfolders should be checked too: {names:?}"
    );

    // The Graner–Glazier project uses the default physics and protocol on a larger system.
    let gg = Project::from_yaml(&std::fs::read_to_string(example("graner-glazier-1992")).unwrap())
        .unwrap();
    let mut expected = SimulationConfig::default();
    (expected.width, expected.height) = (300, 300);
    expected.initialization.cell_count = 1024;
    assert_eq!(gg.simulation, expected);
    assert_eq!(gg.protocol, ProtocolConfig::default());
    assert_eq!(gg.analysis.log_fits.unwrap().range_mcs, [5, 4000]);
}

#[test]
fn run_writes_all_outputs_and_figures_can_be_regenerated() {
    let out = temp_dir("run");
    let status = bin()
        .arg("run")
        .arg(example("graner-glazier-1992"))
        .args(["--seed", "7", "--output"])
        .arg(&out)
        .args(TINY)
        .status()
        .unwrap();
    assert!(status.success());
    for f in [
        "project.yaml",
        "metadata.json",
        "fits.json",
        "measurements_raw.csv",
        "measurements_annealed.csv",
        "type_correlation_raw.csv",
        "type_correlation_annealed.csv",
        "figures/snapshots.svg",
        "figures/boundaries_internal.svg",
        "figures/boundaries_edge_raw.svg",
        "snapshots/t00000_annealed.json",
        "snapshots/t00001_annealed.png",
        "snapshots/t00020_raw.json",
    ] {
        assert!(out.join(f).is_file(), "missing {f}");
    }
    // One correlation row per measurement row, C(r) within [-1, 1].
    let corr = std::fs::read_to_string(out.join("type_correlation_annealed.csv")).unwrap();
    let measured = std::fs::read_to_string(out.join("measurements_annealed.csv")).unwrap();
    assert_eq!(corr.lines().count(), measured.lines().count());
    assert!(corr.starts_with("mcs,c_1,c_2,"));
    for line in corr.lines().skip(1) {
        for v in line.split(',').skip(1) {
            let c: f64 = v.parse().unwrap();
            assert!((-1.0..=1.0).contains(&c), "{line}");
        }
    }
    let meta = read_json(&out.join("metadata.json"));
    assert_eq!(meta["seed"], 7);
    assert_eq!(meta["project"], "graner-glazier-1992");
    assert!(meta["reference"].as_str().unwrap().contains("Graner"));
    assert!(meta.get("mode").is_none());
    assert_eq!(meta["version"], env!("CARGO_PKG_VERSION"));
    assert!(meta["performance"]["attempts_per_second"].as_f64().unwrap() > 0.0);

    // The saved project is the project as run, overrides included.
    let saved =
        Project::from_yaml(&std::fs::read_to_string(out.join("project.yaml")).unwrap()).unwrap();
    assert_eq!(saved.simulation.seed, 7);
    assert_eq!(saved.simulation.width, 60);
    assert_eq!(saved.protocol.simulation_mcs, 20);
    let fits = read_json(&out.join("fits.json"));
    assert!(fits["annealed"]["fraction_dark_light"].is_object());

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

    // Running the saved project again reproduces the trajectory exactly.
    let again = temp_dir("run-again");
    assert!(
        bin()
            .arg("run")
            .arg(out.join("project.yaml"))
            .args(["--quiet", "--output"])
            .arg(&again)
            .status()
            .unwrap()
            .success()
    );
    let hash = |d: &PathBuf| read_json(&d.join("metadata.json"))["final_state_hash"].clone();
    assert_eq!(hash(&out), hash(&again));
    assert_eq!(
        std::fs::read_to_string(out.join("measurements_annealed.csv")).unwrap(),
        std::fs::read_to_string(again.join("measurements_annealed.csv")).unwrap()
    );

    std::fs::remove_dir_all(out.join("figures")).unwrap();
    std::fs::create_dir_all(out.join("figures")).unwrap();
    assert!(bin().arg("figures").arg(&out).status().unwrap().success());
    assert!(out.join("figures/boundaries_internal.svg").is_file());

    // Refuses to overwrite without --force.
    let refused = bin()
        .arg("run")
        .arg(example("quick-demo"))
        .arg("--output")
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
fn projects_without_analysis_write_no_fits() {
    let out = temp_dir("nofits");
    let status = bin()
        .arg("run")
        .arg(example("quick-demo"))
        .arg("--output")
        .arg(&out)
        .args(TINY)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(!out.join("fits.json").exists());
    assert!(out.join("figures/boundaries_internal.svg").is_file());
    assert_eq!(
        read_json(&out.join("metadata.json"))["reference"],
        serde_json::Value::Null
    );
    let _ = std::fs::remove_dir_all(out);
}

#[test]
fn new_writes_a_template_that_validates() {
    let dir = temp_dir("new");
    let path = dir.join("my run.yaml");
    assert!(bin().arg("new").arg(&path).status().unwrap().success());
    let project = Project::from_yaml(&std::fs::read_to_string(&path).unwrap()).unwrap();
    assert_eq!(project.name, "my run");
    assert_eq!(project.simulation, SimulationConfig::default());

    let again = bin().arg("new").arg(&path).output().unwrap();
    assert!(!again.status.success());
    assert!(String::from_utf8_lossy(&again.stderr).contains("--force"));

    let out = bin()
        .arg("validate")
        .arg(&path)
        .args(["--resolved", "--temperature", "4"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let resolved = Project::from_yaml(&String::from_utf8(out.stdout).unwrap()).unwrap();
    assert_eq!(resolved.simulation.temperature, 4.0);
    assert!(String::from_utf8_lossy(&out.stderr).starts_with("ok — my run"));
    let _ = std::fs::remove_dir_all(dir);
}

#[test]
fn sweep_runs_each_seed_and_summarises() {
    let out = temp_dir("sweep");
    let status = bin()
        .arg("sweep")
        .arg(example("graner-glazier-1992"))
        .args(["--seeds", "1,2", "--jobs", "2", "--output"])
        .arg(&out)
        .args(TINY)
        .status()
        .unwrap();
    assert!(status.success());
    assert!(out.join("seed-1/measurements_annealed.csv").is_file());
    assert!(out.join("seed-2/figures/snapshots.svg").is_file());
    assert!(out.join("boundaries_internal_seeds.svg").is_file());
    let summary = read_json(&out.join("summary.json"));
    assert_eq!(summary["seeds"], serde_json::json!([1, 2]));
    assert_eq!(
        summary["statistics_over_seeds"]["fraction_dark_light_t20"]["n"],
        2
    );
    assert_eq!(
        summary["statistics_over_seeds"]["fit_dark_light_slope"]["n"],
        2
    );
    // The summary can be rebuilt from the saved per-seed outputs alone.
    let before = std::fs::read_to_string(out.join("summary.csv")).unwrap();
    std::fs::remove_file(out.join("summary.csv")).unwrap();
    assert!(bin().arg("summarize").arg(&out).status().unwrap().success());
    assert_eq!(
        std::fs::read_to_string(out.join("summary.csv")).unwrap(),
        before
    );
    // Another analysis (summary times, no fits) applied to the saved runs.
    let analysis = out.join("analysis.yaml");
    std::fs::write(&analysis, "name: times\nanalysis:\n  summary_mcs: [3, 7]\n").unwrap();
    assert!(
        bin()
            .arg("summarize")
            .arg(&out)
            .arg("--analysis")
            .arg(&analysis)
            .status()
            .unwrap()
            .success()
    );
    let stats = &read_json(&out.join("summary.json"))["statistics_over_seeds"];
    assert_eq!(stats["fraction_dark_light_t3"]["n"], 2);
    assert_eq!(stats["fraction_dark_light_t7"]["n"], 2);
    assert!(stats.get("fraction_dark_light_t20").is_none());
    assert!(stats.get("fit_dark_light_slope").is_none());
    let _ = std::fs::remove_dir_all(out);
}

#[test]
fn invalid_input_reports_clear_errors() {
    let out = bin().args(["run", "does-not-exist.yaml"]).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("does-not-exist.yaml"));

    let out = bin()
        .arg("run")
        .arg(example("quick-demo"))
        .args(["--temperature=-1", "--quiet", "--output"])
        .arg(temp_dir("bad"))
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("temperature"));

    let cfg = temp_dir("badcfg");
    std::fs::create_dir_all(&cfg).unwrap();
    let path = cfg.join("p.yaml");
    std::fs::write(&path, "name: x\nsimulation:\n  temprature: 3\n").unwrap();
    let out = bin().arg("validate").arg(&path).output().unwrap();
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("could not parse project"), "{err}");
    assert!(err.contains("temprature"), "{err}");
    let _ = std::fs::remove_dir_all(cfg);
}
