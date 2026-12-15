//! Runs under Node via `wasm-pack test --node crates/tissue-sim-wasm`.
//!
//! The determinism fixture is shared with the native integration tests, so a pass here
//! means the WebAssembly build follows bit-for-bit the same trajectory as the native one.

#![cfg(target_arch = "wasm32")]

use tissue_sim_wasm::{
    TissueSimulation, browser_issues, check_pif, default_project, parse_project, project_to_yaml,
    validate_project,
};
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

#[wasm_bindgen_test]
fn slices_a_3d_lattice_and_enforces_the_browser_limit() {
    let mut config: serde_json::Value = serde_json::from_str(CONFIG).unwrap();
    config["width"] = 12.into();
    config["height"] = 10.into();
    config["depth"] = 8.into();
    config["target_cell_area"] = 27.into();
    config["initialization"]["cell_count"] = 8.into();
    let sim = TissueSimulation::new(&config.to_string()).unwrap();
    assert_eq!(sim.depth(), 8);
    let full = sim.get_lattice().to_vec();
    let xy = sim.get_slice(2, 3).to_vec();
    assert_eq!(xy, full[3 * 120..4 * 120]);
    let xz = sim.get_slice(1, 4).to_vec();
    assert_eq!(xz.len(), 12 * 8);
    assert_eq!(xz[2 * 12 + 5], full[(2 * 10 + 4) * 12 + 5]);
    let yz = sim.get_slice(0, 7).to_vec();
    assert_eq!(yz.len(), 10 * 8);
    assert_eq!(yz[6 * 10 + 9], full[(6 * 10 + 9) * 12 + 7]);
    // Out-of-range positions are clamped to the last slice.
    assert_eq!(sim.get_slice(2, 99).to_vec(), full[7 * 120..]);
    assert!(sim.get_field_slice("activator", 2, 0).is_none());

    config["width"] = 193.into();
    config["height"] = 192.into();
    config["depth"] = 192.into();
    assert!(TissueSimulation::new(&config.to_string()).is_err());
    config["width"] = 192.into();
    assert!(TissueSimulation::new(&config.to_string()).is_ok());
}

#[wasm_bindgen_test]
fn loads_the_cickovski_2005_projects() {
    // The web app imports every case-study project; the 2D ones must also match the
    // native golden digests (the 3D ones are too slow for a debug WebAssembly test).
    let golden: serde_json::Value = serde_json::from_str(include_str!(
        "../../tissue-sim-core/tests/fixtures/golden_projects.json"
    ))
    .unwrap();
    let projects = [
        (
            "2d",
            include_str!("../../../projects/cickovski-2005/cickovski-2005-limb-2d.yaml"),
        ),
        (
            "2d-no-apical-zone",
            include_str!(
                "../../../projects/cickovski-2005/cickovski-2005-limb-2d-no-apical-zone.yaml"
            ),
        ),
        (
            "3d",
            include_str!("../../../projects/cickovski-2005/cickovski-2005-limb-3d.yaml"),
        ),
        (
            "3d-no-apical-zone",
            include_str!(
                "../../../projects/cickovski-2005/cickovski-2005-limb-3d-no-apical-zone.yaml"
            ),
        ),
    ];
    for (variant, yaml) in projects {
        let json = parse_project(yaml).unwrap();
        validate_project(&json, false).unwrap();
        if variant.starts_with("3d") {
            continue;
        }
        let path = format!("projects/cickovski-2005/cickovski-2005-limb-{variant}.yaml");
        let case = golden["cases"]
            .as_array()
            .unwrap()
            .iter()
            .find(|c| c["project"] == path.as_str())
            .unwrap();
        let project: serde_json::Value = serde_json::from_str(&json).unwrap();
        let mut sim = TissueSimulation::new(&project["simulation"].to_string()).unwrap();
        while !sim.advance_initialization(1e6).unwrap() {}
        assert_eq!(
            sim.state_hash(),
            case["expected"]["hash_after_init"],
            "{variant}"
        );
        sim.step(case["run_mcs"].as_f64().unwrap()).unwrap();
        assert_eq!(
            sim.state_hash(),
            case["expected"]["hash_after_run"],
            "{variant}"
        );
        assert_eq!(sim.type_names(), ["non_condensing", "condensing"]);
    }
}

#[wasm_bindgen_test]
fn runs_the_immune_cell_blocks_like_the_native_engine() {
    // Frozen rods, the scattered initial condition, persistence with stop signals and
    // dendrites (Beltman et al. 2007): the small golden case must match its native digests,
    // and the case-study projects must load.
    let golden: serde_json::Value = serde_json::from_str(include_str!(
        "../../tissue-sim-core/tests/fixtures/golden_options.json"
    ))
    .unwrap();
    let case = golden["cases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == "motility-beltman")
        .unwrap();
    let mut sim = TissueSimulation::new(&case["simulation"].to_string()).unwrap();
    while !sim.advance_initialization(1e6).unwrap() {}
    assert_eq!(sim.state_hash(), case["expected"]["hash_after_init"]);
    sim.step(case["run_mcs"].as_f64().unwrap()).unwrap();
    assert_eq!(sim.state_hash(), case["expected"]["hash_after_run"]);

    for yaml in [
        include_str!("../../../projects/beltman-2007/beltman-2007-no-antigen.yaml"),
        include_str!("../../../projects/beltman-2007/beltman-2007-stop-adhesion-500-slow.yaml"),
    ] {
        let json = parse_project(yaml).unwrap();
        validate_project(&json, false).unwrap();
    }
}

#[wasm_bindgen_test]
fn browser_issues_name_every_reason() {
    let fits = parse_project(include_str!("../../../projects/cell-sorting-3d.yaml")).unwrap();
    assert!(browser_issues(&fits, false).unwrap().is_empty());
    assert!(validate_project(&fits, false).is_ok());

    let tumour = parse_project(include_str!(
        "../../../projects/shirinifard-2009/shirinifard-2009-no-angiogenesis.yaml"
    ))
    .unwrap();
    // 180³ fits the browser; only the PIF file is missing.
    let issues = browser_issues(&tumour, false).unwrap();
    assert_eq!(issues.len(), 1, "{issues:?}");
    assert!(issues[0].contains("TumorVasc3D_180x180x180.pif"));
    assert!(validate_project(&tumour, false).is_err());
    assert!(browser_issues(&tumour, true).unwrap().is_empty());

    let mut big: serde_json::Value = serde_json::from_str(&tumour).unwrap();
    big["simulation"]["width"] = 240.into();
    big["simulation"]["height"] = 240.into();
    big["simulation"]["depth"] = 240.into();
    let issues = browser_issues(&big.to_string(), true).unwrap();
    assert_eq!(issues.len(), 1, "{issues:?}");
    assert!(issues[0].contains("240 × 240 × 240") && issues[0].contains("192³"));
}

#[wasm_bindgen_test]
fn reads_pif_initial_conditions() {
    let tumour: serde_json::Value = serde_json::from_str(
        &parse_project(include_str!(
            "../../../projects/shirinifard-2009/shirinifard-2009-no-angiogenesis.yaml"
        ))
        .unwrap(),
    )
    .unwrap();
    let config = tumour["simulation"].to_string();
    let pif = include_str!("../../../projects/shirinifard-2009/TumorVasc3D_180x180x180.pif");
    // 1 tumour cell, 1620 vascular and 54 inactive neovascular cells.
    assert_eq!(check_pif(&config, pif).unwrap(), 1675);
    let mut sim = TissueSimulation::from_pif(&config, pif).unwrap();
    while !sim.advance_initialization(1e9).unwrap() {}
    assert_eq!(sim.depth(), 180);
    let lattice = sim.get_lattice().to_vec();
    assert_eq!(lattice.iter().copied().max(), Some(1675));
    assert!(check_pif(&config, "1 Unknown 0 0 0 0 0 0\n").is_err());
    assert!(check_pif(&config, "1 Normal 0 200 0 0 0 0\n").is_err());
}
