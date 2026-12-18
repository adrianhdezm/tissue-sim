//! The immune-cell blocks after Beltman et al. (2007): frozen types, the scattered initial
//! condition, persistent motility with stop signals and dendrites.

use tissue_sim_core::{DendriteProtection, Project, Simulation};

/// A small version of the case study's project: 30³ sites, 40 T cells, 4 DCs, 60 rods.
fn project(extra: &str) -> Project {
    let yaml = format!(
        r#"
version: 1
name: small-immune
simulation:
  width: 30
  height: 30
  depth: 30
  neighbor_order: 3
  seed: 7
  cell_types: [nst, st, dc, agdc, rn]
  temperature: 500.0
  lambda_area: 500.0
  target_cell_areas: {{nst: 64, st: 64, dc: 400, agdc: 400, rn: 50}}
  adhesion_matrix:
    - [0.0, 500.0, 500.0, 500.0, 500.0, 0.0]
    - [500.0, 1000.0, 1000.0, 998.0, 998.0, 100.0]
    - [500.0, 1000.0, 1000.0, 998.0, 400.0, 100.0]
    - [500.0, 998.0, 998.0, 1000.0, 1000.0, 500.0]
    - [500.0, 998.0, 400.0, 1000.0, 1000.0, 500.0]
    - [0.0, 100.0, 100.0, 500.0, 500.0, 0.0]
  attempts_per_site_per_mcs: 1
  initialization:
    scatter:
      cells:
        - {{type: agdc, count: 1, size: 3, placement: grid}}
        - {{type: dc, count: 3, size: 3}}
        - {{type: st, count: 10, size: 3}}
        - {{type: nst, count: 30, size: 3}}
      rods: {{type: rn, count: 60, radius: 1.0, length: 10.0}}
  frozen: [rn]
{extra}
"#
    );
    Project::from_yaml(&yaml).unwrap()
}

const ALL: &str = r#"
  persistence:
    types: [nst, st]
    retraction: true
    stop: {types: [st], by: [agdc], at_updates: true, passive: true}
  dendrites:
    types: [dc, agdc]
    bundles: 10
    stop_types: [rn]
    contact: {with: [st], types: [agdc], retraction_probability: 0.01}
"#;

fn count(sim: &Simulation, name: &str) -> usize {
    let t = sim.types().id(name).unwrap();
    let cells = sim.cells();
    cells.ids().filter(|&id| cells.cell_type(id) == t).count()
}

#[test]
fn scatter_places_every_cell_and_rods_stay_frozen() {
    let p = project(ALL);
    let mut sim = Simulation::new(p.simulation.clone()).unwrap();
    for (name, n) in [("agdc", 1), ("dc", 3), ("st", 10), ("nst", 30)] {
        assert_eq!(count(&sim, name), n, "{name}");
    }
    let rods = count(&sim, "rn");
    assert!(rods > 50 && rods <= 60, "{rods} rods");
    // The grid cell sits in the middle of the lattice (a 1×1×1 grid).
    let ag = sim.types().id("agdc").unwrap();
    let first = sim
        .cells()
        .ids()
        .find(|&id| sim.cells().cell_type(id) == ag)
        .unwrap();
    assert_eq!(sim.lattice().get(sim.lattice().index3(15, 15, 15)), first);
    let rn = sim.types().id("rn").unwrap();
    let rod_sites = |sim: &Simulation| -> Vec<(usize, u32)> {
        let codes = sim.cell_type_codes();
        sim.lattice()
            .sites()
            .iter()
            .enumerate()
            .filter(|(_, id)| codes[id.index()] == rn.code())
            .map(|(s, id)| (s, id.get()))
            .collect()
    };
    let before = rod_sites(&sim);
    sim.run(30);
    assert_eq!(rod_sites(&sim), before, "a frozen rod changed");
    // The cells grew towards their targets.
    let st = sim.types().id("st").unwrap();
    let cells = sim.cells();
    let mean: f64 = cells
        .ids()
        .filter(|&id| cells.cell_type(id) == st)
        .map(|id| cells.area(id) as f64)
        .sum::<f64>()
        / 10.0;
    assert!(mean > 50.0, "mean T-cell volume {mean}");
}

#[test]
fn invariants_hold_with_every_block() {
    let mut sim = Simulation::new(project(ALL).simulation).unwrap();
    sim.verify_invariants().unwrap();
    for _ in 0..12 {
        sim.run(5);
        sim.verify_invariants().unwrap();
    }
    let b = sim.biology().unwrap();
    assert!(b.get("bundle_sites").unwrap() > 0.0, "no dendrite grew");
}

#[test]
fn checkpoints_resume_exactly() {
    let mut sim = Simulation::new(project(ALL).simulation).unwrap();
    sim.run(25);
    let bytes = sim.checkpoint().unwrap();
    sim.run(25);
    let mut resumed = Simulation::resume(&bytes).unwrap();
    resumed.verify_invariants().unwrap();
    resumed.run(25);
    assert_eq!(resumed.state_hash(), sim.state_hash());
    assert_eq!(resumed.lattice().sites(), sim.lattice().sites());
}

#[test]
fn same_seed_same_trajectory() {
    let run = || {
        let mut sim = Simulation::new(project(ALL).simulation).unwrap();
        sim.run(20);
        sim.state_hash()
    };
    assert_eq!(run(), run());
}

/// The case study's engine options: a permutation sweep, and T cells that pick a random
/// direction when they barely moved.
const SWEEP: &str = r#"
  sweep: permutation
  persistence:
    types: [nst, st]
    retraction: true
    min_displacement: 1.5
    on_stop: random
    restart: 0.5
    stop: {types: [st], by: [agdc], at_updates: true, passive: true}
"#;

#[test]
fn permutation_sweep_and_stop_rule_resume_exactly() {
    let mut sim = Simulation::new(project(SWEEP).simulation).unwrap();
    sim.run(25);
    sim.verify_invariants().unwrap();
    let bytes = sim.checkpoint().unwrap();
    sim.run(25);
    let mut resumed = Simulation::resume(&bytes).unwrap();
    resumed.verify_invariants().unwrap();
    resumed.run(25);
    assert_eq!(resumed.state_hash(), sim.state_hash());
    assert_eq!(resumed.lattice().sites(), sim.lattice().sites());
    // A checkpoint cut short inside the sweep order is refused, not misread.
    assert!(Simulation::resume(&bytes[..bytes.len() - 3]).is_err());
}

#[test]
fn sweep_and_stop_rule_change_the_dynamics() {
    let run = |extra: &str| {
        let mut sim = Simulation::new(project(extra).simulation).unwrap();
        sim.run(20);
        sim.state_hash()
    };
    let random = "  persistence:\n    types: [nst, st]\n";
    let perm = "  sweep: permutation\n  persistence:\n    types: [nst, st]\n";
    let stop =
        "  persistence:\n    types: [nst, st]\n    min_displacement: 1.5\n    on_stop: random\n";
    assert_ne!(run(random), run(perm));
    assert_ne!(run(random), run(stop));
    // T cells still travel under the permutation sweep.
    assert!(travel(perm, 60) > 2.0 * travel("  sweep: permutation\n", 60));
}

/// The readings tested against the paper's Fig. 2A: displacements between whole-site
/// centres, and a stop that draws a random polarity with μ from the turning rule.
#[test]
fn whole_site_centres_and_turn_on_stop_change_the_dynamics_and_resume() {
    let base = "  sweep: permutation\n  persistence:\n    types: [nst, st]\n    interval_mcs: 5\n";
    let whole = format!("{base}    whole_site_centres: true\n");
    let random = format!("{base}    min_displacement: 1.5\n    on_stop: random\n");
    let turn = format!("{base}    min_displacement: 1.5\n    on_stop: turn\n");
    let run = |extra: &str| {
        let mut sim = Simulation::new(project(extra).simulation).unwrap();
        sim.run(30);
        sim.verify_invariants().unwrap();
        sim.state_hash()
    };
    assert_ne!(run(base), run(&whole));
    assert_ne!(run(&random), run(&turn));
    for extra in [&whole, &turn] {
        let p = project(extra);
        assert_eq!(Project::from_yaml(&p.to_yaml()).unwrap(), p);
        let mut sim = Simulation::new(p.simulation).unwrap();
        sim.run(12);
        let bytes = sim.checkpoint().unwrap();
        sim.run(12);
        let mut resumed = Simulation::resume(&bytes).unwrap();
        resumed.run(12);
        assert_eq!(resumed.state_hash(), sim.state_hash());
    }
}

/// Mean distance travelled by the T cells' centres over `mcs` MCS (minimum image).
fn travel(extra: &str, mcs: u64) -> f64 {
    let mut sim = Simulation::new(project(extra).simulation).unwrap();
    sim.run(20);
    let centres = |sim: &Simulation| {
        let l = sim.lattice();
        let codes = sim.cell_type_codes();
        let mut acc = std::collections::BTreeMap::<u32, ([f64; 3], [f64; 3], f64)>::new();
        for (s, id) in l.sites().iter().enumerate() {
            if codes[id.index()] != 1 && codes[id.index()] != 2 {
                continue;
            }
            let (x, y, z) = l.coords3(s);
            let p = [x as f64, y as f64, z as f64];
            let e = acc.entry(id.get()).or_insert((p, [0.0; 3], 0.0));
            for (a, &x) in p.iter().enumerate() {
                let mut d = x - e.0[a];
                d -= 30.0 * (d / 30.0).round();
                e.1[a] += d;
            }
            e.2 += 1.0;
        }
        acc.into_iter()
            .map(|(id, (o, s, n))| (id, [0, 1, 2].map(|a| o[a] + s[a] / n)))
            .collect::<std::collections::BTreeMap<_, _>>()
    };
    let a = centres(&sim);
    sim.run(mcs);
    let b = centres(&sim);
    let mut total = 0.0;
    for (id, p) in &a {
        let q = b[id];
        let d2: f64 = (0..3)
            .map(|k| {
                let mut d = q[k] - p[k];
                d -= 30.0 * (d / 30.0).round();
                d * d
            })
            .sum();
        total += d2.sqrt();
    }
    total / a.len() as f64
}

#[test]
fn persistence_makes_t_cells_travel() {
    let still = travel("", 60);
    let moving = travel("  persistence:\n    types: [nst, st]\n", 60);
    assert!(moving > 2.0 * still, "persistent {moving} vs plain {still}");
}

#[test]
fn stop_signals_silence_receivers_in_contact() {
    let p = project(
        "  persistence:\n    types: [nst, st]\n    stop: {types: [nst, st], by: [dc, agdc]}\n",
    );
    let mut sim = Simulation::new(p.simulation).unwrap();
    sim.run(40);
    let b = sim.biology().unwrap();
    let stopped = b.get("stopped_cells").unwrap();
    assert!(stopped > 0.0, "no T cell touches a DC");
    assert!(b.get("propensity_mean").unwrap() < 6000.0);
}

#[test]
fn stop_signals_at_updates_change_only_at_updates() {
    let p = project(
        "  persistence:\n    types: [nst, st]\n    interval_mcs: 10\n    \
         stop: {types: [nst, st], by: [dc, agdc], at_updates: true}\n",
    );
    let mut sim = Simulation::new(p.simulation).unwrap();
    let mut changes = std::collections::BTreeSet::new();
    let mut last = None;
    for t in 1..=60u32 {
        sim.run(1);
        let stopped = sim.biology().unwrap().get("stopped_cells").unwrap();
        if last.is_some_and(|l| l != stopped) {
            changes.insert(t % 10);
        }
        last = Some(stopped);
    }
    assert!(!changes.is_empty(), "the stopped count never changed");
    assert_eq!(
        changes.len(),
        1,
        "changes at residues {changes:?} of the interval"
    );
}

#[test]
fn passive_stopped_cells_change_the_dynamics() {
    let run = |passive: bool| {
        let p = project(&format!(
            "  persistence:\n    types: [nst, st]\n    retraction: true\n    \
             stop: {{types: [nst, st], by: [dc, agdc], passive: {passive}}}\n"
        ));
        let mut sim = Simulation::new(p.simulation).unwrap();
        sim.run(30);
        sim.state_hash()
    };
    assert_ne!(run(false), run(true));
}

#[test]
fn face_sensing_changes_the_dynamics() {
    let run = |face: bool| {
        let p = project(&ALL.replace(
            "retraction_probability: 0.01}",
            &format!("retraction_probability: 0.01, face: {face}}}"),
        ));
        assert_eq!(
            p.simulation
                .dendrites
                .as_ref()
                .unwrap()
                .contact
                .as_ref()
                .unwrap()
                .face,
            face
        );
        let again = Project::from_yaml(&p.to_yaml()).unwrap();
        assert_eq!(again, p);
        let mut sim = Simulation::new(p.simulation).unwrap();
        sim.run(150);
        sim.verify_invariants().unwrap();
        sim.state_hash()
    };
    assert_ne!(run(false), run(true));
}

#[test]
fn face_protection_changes_the_dynamics() {
    let run = |face: bool| {
        let yaml = if face {
            ALL.replace(
                "    stop_types: [rn]\n",
                "    stop_types: [rn]\n    protection: face\n",
            )
        } else {
            ALL.to_string()
        };
        let p = project(&yaml);
        let expected = if face {
            DendriteProtection::Face
        } else {
            DendriteProtection::Box
        };
        assert_eq!(
            p.simulation.dendrites.as_ref().unwrap().protection,
            expected
        );
        let again = Project::from_yaml(&p.to_yaml()).unwrap();
        assert_eq!(again, p);
        let mut sim = Simulation::new(p.simulation).unwrap();
        sim.run(150);
        sim.verify_invariants().unwrap();
        sim.state_hash()
    };
    assert_ne!(run(false), run(true));
}

#[test]
fn projects_round_trip_through_yaml() {
    let p = project(ALL);
    let again = Project::from_yaml(&p.to_yaml()).unwrap();
    assert_eq!(again, p);
    let plain = Project::from_yaml("version: 1\nname: plain\n")
        .unwrap()
        .to_yaml();
    let sweep = project(SWEEP);
    assert_eq!(Project::from_yaml(&sweep.to_yaml()).unwrap(), sweep);
    for key in [
        "frozen",
        "persistence",
        "dendrites",
        "scatter",
        "sweep",
        "min_displacement",
        "on_stop",
        "restart",
        "whole_site_centres",
    ] {
        assert!(!plain.contains(key), "{key} written although unset");
    }
}

#[test]
fn bad_blocks_are_rejected() {
    for (extra, field) in [
        ("  persistence:\n    types: [rn]\n", "persistence.types"),
        ("  persistence:\n    types: [medium]\n", "persistence.types"),
        (
            "  persistence:\n    types: [nst]\n    stop: {types: [st], by: [agdc]}\n",
            "persistence.stop.types",
        ),
        (
            "  persistence:\n    types: [nst]\n    interval_mcs: 0\n",
            "persistence.interval_mcs",
        ),
        (
            "  persistence:\n    types: [nst, st]\n    stop: {types: [st], by: [agdc], passive: true}\n",
            "persistence.stop.passive",
        ),
        (
            "  persistence:\n    types: [nst]\n    min_displacement: -1.0\n",
            "persistence.min_displacement",
        ),
        (
            "  persistence:\n    types: [nst]\n    restart: 1.5\n",
            "persistence.restart",
        ),
        (
            "  dendrites:\n    types: [dc]\n    stop_types: [dc]\n",
            "dendrites.stop_types",
        ),
        (
            "  dendrites:\n    types: [dc]\n    retraction_probability: 2.0\n",
            "dendrites.retraction_probability",
        ),
        (
            "  dendrites:\n    types: [dc]\n    start_half_width: 20\n",
            "dendrites.start_half_width",
        ),
    ] {
        let text = format!("{}{}", base_yaml(), extra);
        let err = Project::from_yaml(&text).unwrap_err().to_string();
        assert!(err.contains(field), "{field}: {err}");
    }
    let grid = base_yaml().replace(
        "count: 1, size: 3, placement: grid",
        "count: 2, size: 3, placement: grid",
    );
    let err = Project::from_yaml(&grid).unwrap_err().to_string();
    assert!(err.contains("grid"), "{err}");
}

fn base_yaml() -> String {
    // The project of `project("")` as text, with the frozen list last so blocks can follow.
    r#"
version: 1
name: small-immune
simulation:
  width: 30
  height: 30
  depth: 30
  neighbor_order: 3
  cell_types: [nst, st, dc, agdc, rn]
  temperature: 500.0
  lambda_area: 500.0
  target_cell_areas: {nst: 64, st: 64, dc: 400, agdc: 400, rn: 50}
  adhesion_matrix:
    - [0.0, 500.0, 500.0, 500.0, 500.0, 0.0]
    - [500.0, 1000.0, 1000.0, 998.0, 998.0, 100.0]
    - [500.0, 1000.0, 1000.0, 998.0, 400.0, 100.0]
    - [500.0, 998.0, 998.0, 1000.0, 1000.0, 500.0]
    - [500.0, 998.0, 400.0, 1000.0, 1000.0, 500.0]
    - [0.0, 100.0, 100.0, 500.0, 500.0, 0.0]
  initialization:
    scatter:
      cells:
        - {type: agdc, count: 1, size: 3, placement: grid}
        - {type: nst, count: 30, size: 3}
  frozen: [rn]
"#
    .to_string()
}
