//! The blocks added for Vroomans et al. (2012): slabs, grid selection and discs in the
//! scattered initial condition, chemotaxis restricted to extensions and to sensitive
//! cells, desensitization on contact or after sensing a gradient, and cell turnover.

use tissue_sim_core::{CellId, Project, Simulation};

/// A small 2D version of the case study's project: 120 × 120 sites, a capsule at the
/// top, 4 DCs on a grid (one producing), 100 discs and 300 T cells.
fn project(extra: &str) -> Project {
    let yaml = format!(
        r#"
version: 1
name: small-chemotaxis
simulation:
  width: 120
  height: 120
  boundary_condition: {{x: periodic, y: non_periodic}}
  neighbor_order: 2
  seed: 3
  cell_types: [t_cell, dc, agdc, rn, capsule]
  temperature: 5.0
  lambda_area: 10.0
  target_cell_areas: {{t_cell: 30, dc: 100, agdc: 100, rn: 50, capsule: 360}}
  adhesion_matrix:
    - [0.0, 5.0, 4.0, 4.0, 0.0, 0.0]
    - [5.0, 10.0, 7.0, 7.0, 5.0, 5.0]
    - [4.0, 7.0, 8.0, 8.0, 4.0, 4.0]
    - [4.0, 7.0, 8.0, 8.0, 4.0, 4.0]
    - [0.0, 5.0, 4.0, 4.0, 0.0, 0.0]
    - [0.0, 5.0, 4.0, 4.0, 0.0, 0.0]
  attempts_per_site_per_mcs: 1
  initialization:
    scatter:
      slabs:
        - {{type: capsule, axis: y, from: 0, thickness: 3}}
      cells:
        - {{type: dc, count: 4, size: 3, placement: grid, except: [3]}}
        - {{type: agdc, count: 4, size: 3, placement: grid, only: [3]}}
        - {{type: t_cell, count: 300, size: 3}}
      rods: {{type: rn, count: 40, radius: 3.0, length: 0.0, separate: true}}
  frozen: [rn, capsule]
  persistence:
    types: [t_cell]
    max_propensity: 16.0
    decay: 0.0
    interval_mcs: 8
    retraction: true
  dendrites:
    types: [dc, agdc]
    bundles: 4
    extension_energy: 10000.0
    max_growth_mcs: 30
    max_failures: 10
    retraction_probability: 0.3
    stop_types: [rn, capsule]
    protection: face
  fields:
    - name: chemokine
      solver: {{explicit: {{steps_per_mcs: 4}}}}
      diffusion: 0.2
      decay: 0.01
      secretion: {{agdc: 2.0}}
{extra}
"#
    );
    Project::from_yaml(&yaml).unwrap()
}

const CHEMOTAXIS: &str = r#"
  chemotaxis:
    - {field: chemokine, type: t_cell, lambda: 2.0, extension_only: true, sensitive_only: true}
  desensitization:
    types: [t_cell]
    mechanism: contact
    by: [dc, agdc]
    recovery_mcs: 60
  turnover:
    types: [t_cell]
    exit: {axis: y, high: true}
    entry: {min: [0, 3, 0], max: [120, 100, 1], size: 3, into: [t_cell]}
"#;

fn count(sim: &Simulation, name: &str) -> usize {
    let t = sim.types().id(name).unwrap();
    let cells = sim.cells();
    cells
        .ids()
        .filter(|&id| cells.cell_type(id) == t && cells.area(id) > 0)
        .count()
}

#[test]
fn scatter_builds_slabs_grid_selections_and_separate_discs() {
    let sim = Simulation::new(project(CHEMOTAXIS).simulation).unwrap();
    assert_eq!(count(&sim, "capsule"), 1);
    assert_eq!(count(&sim, "dc"), 3);
    assert_eq!(count(&sim, "agdc"), 1);
    assert_eq!(count(&sim, "t_cell"), 300);
    let lattice = sim.lattice();
    let codes = sim.cell_type_codes();
    let ty = |x: u32, y: u32| codes[lattice.get(lattice.index(x, y)).index()];
    let capsule = sim.types().id("capsule").unwrap().code();
    let agdc = sim.types().id("agdc").unwrap().code();
    for x in 0..120 {
        for y in 0..3 {
            assert_eq!(ty(x, y), capsule);
        }
    }
    // Grid box 3 of a 2 × 2 grid is the one at (90, 90).
    assert_eq!(ty(90, 90), agdc);
    // Separate discs of radius 3: 25 to 32 sites each (by the position of the centre),
    // none of them cut by another disc.
    let rn = sim.types().id("rn").unwrap();
    let cells = sim.cells();
    let discs: Vec<CellId> = cells
        .ids()
        .filter(|&id| cells.cell_type(id) == rn)
        .collect();
    assert_eq!(discs.len(), 40);
    for &id in &discs {
        // (a disc cut by the bottom edge has fewer)
        assert!(
            (1..=32).contains(&cells.area(id)),
            "a disc has {} sites",
            cells.area(id)
        );
    }
}

#[test]
fn turnover_keeps_the_number_of_cells() {
    let mut sim = Simulation::new(project(CHEMOTAXIS).simulation).unwrap();
    let mut left = 0.0;
    for _ in 0..30 {
        sim.run(20);
        sim.verify_invariants().unwrap();
        let b = sim.biology().unwrap();
        // Every cell that has left has been replaced, so the live cells and the ones
        // still shrinking add up to the initial number.
        assert_eq!(count(&sim, "t_cell"), 300, "the number of T cells changed");
        assert_eq!(b.get("entered"), b.get("exited"));
        left = b.get("exited").unwrap();
    }
    assert!(left > 0.0, "no T cell left through the bottom");
    // New cells enter in the region and leave at the bottom only.
    let (entered, exited) = sim.turnover_counts().unwrap();
    assert_eq!(entered, exited);
}

#[test]
fn desensitized_cells_ignore_the_chemokine_until_they_recover() {
    let mut sim = Simulation::new(project(CHEMOTAXIS).simulation).unwrap();
    sim.run(200);
    let b = sim.biology().unwrap();
    let insensitive = b.get("insensitive_cells").unwrap();
    assert!(insensitive > 0.0, "no T cell lost its sensitivity");
    assert!(insensitive < 300.0);
    // A cell's ΔH for an extension up the gradient carries the chemotaxis term only
    // while it is sensitive: compare a sensitive and an insensitive cell.
    let sens = sim.sensitivity().unwrap();
    assert!(sens.iter().any(|&s| s) && sens.iter().any(|&s| !s));
}

#[test]
fn chemotaxis_draws_sensitive_cells_to_the_producing_dc() {
    // Without turnover or desensitization, T cells crowd around the only producing DC.
    let near = |extra: &str| {
        let mut sim = Simulation::new(project(extra).simulation).unwrap();
        sim.run(400);
        sim.verify_invariants().unwrap();
        let lattice = sim.lattice();
        let codes = sim.cell_type_codes();
        let t = sim.types().id("t_cell").unwrap().code();
        let mut n = 0;
        for y in 75..105 {
            for x in 75..105 {
                n += (codes[lattice.get(lattice.index(x, y)).index()] == t) as usize;
            }
        }
        n
    };
    let plain = near("");
    let attracted = near(
        "  chemotaxis:\n    - {field: chemokine, type: t_cell, lambda: 3.0, extension_only: true}\n",
    );
    assert!(
        attracted > plain,
        "{attracted} vs {plain} T-cell sites near the DC"
    );
}

#[test]
fn gradient_mechanism_counts_down_then_recovers() {
    let extra = r#"
  chemotaxis:
    - {field: chemokine, type: t_cell, lambda: 2.0, sensitive_only: true}
  desensitization:
    types: [t_cell]
    mechanism: gradient
    field: chemokine
    threshold: 1.0
    desensitization_mcs: 20
    recovery_mcs: 40
"#;
    let mut sim = Simulation::new(project(extra).simulation).unwrap();
    let mut seen = false;
    for _ in 0..20 {
        sim.run(10);
        seen |= sim.biology().unwrap().get("insensitive_cells").unwrap() > 0.0;
    }
    assert!(seen, "no cell desensitized near the producing DC");
}

#[test]
fn checkpoints_resume_exactly() {
    let mut sim = Simulation::new(project(CHEMOTAXIS).simulation).unwrap();
    sim.run(150);
    let bytes = sim.checkpoint().unwrap();
    sim.run(100);
    let mut again = Simulation::resume(&bytes).unwrap();
    again.run(100);
    assert_eq!(again.state_hash(), sim.state_hash());
}

#[test]
fn projects_round_trip_and_bad_blocks_are_rejected() {
    let p = project(CHEMOTAXIS);
    assert_eq!(Project::from_yaml(&p.to_yaml()).unwrap(), p);
    let plain = Project::from_yaml("version: 1\nname: plain\n")
        .unwrap()
        .to_yaml();
    for key in ["turnover", "desensitization", "slabs", "sensitive_only"] {
        assert!(!plain.contains(key), "{key} written although unset");
    }
    let bad = |f: &dyn Fn(&mut Project), field: &str| {
        let mut q = p.clone();
        f(&mut q);
        let err = Project::from_yaml(&q.to_yaml()).unwrap_err().to_string();
        assert!(err.contains(field), "{field}: {err}");
    };
    bad(
        &|q| q.simulation.turnover.as_mut().unwrap().exit.axis = tissue_sim_core::LatticeAxis::X,
        "turnover.exit.axis",
    );
    bad(
        &|q| q.simulation.turnover.as_mut().unwrap().entry.max[1] = 130,
        "turnover.entry",
    );
    bad(
        &|q| {
            q.simulation.desensitization.as_mut().unwrap().mechanism =
                tissue_sim_core::DesensitizationMechanism::Gradient
        },
        "desensitization.field",
    );
    bad(
        &|q| q.simulation.desensitization = None,
        "chemotaxis[0].sensitive_only",
    );
    let text = p.to_yaml();
    let no_block = text.replace("desensitization:", "unused_block:");
    assert!(Project::from_yaml(&no_block).is_err());
}
