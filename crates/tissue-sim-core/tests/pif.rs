//! PIF import and export: a snapshot written as PIF and read back starts a simulation
//! with the same cells, and that start is deterministic.

#![allow(clippy::field_reassign_with_default)]

use tissue_sim_core::{Initializer, Simulation, SimulationConfig, pif};

fn config_3d() -> SimulationConfig {
    let mut c = SimulationConfig::default();
    (c.width, c.height, c.depth) = (20, 18, 16);
    c.neighbor_order = Some(2);
    c.temperature = 6.0;
    c.target_cell_area = 40;
    c.initialization.cell_count = 20;
    c.initialization.equilibration_mcs = 3;
    c
}

#[test]
fn a_written_pif_reads_back_as_the_same_lattice() {
    let mut sim = Simulation::new(config_3d()).unwrap();
    sim.run(2);
    let snapshot = sim.snapshot();
    let text = pif::write(&snapshot);

    let mut c = config_3d();
    c.initialization.pif = Some("initial.pif".into());
    let layout = pif::parse(&text, &c.geometry(), &c.types()).unwrap();
    assert_eq!(layout.cell_count(), sim.measurements().active_cells);
    let start = |c: SimulationConfig| {
        let layout = pif::parse(&text, &c.geometry(), &c.types()).unwrap();
        Initializer::from_layout(c, layout).unwrap().finish()
    };
    let mut from_file = start(c.clone());
    from_file.verify_invariants().unwrap();
    assert_eq!(from_file.mcs(), 0.0);
    // Same partition of the lattice into cells and the same types (ids are renumbered in
    // order of first appearance).
    let (a, b) = (snapshot.lattice.clone(), from_file.snapshot().lattice);
    let mut map = std::collections::HashMap::new();
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(*map.entry(*x).or_insert(*y), *y);
        assert_eq!(
            snapshot.cell_types[*x as usize],
            from_file.snapshot().cell_types[*y as usize]
        );
    }
    // Writing it again gives the same text up to the ids: the same number of lines.
    assert_eq!(
        pif::write(&from_file.snapshot()).lines().count(),
        text.lines().count()
    );
    // Deterministic, and it runs.
    let mut again = start(c);
    from_file.run(3);
    again.run(3);
    assert_eq!(from_file.state_hash(), again.state_hash());
}

#[test]
fn a_pif_project_needs_its_file() {
    let mut c = config_3d();
    c.initialization.pif = Some("initial.pif".into());
    c.validate().unwrap();
    let err = Simulation::new(c).unwrap_err().to_string();
    assert!(err.contains("from_layout"), "{err}");
}
