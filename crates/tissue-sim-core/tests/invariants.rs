//! Invariants that must hold throughout a run, checked through the public API only.

mod common;

use tissue_sim_core::{BoundaryCondition, CellType, Neighborhood, Simulation};

#[test]
fn invariants_hold_over_long_runs() {
    for (seed, nb, bc) in [
        (1, Neighborhood::Moore, BoundaryCondition::Periodic),
        (2, Neighborhood::Moore, BoundaryCondition::NonPeriodic),
        (3, Neighborhood::VonNeumann, BoundaryCondition::Periodic),
    ] {
        let mut config = common::small_config(seed, 64, 80, 20);
        config.neighborhood = nb;
        config.boundary_condition = bc.into();
        let sites = (config.width * config.height) as u64;
        let mut sim = Simulation::new(config).unwrap();
        sim.verify_invariants().unwrap();
        for _ in 0..10 {
            sim.run(5);
            sim.verify_invariants().unwrap();
            let m = sim.measurements();
            assert!(m.values().iter().all(|v| v.is_finite()));
            if m.boundary_total > 0.0 {
                assert!((m.fraction_sum() - 1.0).abs() < 1e-12);
            }
            let total_area: u64 = sim.cells().areas().iter().map(|&a| a as u64).sum();
            assert_eq!(total_area, sites);
            assert_eq!(
                m.aggregate_area + sim.cells().area(tissue_sim_core::CellId::MEDIUM) as u64,
                sites
            );
        }
    }
}

#[test]
fn medium_is_unconstrained() {
    // Changing λ rescales the area energy but the medium's (huge) deviation from its
    // zero target never enters it.
    let config = common::small_config(4, 25, 50, 10);
    let mut sim = Simulation::new(config).unwrap();
    let e1 = sim.energy().area;
    sim.set_lambda_area(2.0).unwrap();
    let e2 = sim.energy().area;
    assert!((e2 - 2.0 * e1).abs() < 1e-9);
    let expected: f64 = sim
        .cells()
        .ids()
        .map(|id| {
            let d = sim.cells().area(id) as f64 - sim.cells().target_area(id) as f64;
            2.0 * d * d
        })
        .sum();
    assert!((e2 - expected).abs() < 1e-9);
    assert_eq!(
        sim.cells().cell_type(tissue_sim_core::CellId::MEDIUM),
        CellType::Medium
    );
}

#[test]
fn snapshot_annealing_leaves_primary_untouched_through_public_api() {
    let mut a = Simulation::new(common::small_config(5, 36, 60, 10)).unwrap();
    let mut b = a.clone();
    a.run(3);
    b.run(3);
    let annealed = a.annealed(2);
    assert_eq!(annealed.annealing_mcs(), 2);
    assert_eq!(annealed.measurements().mcs, a.measurements().mcs);
    a.run(3);
    b.run(3);
    assert_eq!(a.state_hash(), b.state_hash());
}

#[test]
fn equilibration_rounds_the_aggregate() {
    // A square of side s has perimeter 4s; a disc of equal area has 2√(π)·s ≈ 3.54 s.
    // After equilibration the (pixel-edge) perimeter must fall well below the square's.
    let mut config = common::small_config(6, 100, 100, 0);
    let square = Simulation::new(config.clone()).unwrap().measurements();
    config.initialization.equilibration_mcs = 200;
    let rounded = Simulation::new(config).unwrap().measurements();
    assert!(
        rounded.aggregate_perimeter < 0.97 * square.aggregate_perimeter,
        "{} vs {}",
        rounded.aggregate_perimeter,
        square.aggregate_perimeter
    );
    assert_eq!(rounded.active_cells, 100);
}
