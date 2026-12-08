//! 3D physics: the morphogenesis block on a 3D lattice (3D reaction–diffusion, the 3D
//! axis, division by a plane), density-triggered domain growth, and the 3D-only options'
//! validation.

#![allow(clippy::field_reassign_with_default)]

use tissue_sim_core::{
    AdhesionMatrix, BoundaryCondition, CellType, DensityTrigger, Division, DomainConfig,
    GrowthConfig, MorphogenesisConfig, Project, ReactionDiffusionConfig, Region, SamConfig, Side,
    Simulation, SimulationConfig, TypeValues,
};

/// A small 3D limb: light cells in a slab at the front (z = 0) of a 20 × 20 × 36 box,
/// growing towards the back.
fn limb_3d(seed: u64, division: Division) -> SimulationConfig {
    let mut c = SimulationConfig::default();
    (c.width, c.height, c.depth, c.seed) = (20, 20, 36, seed);
    c.boundary_condition = BoundaryCondition::NonPeriodic.into();
    c.neighbor_order = Some(3);
    c.proposal_neighbor_order = Some(1);
    c.lambda_area = 4.0;
    c.temperature = 30.0;
    c.target_cell_area = 64;
    c.adhesion_matrix = AdhesionMatrix::new([[0.0, 2.0, 2.0], [2.0, 3.0, 12.0], [2.0, 12.0, 12.0]]);
    c.attempts_per_site_per_mcs = 2;
    let init = &mut c.initialization;
    init.cell_count = 24;
    init.dark_fraction = 0.0;
    init.equilibration_mcs = 2;
    init.equilibration_cell_type = "light".into();
    init.region = Some(Region {
        x: 2,
        y: 2,
        z: 0,
        width: 16,
        height: 16,
        depth: 6,
    });
    c.morphogenesis = Some(MorphogenesisConfig {
        proximal_side: Side::Front,
        domain: Some(DomainConfig {
            initial_length: 10,
            growth_per_mcs: 0.0,
            start_mcs: 0,
            density_trigger: Some(DensityTrigger {
                threshold: 0.3,
                window: 4,
                growth: 3,
                pause_mcs: 1,
            }),
        }),
        reaction_diffusion: Some(ReactionDiffusionConfig {
            grid_scale: 2,
            dx: 0.05,
            dt: 5e-5,
            steps_per_mcs: 10,
            gamma: vec![(0, 80.0)],
            initial_noise: 0.05,
            ..ReactionDiffusionConfig::default()
        }),
        sam: Some(SamConfig {
            secretion: TypeValues::from_pairs([("dark", 0.5), ("light", 0.0)]),
            decay: 0.01,
        }),
        haptotaxis: TypeValues::from_pairs([("dark", 10.0), ("light", 0.0)]),
        growth: Some(GrowthConfig {
            doubling_mcs: TypeValues::from_pairs([("dark", 0.0), ("light", 3.0)]),
            target_density: None,
            division,
        }),
        type_transitions: vec![tissue_sim_core::TransitionConfig {
            from: "light".into(),
            to: "dark".into(),
            when: vec![tissue_sim_core::ConditionConfig {
                field: "activator".into(),
                above: Some(1.04),
                below: None,
            }],
        }],
        ..MorphogenesisConfig::default()
    });
    c
}

#[test]
fn a_3d_limb_runs_with_every_part_and_keeps_its_invariants() {
    for division in [
        Division::BreadthFirst,
        Division::LongAxis,
        Division::RandomPlane,
    ] {
        let mut sim = Simulation::new(limb_3d(3, division)).unwrap();
        sim.verify_invariants().unwrap();
        assert_eq!(sim.field_names(), ["activator", "inhibitor", "sam"]);
        let before = sim.cells().cell_count();
        for _ in 0..20 {
            sim.run(1);
            sim.verify_invariants().unwrap();
        }
        let m = sim.morphogenesis().unwrap();
        assert!(m.divisions > 0, "{division:?}: no division");
        assert!(sim.cells().cell_count() > before);
        assert!(
            m.domain_length > 10.0,
            "{division:?}: the trigger never fired"
        );
        assert_eq!((m.domain_length - 10.0) % 3.0, 0.0, "grows in steps of 3");
        let activator = sim.field("activator").unwrap();
        assert_eq!(activator.len(), 20 * 20 * 36);
        assert!(activator.iter().all(|x| x.is_finite()));
        // No cell beyond the domain.
        let lattice = sim.lattice();
        for (s, id) in lattice.sites().iter().enumerate() {
            if !id.is_medium() {
                assert!((lattice.coords3(s).2 as f64) < m.domain_length);
            }
        }
    }
}

#[test]
fn three_d_morphogenesis_is_deterministic() {
    let run = || {
        let mut sim = Simulation::new(limb_3d(9, Division::RandomPlane)).unwrap();
        sim.run(6);
        (sim.state_hash(), sim.morphogenesis().unwrap())
    };
    assert_eq!(run(), run());
}

#[test]
fn plane_division_cuts_along_the_long_axis_in_2d() {
    // One elongated cell (8 × 32 = 256 sites) whose type's target area is 100, so it
    // divides at the first step. λ = 0 and T = 0: only its corners round off (a few
    // sites), and the cut is across its long axis.
    let mut c = SimulationConfig::default();
    (c.width, c.height) = (40, 60);
    c.boundary_condition = BoundaryCondition::NonPeriodic.into();
    c.temperature = 0.0;
    c.lambda_area = 0.0;
    c.target_cell_areas = tissue_sim_core::TypeMap::from_pairs([("light", 100)]);
    let init = &mut c.initialization;
    init.cell_count = 1;
    init.dark_fraction = 0.0;
    init.equilibration_mcs = 0;
    init.size_jitter = 0.0;
    init.region = Some(Region {
        x: 16,
        y: 14,
        width: 8,
        height: 32,
        ..Default::default()
    });
    c.morphogenesis = Some(MorphogenesisConfig {
        growth: Some(GrowthConfig {
            doubling_mcs: TypeValues::from_pairs([("dark", 0.0), ("light", 1.0)]),
            target_density: None,
            division: Division::LongAxis,
        }),
        ..MorphogenesisConfig::default()
    });
    let mut sim = Simulation::new(c).unwrap();
    assert_eq!(sim.cells().area(tissue_sim_core::CellId::new(1)), 256);
    sim.run(1);
    assert!(sim.morphogenesis().unwrap().divisions >= 1);
    // The two halves lie above and below y = 30.
    let lattice = sim.lattice();
    let mut rows = [[u32::MAX, 0u32]; 3];
    for (s, id) in lattice.sites().iter().enumerate() {
        let k = id.index();
        if (1..=2).contains(&k) {
            let y = lattice.coords(s).1;
            rows[k][0] = rows[k][0].min(y);
            rows[k][1] = rows[k][1].max(y);
        }
    }
    let (a, b) = (rows[1], rows[2]);
    assert!(
        a[1] < b[0] || b[1] < a[0],
        "halves overlap in y: {a:?} {b:?}"
    );
}

#[test]
fn three_d_only_options_are_validated() {
    // Front/back exist only in 3D.
    let mut c = SimulationConfig::default();
    c.morphogenesis = Some(MorphogenesisConfig {
        proximal_side: Side::Back,
        ..MorphogenesisConfig::default()
    });
    assert!(c.validate().unwrap_err().to_string().contains("3D"));
    let mut c = SimulationConfig::default();
    c.initialization.typing = tissue_sim_core::CellTyping::ByPosition;
    c.initialization.light_side = Side::Front;
    assert!(c.validate().is_err());
    // The stability limit of the explicit scheme is 1/6 in 3D and 1/4 in 2D.
    let mut c = limb_3d(1, Division::BreadthFirst);
    let rd = c
        .morphogenesis
        .as_mut()
        .unwrap()
        .reaction_diffusion
        .as_mut()
        .unwrap();
    rd.dx = 1.0;
    rd.dt = 0.2 / 7.1; // dt·max(D)/dx² = 0.2
    let err = c.validate().unwrap_err().to_string();
    assert!(err.contains("1/6"), "{err}");
    // A trigger needs a sensible window.
    let mut c = limb_3d(1, Division::BreadthFirst);
    let domain = c.morphogenesis.as_mut().unwrap().domain.as_mut().unwrap();
    domain.density_trigger.as_mut().unwrap().window = 0;
    assert!(c.validate().is_err());
}

#[test]
fn volume_names_are_accepted() {
    let yaml = "version: 1\nname: cube\nsimulation:\n  width: 24\n  height: 24\n  depth: 24\n  \
                lambda_volume: 3.0\n  target_cell_volume: 64\n  initialization:\n    cell_count: 8\n";
    let p = Project::from_yaml(yaml).unwrap();
    assert_eq!(p.simulation.lambda_area, 3.0);
    assert_eq!(p.simulation.target_cell_area, 64);
    // Written back under the canonical names.
    assert!(p.to_yaml().contains("lambda_area: 3.0"));
    assert!(CellType::new(1).index() == 1);
}
