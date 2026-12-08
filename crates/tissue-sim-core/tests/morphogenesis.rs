//! The morphogenesis extension (CompuCell, Izaguirre et al. 2004): fields, haptotaxis,
//! growth and division, differentiation and the growing domain, and the guarantee that
//! projects without it are untouched.

#![allow(clippy::field_reassign_with_default)]

mod common;

use common::small_config;
use tissue_sim_core::{
    ActiveZone, CellType, DifferentiationConfig, DomainConfig, GrowthConfig, MorphogenesisConfig,
    Project, ReactionDiffusionConfig, Region, SamConfig, Side, Simulation, SimulationConfig,
    TypeValues,
};

/// A small limb-like configuration: a band of light cells at the bottom of a
/// non-periodic 40 × 60 lattice, with every sub-model switched on.
fn limb_config(seed: u64) -> SimulationConfig {
    let mut c = SimulationConfig::default();
    (c.width, c.height, c.seed) = (40, 60, seed);
    c.boundary_condition = tissue_sim_core::BoundaryCondition::NonPeriodic.into();
    c.temperature = 7.0;
    c.lambda_area = 3.0;
    c.target_cell_area = 16;
    c.adhesion_matrix =
        tissue_sim_core::AdhesionMatrix::new([[0.0, 0.2, 0.2], [0.2, 0.5, 7.0], [0.2, 7.0, 7.0]]);
    c.attempts_per_site_per_mcs = 4;
    let init = &mut c.initialization;
    init.cell_count = 30;
    init.dark_fraction = 0.0;
    init.equilibration_mcs = 2;
    init.equilibration_cell_type = "light".into();
    init.region = Some(Region {
        x: 0,
        y: 46,
        width: 40,
        height: 14,
        ..Default::default()
    });
    c.morphogenesis = Some(MorphogenesisConfig {
        proximal_side: Side::Bottom,
        domain: Some(DomainConfig {
            initial_length: 20,
            growth_per_mcs: 2.0,
            start_mcs: 1,
            density_trigger: None,
        }),
        reaction_diffusion: Some(ReactionDiffusionConfig {
            grid_scale: 2,
            dx: 0.05,
            dt: 5e-5,
            steps_per_mcs: 20,
            gamma: vec![(0, 80.0), (30, 800.0)],
            initial_noise: 0.05,
            active_zone: Some(ActiveZone {
                length: 8,
                apical_length: 2,
            }),
            ..ReactionDiffusionConfig::default()
        }),
        sam: Some(SamConfig {
            secretion: TypeValues::from_pairs([("dark", 0.5), ("light", 0.0)]),
            decay: 0.01,
        }),
        haptotaxis: TypeValues::from_pairs([("dark", 25.0), ("light", 0.0)]),
        growth: Some(GrowthConfig {
            doubling_mcs: TypeValues::from_pairs([("dark", 0.0), ("light", 4.0)]),
            target_density: Some(0.7),
            ..Default::default()
        }),
        differentiation: Some(DifferentiationConfig {
            from: "light".into(),
            to: "dark".into(),
            threshold: 1.04,
        }),
        ..MorphogenesisConfig::default()
    });
    c
}

#[test]
fn plain_projects_do_not_mention_the_extension() {
    let yaml = Project::from_yaml("version: 1\nname: plain\n")
        .unwrap()
        .to_yaml();
    for key in ["morphogenesis", "region"] {
        assert!(!yaml.contains(key), "{key} written although unset:\n{yaml}");
    }
    let sim = Simulation::new(small_config(1, 36, 48, 2)).unwrap();
    assert!(sim.morphogenesis().is_none());
    assert!(sim.field_names().is_empty());
    assert_eq!(sim.energy().haptotaxis, 0.0);
}

#[test]
fn an_empty_morphogenesis_block_reproduces_the_plain_trajectory() {
    let plain = small_config(5, 36, 48, 3);
    let mut empty = plain.clone();
    empty.morphogenesis = Some(MorphogenesisConfig::default());
    let (mut a, mut b) = (
        Simulation::new(plain).unwrap(),
        Simulation::new(empty).unwrap(),
    );
    a.run(4);
    b.run(4);
    assert_eq!(a.lattice(), b.lattice());
    assert_eq!(a.accepted(), b.accepted());
    assert_eq!(a.measurements(), b.measurements());
}

#[test]
fn a_region_is_tiled_with_the_requested_cells() {
    let mut c = limb_config(1);
    c.initialization.equilibration_mcs = 0;
    c.initialization.size_jitter = 0.0;
    let sim = Simulation::new(c).unwrap();
    assert_eq!(sim.cells().cell_count(), 30);
    let lattice = sim.lattice();
    for (i, id) in lattice.sites().iter().enumerate() {
        let (_, y) = lattice.coords(i);
        assert_eq!(!id.is_medium(), y >= 46, "site {i}");
    }
    assert!(sim.cells().ids().all(|id| sim.cells().area(id) > 0));
}

#[test]
fn dynamics_keep_every_invariant_and_use_every_sub_model() {
    let mut sim = Simulation::new(limb_config(2)).unwrap();
    sim.verify_invariants().unwrap();
    let start_cells = sim.cells().cell_count();
    for _ in 0..15 {
        sim.run(1);
        sim.verify_invariants().unwrap();
    }
    let m = sim.morphogenesis().unwrap();
    assert_eq!(m.mcs, 15.0);
    // initial 20 + 2 per MCS from t = 1 on, capped at the lattice height.
    assert_eq!(m.domain_length, (20.0 + 2.0 * 14.0f64).min(60.0));
    assert!(m.divisions > 0, "{m:?}");
    assert_eq!(sim.cells().cell_count(), start_cells + m.divisions as usize);
    assert!(m.differentiations > 0, "{m:?}");
    assert!(m.sam_total > 0.0 && m.energy_haptotaxis < 0.0);
    assert_eq!(sim.energy().haptotaxis, m.energy_haptotaxis);
    assert!(m.tissue_length <= m.domain_length);
    for name in ["activator", "inhibitor", "sam"] {
        let field = sim.field(name).unwrap();
        assert_eq!(field.len(), sim.lattice().len());
        assert!(field.iter().all(|v| v.is_finite()));
    }
    assert!(sim.field("nope").is_none());
}

#[test]
fn trajectory_is_independent_of_how_the_run_is_split() {
    let mut a = Simulation::new(limb_config(3)).unwrap();
    let mut b = Simulation::new(limb_config(3)).unwrap();
    a.run(6);
    let per_mcs = b.attempts_per_mcs();
    let mut left = 6 * per_mcs;
    for chunk in [1, 7, per_mcs - 3, 2 * per_mcs + 11, 999].iter().cycle() {
        let n = (*chunk).min(left);
        b.run_attempts(n);
        left -= n;
        if left == 0 {
            break;
        }
    }
    assert_eq!(a.state_hash(), b.state_hash());
    assert_eq!(a.morphogenesis(), b.morphogenesis());
    // Same seed, same trajectory; another seed differs.
    let mut c = Simulation::new(limb_config(3)).unwrap();
    c.run(6);
    assert_eq!(a.state_hash(), c.state_hash());
    let mut d = Simulation::new(limb_config(4)).unwrap();
    d.run(6);
    assert_ne!(a.state_hash(), d.state_hash());
}

#[test]
fn annealing_runs_no_biology_and_leaves_the_primary_alone() {
    let mut sim = Simulation::new(limb_config(6)).unwrap();
    sim.run(5);
    let hash = sim.state_hash();
    let annealed = sim.annealed(2);
    assert_eq!(sim.state_hash(), hash);
    let (p, q) = (
        sim.morphogenesis().unwrap(),
        annealed.morphogenesis().unwrap(),
    );
    assert_eq!(
        (p.mcs, p.divisions, p.domain_length),
        (q.mcs, q.divisions, q.domain_length)
    );
    assert_eq!(sim.field("activator"), annealed.field("activator"));
    annealed.verify_invariants().unwrap();
}

#[test]
fn differentiation_threshold_selects_cells() {
    for (threshold, expect_all) in [(0.0, true), (100.0, false)] {
        let mut c = limb_config(7);
        let m = c.morphogenesis.as_mut().unwrap();
        m.growth = None;
        m.differentiation.as_mut().unwrap().threshold = threshold;
        let mut sim = Simulation::new(c).unwrap();
        sim.run(1);
        let dark = sim
            .cells()
            .ids()
            .filter(|&id| sim.cells().cell_type(id) == CellType::Dark)
            .count();
        let expected = if expect_all {
            sim.cells().cell_count()
        } else {
            0
        };
        assert_eq!(dark, expected, "threshold {threshold}");
        if expect_all {
            assert!(
                sim.cells()
                    .ids()
                    .all(|id| sim.cells().target_area(id) == 16)
            );
        }
    }
}

#[test]
fn projects_with_the_extension_round_trip_and_are_validated() {
    let mut project = Project::default();
    project.name = "limb".into();
    project.simulation = limb_config(1);
    project.validate().unwrap();
    let yaml = project.to_yaml();
    assert!(
        yaml.contains("      gamma:\n        - [0, 80.0]\n"),
        "{yaml}"
    );
    assert_eq!(Project::from_yaml(&yaml).unwrap(), project, "{yaml}");
    assert_eq!(Project::from_json(&project.to_json()).unwrap(), project);

    type Mutation = Box<dyn Fn(&mut MorphogenesisConfig)>;
    let bad: Vec<(&str, Mutation)> = vec![
        (
            "unstable dt",
            Box::new(|m| m.reaction_diffusion.as_mut().unwrap().dt = 1.0),
        ),
        (
            "gamma not from 0",
            Box::new(|m| m.reaction_diffusion.as_mut().unwrap().gamma = vec![(5, 1.0)]),
        ),
        ("haptotaxis without SAM", Box::new(|m| m.sam = None)),
        (
            "differentiation without RD",
            Box::new(|m| m.reaction_diffusion = None),
        ),
        (
            "aggregate outside the domain",
            Box::new(|m| m.domain.as_mut().unwrap().initial_length = 10),
        ),
        (
            "medium differentiation",
            Box::new(|m| m.differentiation.as_mut().unwrap().to = "medium".into()),
        ),
        (
            "density above one",
            Box::new(|m| m.growth.as_mut().unwrap().target_density = Some(1.5)),
        ),
    ];
    for (what, mutate) in bad {
        let mut c = limb_config(1);
        mutate(c.morphogenesis.as_mut().unwrap());
        assert!(c.validate().is_err(), "{what} should be rejected");
    }
    let mut c = limb_config(1);
    c.initialization.region = Some(Region {
        x: 30,
        y: 50,
        width: 20,
        height: 5,
        ..Default::default()
    });
    assert!(c.validate().is_err(), "region outside the lattice");
    assert!(
        Project::from_yaml("name: x\nsimulation:\n  morphogenesis:\n    sam:\n      secrete: 1\n")
            .is_err()
    );
}
