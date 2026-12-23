//! The blocks the vascular plexus model of Kleinstreuer et al. (2013) needs: field
//! coupling, secretion on contact, types the field does not diffuse to, contact- and
//! field-conditioned behaviour, boundary secretion, the steppable interval, target
//! surfaces from target volumes, and the uniform box initializer.

#![allow(clippy::field_reassign_with_default)]

mod common;

use common::small_config;
use tissue_sim_core::{
    BoundarySecretion, CellBehaviourConfig, CellId, ContactCondition, ContactSecretion,
    CouplingTerm, DivisionRule, FieldConfig, FieldLevel, FieldSolverConfig, GrowthRule, Project,
    RandomChange, Region, Simulation, SimulationConfig, SurfaceConstraintConfig, TypeMap,
    TypeValues, UniformInitializerConfig, VolumeConstraintConfig,
};

/// Two cell types, a volume constraint and no area term.
fn base(seed: u64) -> SimulationConfig {
    let mut c = small_config(seed, 16, 40, 20);
    c.lambda_area = 0.0;
    c.volume_constraint = Some(VolumeConstraintConfig {
        lambda: TypeValues::from_pairs([("dark", 2.0), ("light", 2.0)]),
    });
    c
}

fn field(name: &str) -> FieldConfig {
    FieldConfig {
        name: name.into(),
        solver: FieldSolverConfig::Explicit { steps_per_mcs: 1 },
        ..Default::default()
    }
}

/// Mean of a field over the whole lattice.
fn mean(sim: &Simulation, name: &str) -> f64 {
    let v = sim.field(name).expect("field");
    v.iter().sum::<f64>() / v.len() as f64
}

#[test]
fn secretion_on_contact_adds_only_where_the_types_touch() {
    // One field secreted by dark cells only where they touch a light cell.
    let mut config = base(11);
    let mut f = field("signal");
    f.secretion_on_contact = vec![ContactSecretion {
        cell_type: "dark".into(),
        with: vec!["light".into()],
        rate: 1.0,
    }];
    config.fields = vec![f];
    config.temperature = 0.0;
    let mut touching = Simulation::new(config.clone()).unwrap();
    touching.run(1);
    let with_contact = mean(&touching, "signal");
    assert!(with_contact > 0.0, "contact secretion fires");

    // The same lattice with every cell dark: no contact, no secretion.
    let mut alone = config.clone();
    alone.initialization.dark_fraction = 1.0;
    let mut alone = Simulation::new(alone).unwrap();
    alone.run(1);
    assert_eq!(mean(&alone, "signal"), 0.0, "no light cell, no secretion");
}

#[test]
fn a_field_does_not_diffuse_to_the_listed_types_but_still_decays_there() {
    let mut config = base(12);
    let mut f = field("signal");
    f.diffusion = 0.2;
    f.decay = 0.1;
    f.initial = 1.0;
    f.no_diffuse_to = vec!["dark".into()];
    config.fields = vec![f];
    config.temperature = 0.0;
    let mut sim = Simulation::new(config).unwrap();
    // One MCS: a site of a dark cell only decays; the value is the same everywhere at
    // t = 0, so diffusion moves nothing and every site decays by the same factor.
    sim.run(1);
    let values = sim.field("signal").unwrap().to_vec();
    assert!(
        values.iter().all(|v| (v - 0.9).abs() < 1e-12),
        "every site decays once, blocked or not"
    );
}

#[test]
fn coupling_is_bilinear_in_the_two_fields() {
    // Without diffusion or decay, one MCS of `a` adds coefficient·a·b to every site.
    let mut config = base(13);
    let mut a = field("a");
    a.initial = 2.0;
    a.coupling = vec![CouplingTerm {
        field: "b".into(),
        coefficient: 0.25,
    }];
    let mut b = field("b");
    b.initial = 3.0;
    config.fields = vec![a, b];
    config.temperature = 0.0;
    let mut sim = Simulation::new(config).unwrap();
    sim.run(1);
    let expected = 2.0 + 0.25 * 2.0 * 3.0;
    assert!((mean(&sim, "a") - expected).abs() < 1e-12, "{expected}");
    assert!((mean(&sim, "b") - 3.0).abs() < 1e-12, "b is unchanged");
}

/// A behaviour on a uniform field, with the growth rule under test.
fn behaving(seed: u64, behaviour: CellBehaviourConfig, c: f64) -> SimulationConfig {
    let mut config = base(seed);
    let mut f = field("signal");
    f.fixed = TypeValues::from_pairs([("medium", c), ("dark", c), ("light", c)]);
    config.fields = vec![f];
    config.cell_behaviour = Some(behaviour);
    config
}

/// Mean target volume of the cells of one type after `mcs`.
fn mean_target(sim: &Simulation) -> f64 {
    let n = sim.cells().len();
    let targets: Vec<f64> = (1..n as u32)
        .map(CellId::new)
        .filter(|&id| sim.cells().area(id) > 0)
        .map(|id| sim.target_volume(id).unwrap_or(0.0))
        .collect();
    targets.iter().sum::<f64>() / targets.len() as f64
}

#[test]
fn a_field_condition_gates_growth() {
    let rule = |above: f64| CellBehaviourConfig {
        growth: vec![GrowthRule {
            types: vec!["dark".into(), "light".into()],
            volume_rate: 1.0,
            conditions: vec![FieldLevel {
                field: "signal".into(),
                above: Some(above),
                ..Default::default()
            }],
            ..Default::default()
        }],
        ..Default::default()
    };
    let grown = |above: f64| {
        let mut sim = Simulation::new(behaving(14, rule(above), 1.0)).unwrap();
        let before = mean_target(&sim);
        sim.run(5);
        mean_target(&sim) - before
    };
    assert!((grown(0.5) - 5.0).abs() < 1e-9, "the condition holds");
    assert_eq!(grown(2.0), 0.0, "the condition fails");
}

#[test]
fn a_summed_field_condition_adds_the_fields() {
    let behaviour = CellBehaviourConfig {
        growth: vec![GrowthRule {
            types: vec!["dark".into(), "light".into()],
            volume_rate: 1.0,
            conditions: vec![FieldLevel {
                field: "signal".into(),
                plus: vec!["other".into()],
                above: Some(0.9),
                ..Default::default()
            }],
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut config = behaving(15, behaviour, 0.5);
    let mut other = field("other");
    other.fixed = TypeValues::from_pairs([("medium", 0.5), ("dark", 0.5), ("light", 0.5)]);
    config.fields.push(other);
    let mut sim = Simulation::new(config).unwrap();
    let before = mean_target(&sim);
    sim.run(3);
    assert!(
        (mean_target(&sim) - before - 3.0).abs() < 1e-9,
        "0.5 + 0.5 > 0.9"
    );
}

#[test]
fn the_steppable_interval_spaces_the_behaviour_out() {
    let rule = |interval: u64| CellBehaviourConfig {
        interval_mcs: interval,
        growth: vec![GrowthRule {
            types: vec!["dark".into(), "light".into()],
            volume_rate: 1.0,
            conditions: vec![FieldLevel {
                field: "signal".into(),
                above: Some(0.5),
                ..Default::default()
            }],
            ..Default::default()
        }],
        ..Default::default()
    };
    for (interval, expected) in [(1_u64, 10.0), (5, 2.0)] {
        let mut sim = Simulation::new(behaving(16, rule(interval), 1.0)).unwrap();
        let before = mean_target(&sim);
        sim.run(10);
        assert!(
            (mean_target(&sim) - before - expected).abs() < 1e-9,
            "interval {interval}"
        );
    }
}

#[test]
fn the_target_surface_follows_the_target_volume() {
    let behaviour = CellBehaviourConfig {
        growth: vec![GrowthRule {
            types: vec!["dark".into(), "light".into()],
            volume_rate: 1.0,
            conditions: vec![FieldLevel {
                field: "signal".into(),
                above: Some(0.5),
                ..Default::default()
            }],
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut config = behaving(17, behaviour, 1.0);
    config.surface_constraint = Some(SurfaceConstraintConfig {
        lambda: 1.0,
        target: TypeValues::from_pairs([("dark", 20.0), ("light", 20.0)]),
        lambda_by_type: TypeValues::from_pairs([("dark", 1.0), ("light", 1.0)]),
        from_volume: TypeValues::from_pairs([("dark", 4.0), ("light", 4.0)]),
        neighbor_order: Some(1),
    });
    let mut sim = Simulation::new(config).unwrap();
    sim.run(4);
    let id = CellId::new(1);
    let volume = sim.target_volume(id).unwrap();
    let surface = sim.target_surface(id).unwrap();
    assert!(
        (surface - 4.0 * volume.sqrt()).abs() < 1e-9,
        "{surface} vs 4√{volume}"
    );
}

#[test]
fn a_random_change_fires_only_under_its_conditions() {
    let change = |above: f64| CellBehaviourConfig {
        random_changes: vec![RandomChange {
            from: vec!["dark".into()],
            to: "light".into(),
            probability: 1.0,
            conditions: vec![FieldLevel {
                field: "signal".into(),
                above: Some(above),
                ..Default::default()
            }],
            ..Default::default()
        }],
        ..Default::default()
    };
    let darks = |above: f64| {
        let mut sim = Simulation::new(behaving(18, change(above), 1.0)).unwrap();
        sim.run(1);
        sim.cells()
            .ids()
            .filter(|&id| sim.cells().area(id) > 0 && sim.cells().cell_type(id).index() == 1)
            .count()
    };
    assert_eq!(darks(0.5), 0, "every dark cell changes");
    assert!(darks(2.0) > 0, "the condition fails, nothing changes");
}

#[test]
fn boundary_secretion_reaches_only_the_sites_around_the_cells() {
    let behaviour = CellBehaviourConfig {
        secretion: vec![BoundarySecretion {
            types: vec!["dark".into()],
            field: "signal".into(),
            rate: 1.0,
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut config = base(19);
    config.fields = vec![field("signal")];
    config.cell_behaviour = Some(behaviour);
    config.temperature = 0.0;
    let mut sim = Simulation::new(config).unwrap();
    sim.run(1);
    let values = sim.field("signal").unwrap();
    let hit = values.iter().filter(|&&v| v > 0.0).count();
    assert!(hit > 0, "some sites are reached");
    assert!(hit < values.len(), "not every site is reached");
}

#[test]
fn a_contact_condition_can_read_the_free_surface() {
    // Cells with free surface (any bond to another type or the medium) grow.
    let behaviour = CellBehaviourConfig {
        growth: vec![GrowthRule {
            types: vec!["dark".into()],
            volume_rate: 1.0,
            contacts: vec![ContactCondition {
                with: vec!["dark".into()],
                free: true,
                above: Some(0.0),
                ..Default::default()
            }],
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut config = base(20);
    config.cell_behaviour = Some(behaviour);
    config.temperature = 0.0;
    let mut sim = Simulation::new(config).unwrap();
    sim.run(2);
    // Every cell in the tiled aggregate touches the medium or a light cell, so all grow.
    let grown = (1..sim.cells().len() as u32)
        .map(CellId::new)
        .filter(|&id| {
            sim.cells().area(id) > 0
                && sim.cells().cell_type(id).index() == 1
                && sim.target_volume(id).unwrap_or(0.0) > sim.cells().target_area(id) as f64
        })
        .count();
    assert!(grown > 0, "cells with free surface grow");
}

#[test]
fn the_uniform_initializer_tiles_the_region_and_cycles_the_types() {
    let mut config = SimulationConfig::default();
    config.width = 40;
    config.height = 40;
    config.initialization.uniform = Some(UniformInitializerConfig {
        region: Some(Region {
            x: 4,
            y: 4,
            width: 32,
            height: 32,
            z: 0,
            depth: 0,
        }),
        width: 6,
        gap: 2,
        types: vec!["dark".into(), "light".into(), "light".into()],
        ..Default::default()
    });
    let sim = Simulation::new(config).unwrap();
    // 32 sites hold ⌊(32 − 6)/8⌋ + 1 = 4 cells per axis.
    assert_eq!(sim.cells().cell_count(), 16);
    for id in sim.cells().ids() {
        assert_eq!(sim.cells().area(id), 36, "6 × 6 cells");
    }
    let dark = sim
        .cells()
        .ids()
        .filter(|&id| sim.cells().cell_type(id).index() == 1)
        .count();
    assert_eq!(dark, 6, "every third cell is dark");
}

#[test]
fn a_daughter_can_take_another_type_under_its_conditions() {
    let behaviour = |probability: f64| CellBehaviourConfig {
        growth: vec![GrowthRule {
            types: vec!["dark".into()],
            volume_rate: 4.0,
            conditions: vec![FieldLevel {
                field: "signal".into(),
                above: Some(0.5),
                ..Default::default()
            }],
            ..Default::default()
        }],
        division: vec![DivisionRule {
            types: vec!["dark".into()],
            above_volume: 30,
            daughter: "dark".into(),
            halve_targets: true,
            daughter_instead: Some(tissue_sim_core::AlternativeDaughter {
                to: "light".into(),
                probability,
                conditions: vec![FieldLevel {
                    field: "signal".into(),
                    above: Some(0.5),
                    ..Default::default()
                }],
            }),
        }],
        ..Default::default()
    };
    let lights = |probability: f64| {
        let mut config = behaving(21, behaviour(probability), 1.0);
        config.initialization.dark_fraction = 1.0;
        let mut sim = Simulation::new(config).unwrap();
        sim.run(40);
        sim.cells()
            .ids()
            .filter(|&id| sim.cells().area(id) > 0 && sim.cells().cell_type(id).index() == 2)
            .count()
    };
    assert_eq!(lights(0.0), 0, "never the alternative");
    assert!(lights(1.0) > 0, "always the alternative");
}

#[test]
fn the_new_blocks_round_trip_through_yaml_and_bad_values_are_rejected() {
    let yaml = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../projects/kleinstreuer-2013/kleinstreuer-2013-control.yaml"
    ))
    .unwrap();
    let project = Project::from_yaml(&yaml).unwrap();
    project.simulation.validate().unwrap();
    let back = Project::from_yaml(&project.to_yaml()).unwrap();
    assert_eq!(back.simulation, project.simulation);

    let bad = |edit: &dyn Fn(&mut SimulationConfig)| {
        let mut config = project.simulation.clone();
        edit(&mut config);
        assert!(config.validate().is_err());
    };
    bad(&|c| {
        c.fields[0].coupling = vec![CouplingTerm {
            field: "nope".into(),
            coefficient: 0.1,
        }];
    });
    bad(&|c| {
        // A field cannot couple to itself.
        c.fields[0].coupling = vec![CouplingTerm {
            field: c.fields[0].name.clone(),
            coefficient: 0.1,
        }];
    });
    bad(&|c| c.fields[0].secretion_on_contact = vec![ContactSecretion::default()]);
    bad(&|c| c.fields[0].no_diffuse_to = vec!["nope".into()]);
    bad(&|c| {
        c.cell_behaviour.as_mut().unwrap().interval_mcs = 0;
    });
    bad(&|c| {
        c.cell_behaviour.as_mut().unwrap().random_changes[0].probability = 2.0;
    });
    bad(&|c| {
        c.cell_behaviour.as_mut().unwrap().growth[0].jitter = Some([1.5, 0.5]);
    });
    bad(&|c| {
        c.initialization.uniform.as_mut().unwrap().types = vec!["nope".into()];
    });
    bad(&|c| {
        c.initialization.uniform.as_mut().unwrap().width = 0;
    });
    let _ = TypeMap::<f64>::new();
}

/// Bonds between `cell` and other cells of the same type, counted from the lattice with
/// the six nearest neighbours of a hexagonal lattice.
fn shared_with_own_type(sim: &Simulation, cell: CellId) -> u32 {
    let lattice = sim.lattice();
    let (w, h) = (lattice.width() as i64, lattice.height() as i64);
    let kind = sim.cells().cell_type(cell);
    let mut shared = 0;
    for y in 0..h {
        let (dl, dr) = if y % 2 == 0 { (0, 1) } else { (-1, 0) };
        let faces = [(-1, 0), (1, 0), (dl, -1), (dr, -1), (dl, 1), (dr, 1)];
        for x in 0..w {
            if lattice.get((y * w + x) as usize) != cell {
                continue;
            }
            for (dx, dy) in faces {
                let (nx, ny) = ((x + dx).rem_euclid(w), (y + dy).rem_euclid(h));
                let other = lattice.get((ny * w + nx) as usize);
                if other != cell && other.index() > 0 && sim.cells().cell_type(other) == kind {
                    shared += 1;
                }
            }
        }
    }
    shared
}

#[test]
fn a_shared_surface_threshold_counts_bonds_not_surface_units() {
    // CompuCell3D's `NeighborTracker` keeps `commonSurfaceArea` as a plain count of
    // bonds, where its `SurfaceTracker` scales a cell's own surface by `surfaceMF`
    // (0.620 on a hexagonal lattice). A threshold on the shared surface is therefore in
    // bonds, and the two readings of the same number differ by a factor of 1.61 — which
    // decides, in the plexus model, whether a cell goes quiescent at about 62 % of its
    // border enclosed or only when it is enclosed altogether.
    let hex = |behaviour: Option<CellBehaviourConfig>| {
        let mut config = base(21);
        config.lattice = tissue_sim_core::LatticeKind::Hexagonal;
        config.temperature = 0.0;
        config.cell_behaviour = behaviour;
        Simulation::new(config).unwrap()
    };
    let plain = hex(None);
    let dark: Vec<CellId> = (1..plain.cells().len() as u32)
        .map(CellId::new)
        .filter(|&id| plain.cells().area(id) > 0 && plain.cells().cell_type(id).index() == 1)
        .collect();
    let most = dark
        .iter()
        .map(|&id| shared_with_own_type(&plain, id))
        .max()
        .expect("dark cells");
    assert!(most > 0, "the aggregate has dark cells side by side");

    let grows = |above: f64| {
        let behaviour = CellBehaviourConfig {
            growth: vec![GrowthRule {
                types: vec!["dark".into()],
                volume_rate: 1.0,
                contacts: vec![ContactCondition {
                    with: vec!["dark".into()],
                    above: Some(above),
                    ..Default::default()
                }],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mut sim = hex(Some(behaviour));
        sim.run(1);
        (1..sim.cells().len() as u32).map(CellId::new).any(|id| {
            sim.cells().area(id) > 0
                && sim.cells().cell_type(id).index() == 1
                && sim.target_volume(id).unwrap_or(0.0) > sim.cells().target_area(id) as f64
        })
    };
    // Read as bonds, the most enclosed cell is past 0.8 × its own bond count; read as
    // surface units it would be short of it, because the threshold would first be
    // divided by 0.620.
    assert!(
        grows(0.8 * most as f64),
        "a threshold below the bond count fires"
    );
    assert!(!grows(1.3 * most as f64), "a threshold above it does not");
}

#[test]
fn shuffling_the_seeding_keeps_the_types_and_scatters_them() {
    // A cycle of three types over four cells a row lays them in diagonal stripes, which
    // the paper's own seeding does not have; `shuffle` permutes the same cycle.
    let seeded = |shuffle: bool, seed: u64| {
        let mut config = SimulationConfig::default();
        config.width = 40;
        config.height = 40;
        config.seed = seed;
        config.initialization.uniform = Some(UniformInitializerConfig {
            region: Some(Region {
                x: 4,
                y: 4,
                width: 32,
                height: 32,
                z: 0,
                depth: 0,
            }),
            width: 6,
            gap: 2,
            types: vec!["dark".into(), "light".into(), "light".into()],
            shuffle,
        });
        let sim = Simulation::new(config).unwrap();
        sim.cells()
            .ids()
            .map(|id| sim.cells().cell_type(id).index())
            .collect::<Vec<_>>()
    };
    let cycled = seeded(false, 1);
    let shuffled = seeded(true, 1);
    let count = |v: &[usize]| v.iter().filter(|&&t| t == 1).count();
    assert_eq!(
        count(&cycled),
        count(&shuffled),
        "the same types, in another order"
    );
    assert_ne!(cycled, shuffled, "the order changes");
    assert_eq!(
        shuffled,
        seeded(true, 1),
        "the same seed gives the same seeding"
    );
    assert_ne!(
        shuffled,
        seeded(true, 2),
        "another seed gives another seeding"
    );
}
