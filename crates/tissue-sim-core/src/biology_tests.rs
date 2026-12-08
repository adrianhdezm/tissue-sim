//! Tests of the biology blocks: per-type physics, death, fields, behaviour, links and
//! chemotaxis.

use rand_chacha::rand_core::SeedableRng;

use super::Simulation;
use super::tests::{assert_local_matches_global, small_config, small_config_3d};
use crate::biology::{ApoptosisRule, DeathRule, VolumeConstraintConfig};
use crate::cell::CellId;
use crate::config::{SimulationConfig, SurfaceConstraintConfig};
use crate::monte_carlo::{AttemptOutcome, SimRng, uniform_below, uniform_unit};
use crate::type_map::{TypeMap, TypeValues};

/// λ per type for the two default types.
fn per_type(dark: f64, light: f64) -> TypeValues {
    TypeValues::from_pairs([("dark", dark), ("light", light)])
}

/// The per-type physics of Code S1 on a small lattice: a volume constraint with λ per
/// type, a face-neighbour surface with λ per type, and a temperature per type.
fn flexible(mut config: SimulationConfig) -> SimulationConfig {
    config.volume_constraint = Some(VolumeConstraintConfig {
        lambda: per_type(1.5, 0.7),
    });
    config.surface_constraint = Some(SurfaceConstraintConfig {
        lambda: 0.2,
        target: per_type(20.0, 26.0),
        lambda_by_type: TypeValues::from_pairs([("light", 0.45)]),
        neighbor_order: Some(1),
    });
    config.temperature_by_type = TypeValues::from_pairs([("dark", 4.0)]);
    config
}

/// Random real targets, so that the local ΔH is tested off the integer grid.
fn scramble_targets(sim: &mut Simulation, rng: &mut SimRng) {
    let world = sim.model.as_mut().unwrap().world_mut();
    for t in world.volume_target.iter_mut().skip(1) {
        *t += 6.0 * uniform_unit(rng) - 3.0;
    }
    for t in world.surface_target.iter_mut().skip(1) {
        *t += 6.0 * uniform_unit(rng) - 3.0;
    }
}

fn check_local_delta(sim: &Simulation, rng: &mut SimRng, rounds: usize) {
    let (n_sites, n_cells) = (sim.lattice().len() as u32, sim.cells().len() as u32);
    for _ in 0..rounds {
        let site = uniform_below(rng, n_sites) as usize;
        let dir = uniform_below(rng, sim.state.neighbors.size() as u32);
        let src = sim.state.neighbors.get(site, dir as usize);
        if src != crate::neighborhood::NO_NEIGHBOR {
            assert_local_matches_global(sim, site, sim.lattice().get(src as usize));
        }
        let new = CellId::new(uniform_below(rng, n_cells));
        assert_local_matches_global(sim, site, new);
    }
}

#[test]
fn flexible_terms_match_full_recomputation() {
    for (k, mut config) in [
        small_config(601),
        small_config_3d(602, 2),
        small_config_3d(603, 5),
    ]
    .into_iter()
    .enumerate()
    {
        config.temperature = 3.0;
        let config = flexible(config);
        config.validate().unwrap();
        let mut sim = Simulation::new(config).unwrap();
        assert_eq!(
            sim.lambda_area(),
            0.0,
            "the volume term replaces the core one"
        );
        let mut rng = SimRng::seed_from_u64(k as u64);
        scramble_targets(&mut sim, &mut rng);
        sim.run(2);
        sim.verify_invariants().unwrap();
        let e = sim.energy();
        assert!(e.area > 0.0 && e.surface > 0.0, "{e:?}");
        check_local_delta(&sim, &mut rng, 200);
        // Accepted local changes add up to the change of the full H.
        let start = sim.energy().total();
        let mut sum = 0.0;
        for _ in 0..2_000 {
            let before = sim.clone();
            if sim.attempt_update() == AttemptOutcome::Accepted {
                let site = (0..sim.lattice().len())
                    .find(|&s| before.lattice().get(s) != sim.lattice().get(s))
                    .unwrap();
                sum += before.delta_energy(site, sim.lattice().get(site));
            }
        }
        let end = sim.energy().total();
        assert!((end - start - sum).abs() < 1e-6 * (1.0 + start.abs()));
        sim.verify_invariants().unwrap();
    }
}

#[test]
fn zero_temperature_by_type_accepts_no_uphill_copy() {
    let uphill = |by_type: TypeValues| {
        let mut config = flexible(small_config(611));
        config.temperature = 50.0;
        config.temperature_by_type = by_type;
        let mut sim = Simulation::new(config).unwrap();
        let mut count = 0;
        for _ in 0..4_000 {
            let before = sim.clone();
            if sim.attempt_update() == AttemptOutcome::Accepted {
                let site = (0..sim.lattice().len())
                    .find(|&s| before.lattice().get(s) != sim.lattice().get(s))
                    .unwrap();
                if before.delta_energy(site, sim.lattice().get(site)) > 1e-9 {
                    count += 1;
                }
            }
        }
        count
    };
    assert_eq!(uphill(per_type(0.0, 0.0)), 0);
    assert!(uphill(TypeMap::new()) > 0);
}

fn dying(mut config: SimulationConfig, rule: DeathRule) -> SimulationConfig {
    config.volume_constraint = Some(VolumeConstraintConfig {
        lambda: per_type(4.0, 4.0),
    });
    config.death = TypeMap::from_pairs([("dark", rule)]);
    config
}

#[test]
fn dying_cells_shrink_and_disappear_for_good() {
    for config in [small_config(621), small_config_3d(622, 2)] {
        let rule = DeathRule {
            shrink_per_mcs: 2.0,
            floor: None,
        };
        let config = dying(config, rule);
        config.validate().unwrap();
        let mut sim = Simulation::new(config).unwrap();
        let dark: Vec<CellId> = sim
            .cells()
            .ids()
            .filter(|&id| sim.cells().cell_type(id).index() == 1)
            .collect();
        assert!(!dark.is_empty());
        let n = sim.cells().len();
        // The target reaches 0 after A/2 MCS; the pressure then removes the cell.
        let a = sim.config().target_cell_area as u64;
        for _ in 0..(a / 2 + 40) {
            sim.run(1);
            sim.verify_invariants().unwrap();
        }
        for &id in &dark {
            assert_eq!(sim.cells().area(id), 0, "{id:?}");
        }
        assert_eq!(sim.cells().len(), n, "no cell is created");
        let m = sim.biology().unwrap();
        assert_eq!(m.get("disappeared"), Some(dark.len() as f64));
        assert_eq!(m.get("cells_dark"), Some(0.0));
        assert!(m.get("cells_light").unwrap() > 0.0);
        // Ids never come back.
        sim.run(5);
        for &id in &dark {
            assert_eq!(sim.cells().area(id), 0);
        }
    }
}

#[test]
fn a_floor_keeps_dying_cells() {
    let rule = DeathRule {
        shrink_per_mcs: 2.0,
        floor: Some(10.0),
    };
    let mut sim = Simulation::new(dying(small_config(631), rule)).unwrap();
    sim.run(60);
    sim.verify_invariants().unwrap();
    for id in sim.cells().ids() {
        assert!(sim.cells().area(id) > 0);
        if sim.cells().cell_type(id).index() == 1 {
            let target = sim.model.as_ref().unwrap().world().volume_target[id.index()];
            assert_eq!(target, 10.0);
            assert!(sim.cells().area(id) < 20);
        }
    }
}

#[test]
fn apoptosis_matches_its_rate_and_counts_deaths() {
    let mut config = dying(
        small_config(641),
        DeathRule {
            shrink_per_mcs: 0.0,
            floor: None,
        },
    );
    config.apoptosis = vec![ApoptosisRule {
        from: "light".into(),
        to: "dark".into(),
        probability: 0.02,
    }];
    let mut sim = Simulation::new(config).unwrap();
    let light = |sim: &Simulation| {
        sim.cells()
            .ids()
            .filter(|&id| sim.cells().cell_type(id).index() == 2)
            .count() as f64
    };
    let n0 = light(&sim);
    let mcs = 30;
    sim.run(mcs);
    let n = light(&sim);
    let expected = n0 * 0.98f64.powi(mcs as i32);
    // Binomial spread of the survivors.
    let p = 0.98f64.powi(mcs as i32);
    let sigma = (n0 * p * (1.0 - p)).sqrt();
    assert!(
        (n - expected).abs() < 4.0 * sigma + 1.0,
        "{n} vs {expected}"
    );
    let m = sim.biology().unwrap();
    assert_eq!(m.get("deaths"), Some(n0 - n));
    assert_eq!(m.get("apoptoses"), Some(n0 - n));
}

#[test]
fn biology_validation() {
    let mut config = small_config(1);
    config.death = TypeMap::from_pairs([(
        "dark",
        DeathRule {
            shrink_per_mcs: 1.0,
            floor: None,
        },
    )]);
    assert!(
        config.validate().is_err(),
        "death needs a volume constraint"
    );
    let mut config = dying(small_config(1), DeathRule::default());
    config.apoptosis = vec![ApoptosisRule {
        from: "dark".into(),
        to: "light".into(),
        probability: 0.1,
    }];
    assert!(config.validate().is_err(), "dying types are terminal");
    config.apoptosis[0].from = "light".into();
    config.apoptosis[0].probability = 1.5;
    assert!(config.validate().is_err());
    let mut config = flexible(small_config(1));
    config.neighbor_order = Some(1);
    config.surface_constraint.as_mut().unwrap().neighbor_order = Some(2);
    assert!(
        config.validate().is_err(),
        "surface order above the bond order"
    );
    let mut config = flexible(small_config(1));
    config.morphogenesis = Some(Default::default());
    assert!(config.validate().is_err());
}

#[test]
fn biology_round_trips_through_yaml() {
    let mut config = dying(
        flexible(small_config(1)),
        DeathRule {
            shrink_per_mcs: 0.5,
            floor: None,
        },
    );
    config.apoptosis = vec![ApoptosisRule {
        from: "light".into(),
        to: "dark".into(),
        probability: 1e-3,
    }];
    let text = serde_yaml_ng::to_string(&config).unwrap();
    let back: SimulationConfig = serde_yaml_ng::from_str(&text).unwrap();
    assert_eq!(back, config);
    // Without the blocks nothing new is written.
    let plain = serde_yaml_ng::to_string(&small_config(1)).unwrap();
    for key in [
        "volume_constraint",
        "death",
        "apoptosis",
        "temperature_by_type",
    ] {
        assert!(!plain.contains(key), "{key}");
    }
}

#[test]
fn the_occupancy_bitmap_changes_no_trajectory() {
    // Large lattices use the bitmap; forcing it on small ones must give the same run.
    for mut config in [
        small_config(651),
        small_config_3d(652, 5),
        flexible(small_config(653)),
    ] {
        config.medium_nucleation_probability = 0.01;
        let mut plain = Simulation::new(config).unwrap();
        let mut fast = plain.clone();
        let bits = crate::monte_carlo::State::occupancy_of(fast.lattice());
        fast.state.occupancy = Some(bits);
        plain.run(5);
        fast.run(5);
        assert_eq!(plain.state_hash(), fast.state_hash());
        assert_eq!(plain.accepted(), fast.accepted());
        fast.verify_invariants().unwrap();
    }
}
