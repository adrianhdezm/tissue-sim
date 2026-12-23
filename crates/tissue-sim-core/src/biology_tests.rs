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
        from_volume: TypeValues::default(),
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
            ..Default::default()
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
        ..Default::default()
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
            ..Default::default()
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
            ..Default::default()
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
            ..Default::default()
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

// ------------------------------------------------------------------ cell behaviour

use crate::biology::{
    CellBehaviourConfig, ContactLimit, DivisionRule, FieldConfig, FieldSolverConfig,
    FieldTransition, GrowthRule,
};

/// A uniform field `oxygen` held at `c` everywhere, a volume constraint and the given
/// behaviour.
fn behaving(
    mut config: SimulationConfig,
    c: f64,
    behaviour: CellBehaviourConfig,
) -> SimulationConfig {
    config.volume_constraint = Some(VolumeConstraintConfig {
        lambda: per_type(2.0, 2.0),
    });
    config.fields = vec![FieldConfig {
        name: "oxygen".into(),
        solver: FieldSolverConfig::Explicit { steps_per_mcs: 1 },
        diffusion: 0.1,
        fixed: TypeValues::from_pairs([("medium", c), ("dark", c), ("light", c)]),
        ..Default::default()
    }];
    config.cell_behaviour = Some(behaviour);
    config
}

fn growth(types: &[&str], volume_rate: f64, k: f64) -> GrowthRule {
    GrowthRule {
        types: types.iter().map(|t| t.to_string()).collect(),
        field: "oxygen".into(),
        volume_rate,
        surface_rate: 0.0,
        k,
        ..Default::default()
    }
}

fn of_type(sim: &Simulation, t: usize) -> Vec<CellId> {
    sim.cells()
        .ids()
        .filter(|&id| sim.cells().area(id) > 0 && sim.cells().cell_type(id).index() == t)
        .collect()
}

/// Centre of every cell by brute force: positions unwrapped around the cell's first site
/// by the minimum image, averaged, and wrapped into the lattice.
fn brute_centres(sim: &Simulation) -> Vec<Option<[f64; 3]>> {
    let l = sim.lattice();
    let dims = [l.width(), l.height(), l.depth()].map(|v| v as i64);
    let mut first: Vec<Option<[i64; 3]>> = vec![None; sim.cells().len()];
    let mut sum = vec![[0i64; 3]; sim.cells().len()];
    let mut n = vec![0i64; sim.cells().len()];
    for (s, id) in l.sites().iter().enumerate() {
        if id.is_medium() {
            continue;
        }
        let (x, y, z) = l.coords3(s);
        let p = [x, y, z].map(|v| v as i64);
        let r = *first[id.index()].get_or_insert(p);
        for a in 0..3 {
            let mut d = p[a] - r[a];
            if 2 * d > dims[a] {
                d -= dims[a];
            } else if 2 * d <= -dims[a] {
                d += dims[a];
            }
            sum[id.index()][a] += r[a] + d;
        }
        n[id.index()] += 1;
    }
    (0..sim.cells().len())
        .map(|i| {
            (n[i] > 0).then(|| {
                std::array::from_fn(|a| (sum[i][a] as f64 / n[i] as f64).rem_euclid(dims[a] as f64))
            })
        })
        .collect()
}

#[test]
fn the_centre_tracker_matches_a_recount_across_periodic_edges() {
    let rule = CellBehaviourConfig {
        growth: vec![growth(&["dark"], 0.5, 1.0)],
        ..Default::default()
    };
    for mut config in [small_config(701), small_config_3d(702, 3)] {
        config.temperature = 40.0;
        let mut sim = Simulation::new(behaving(config, 1.0, rule.clone())).unwrap();
        // A cell across the corner of the periodic lattice.
        let l = sim.lattice().clone();
        let (w, h) = (l.width() as usize, l.height() as usize);
        let one = CellId::new(1);
        for s in 0..l.len() {
            if l.get(s) == one {
                sim.state_mut().apply_copy_tracked(s, CellId::MEDIUM);
            }
        }
        for (x, y) in [
            (w - 2, h - 2),
            (w - 1, h - 2),
            (0, h - 1),
            (1, 0),
            (w - 1, 0),
            (0, 0),
        ] {
            sim.state_mut().apply_copy_tracked(y * w + x, one);
        }
        for round in 0..6 {
            let centre = sim.state.trackers.centre.as_ref().unwrap();
            for (i, expected) in brute_centres(&sim).into_iter().enumerate() {
                let got = centre.centre(CellId::new(i as u32));
                match (got, expected) {
                    (Some(g), Some(e)) if i > 0 => {
                        for a in 0..3 {
                            let d = (g[a] - e[a]).abs();
                            let n = [w as f64, h as f64, l.depth() as f64][a];
                            assert!(d < 1e-9 || (d - n).abs() < 1e-9, "cell {i}: {g:?} {e:?}");
                        }
                    }
                    (None, None) => {}
                    (g, e) if i > 0 => panic!("cell {i}: {g:?} vs {e:?}"),
                    _ => {}
                }
            }
            sim.verify_invariants().unwrap();
            sim.run(1 + round);
        }
    }
}

#[test]
fn growth_follows_the_saturating_law() {
    let mcs = 10u64;
    for (c, k) in [(10.0, 10.0), (1e6, 10.0), (2.0, 6.0)] {
        let mut rule = growth(&["dark", "light"], 0.04, k);
        rule.surface_rate = 0.0;
        rule.after_mcs = Some(3);
        let behaviour = CellBehaviourConfig {
            growth: vec![rule],
            ..Default::default()
        };
        let mut sim = Simulation::new(behaving(small_config(711), c, behaviour)).unwrap();
        let start = sim.model.as_ref().unwrap().world().volume_target.clone();
        sim.run(mcs);
        let end = &sim.model.as_ref().unwrap().world().volume_target;
        // MCS are counted from 0: the rule acts in MCS 4..=9 (0-based), 6 of the 10.
        let expected = 6.0 * 0.04 * c / (k + c);
        for id in of_type(&sim, 1).into_iter().chain(of_type(&sim, 2)) {
            let grown = end[id.index()] - start[id.index()];
            assert!((grown - expected).abs() < 1e-12, "{grown} vs {expected}");
        }
        if c == k {
            assert!(
                (expected - 3.0 * 0.04).abs() < 1e-12,
                "half the maximum rate"
            );
        }
    }
}

#[test]
fn growth_honours_its_threshold_and_contact_limit() {
    let base = |above: Option<f64>, contact: Option<ContactLimit>| {
        let mut rule = growth(&["dark"], 1.0, 1.0);
        rule.above = above;
        rule.contact = contact;
        let behaviour = CellBehaviourConfig {
            growth: vec![rule],
            ..Default::default()
        };
        let mut sim = Simulation::new(behaving(small_config(712), 2.0, behaviour)).unwrap();
        let start = sim.model.as_ref().unwrap().world().volume_target.clone();
        sim.run(1);
        let end = sim.model.as_ref().unwrap().world().volume_target.clone();
        of_type(&sim, 1)
            .into_iter()
            .filter(|id| end[id.index()] > start[id.index()])
            .count()
    };
    let all = base(None, None);
    assert!(all > 0);
    assert_eq!(base(Some(1.0), None), all, "c = 2 is above 1");
    assert_eq!(base(Some(2.0), None), 0, "c = 2 is not above 2");
    let limit = |below| ContactLimit {
        with: vec!["dark".into(), "light".into()],
        below,
    };
    assert_eq!(base(None, Some(limit(1e9))), all);
    assert_eq!(base(None, Some(limit(0.0))), 0);
    let some = base(None, Some(limit(8.0)));
    assert!(some < all, "only cells with little contact grow");
}

#[test]
fn transitions_take_the_first_matching_rule_and_keep_targets() {
    let rule = |from: &str, to: &str, below: Option<f64>, above: Option<f64>| FieldTransition {
        from: vec![from.into()],
        to: to.into(),
        field: "oxygen".into(),
        below,
        above,
        after_mcs: Some(2),
        ..Default::default()
    };
    let behaviour = CellBehaviourConfig {
        transitions: vec![
            rule("dark", "light", None, Some(100.0)),
            rule("dark", "light", Some(5.0), None),
            rule("light", "dark", Some(5.0), None),
        ],
        ..Default::default()
    };
    let mut sim = Simulation::new(behaving(small_config(721), 3.0, behaviour)).unwrap();
    let dark = of_type(&sim, 1);
    let light = of_type(&sim, 2);
    let targets = sim.model.as_ref().unwrap().world().volume_target.clone();
    sim.run(3);
    assert_eq!(of_type(&sim, 1), dark, "not before MCS 3 (0-based)");
    sim.run(1);
    // Each cell changes once per MCS, by its type at the start of the step.
    assert_eq!(of_type(&sim, 1), light);
    assert_eq!(of_type(&sim, 2), dark);
    let m = sim.biology().unwrap();
    assert_eq!(
        m.get("transitions"),
        Some((dark.len() + light.len()) as f64)
    );
    assert_eq!(m.get("deaths"), Some(0.0));
    let now = &sim.model.as_ref().unwrap().world().volume_target;
    assert_eq!(*now, targets, "targets are kept");
}

#[test]
fn a_transition_into_a_dying_type_is_a_death() {
    let behaviour = CellBehaviourConfig {
        transitions: vec![FieldTransition {
            from: vec!["light".into()],
            to: "dark".into(),
            field: "oxygen".into(),
            below: Some(1.0),
            ..Default::default()
        }],
        ..Default::default()
    };
    let mut config = behaving(small_config(722), 0.5, behaviour);
    config.death = TypeMap::from_pairs([(
        "dark",
        DeathRule {
            shrink_per_mcs: 1.0,
            floor: None,
            ..Default::default()
        },
    )]);
    let mut sim = Simulation::new(config).unwrap();
    let light = of_type(&sim, 2).len();
    let start = sim.model.as_ref().unwrap().world().volume_target.clone();
    sim.run(1);
    let m = sim.biology().unwrap();
    assert_eq!(m.get("deaths"), Some(light as f64));
    assert_eq!(of_type(&sim, 2).len(), 0);
    // Death acts in the same MCS as the change.
    let now = &sim.model.as_ref().unwrap().world().volume_target;
    for id in sim.cells().ids().skip(1) {
        assert_eq!(now[id.index()], start[id.index()] - 1.0);
    }
}

#[test]
fn division_splits_cells_above_the_volume_and_resets_targets() {
    use crate::morphogenesis::Division;
    for (k, method) in [Division::BreadthFirst, Division::RandomPlane]
        .into_iter()
        .enumerate()
    {
        for config in [
            small_config(731 + k as u64),
            small_config_3d(733 + k as u64, 3),
        ] {
            let threshold = config.target_cell_area / 2;
            let behaviour = CellBehaviourConfig {
                division: vec![DivisionRule {
                    types: vec!["dark".into()],
                    above_volume: threshold,
                    daughter: "light".into(),
                    ..Default::default()
                }],
                division_method: method,
                ..Default::default()
            };
            let mut config = behaving(config, 1.0, behaviour);
            config.volume_constraint = Some(VolumeConstraintConfig {
                lambda: per_type(2.0, 3.0),
            });
            config.target_cell_areas = TypeMap::from_pairs([("dark", 30), ("light", 20)]);
            let mut sim = Simulation::new(config).unwrap();
            let n = sim.cells().len();
            let dark = of_type(&sim, 1);
            sim.run(1);
            sim.verify_invariants().unwrap();
            let world = sim.model.as_ref().unwrap().world();
            let children = sim.cells().len() - n;
            assert!(children > 0);
            assert_eq!(
                sim.biology().unwrap().get("divisions"),
                Some(children as f64)
            );
            for i in n..sim.cells().len() {
                let child = CellId::new(i as u32);
                assert_eq!(
                    sim.cells().cell_type(child).index(),
                    2,
                    "the daughter's type"
                );
                assert_eq!(world.volume_target[child.index()], 20.0);
                assert!(sim.cells().area(child) > 0);
            }
            for id in dark {
                assert_eq!(
                    sim.cells().cell_type(id).index(),
                    1,
                    "the mother keeps hers"
                );
                assert!(world.volume_target[id.index()] == 30.0);
            }
        }
    }
}

#[test]
fn behaviour_validation_and_yaml() {
    let ok = CellBehaviourConfig {
        growth: vec![growth(&["dark"], 0.04, 10.0)],
        transitions: vec![FieldTransition {
            from: vec!["dark".into()],
            to: "light".into(),
            field: "oxygen".into(),
            below: Some(5.0),
            after_mcs: Some(100),
            ..Default::default()
        }],
        division: vec![DivisionRule {
            types: vec!["dark".into(), "light".into()],
            above_volume: 54,
            daughter: "dark".into(),
            ..Default::default()
        }],
        ..Default::default()
    };
    let config = behaving(small_config(1), 1.0, ok.clone());
    config.validate().unwrap();
    let text = serde_yaml_ng::to_string(&config).unwrap();
    let back: SimulationConfig = serde_yaml_ng::from_str(&text).unwrap();
    assert_eq!(back, config);
    let bad = |edit: &dyn Fn(&mut CellBehaviourConfig)| {
        let mut b = ok.clone();
        edit(&mut b);
        behaving(small_config(1), 1.0, b).validate().is_err()
    };
    assert!(bad(&|b| b.growth[0].field = "glucose".into()));
    assert!(bad(&|b| b.growth[0].k = 0.0));
    assert!(bad(&|b| b.growth[0].types = vec!["medium".into()]));
    assert!(
        bad(&|b| b.transitions[0].above = Some(1.0)),
        "two thresholds"
    );
    assert!(bad(&|b| b.transitions[0].below = None), "no threshold");
    assert!(bad(&|b| b.division[0].above_volume = 1));
    assert!(
        bad(&|b| b.division.push(b.division[0].clone())),
        "two rules"
    );
    let mut dying_growth = behaving(small_config(1), 1.0, ok.clone());
    dying_growth.death = TypeMap::from_pairs([("dark", DeathRule::default())]);
    assert!(dying_growth.validate().is_err(), "a dying type never grows");
    let mut no_volume = behaving(small_config(1), 1.0, ok);
    no_volume.volume_constraint = None;
    assert!(no_volume.validate().is_err());
}

// ------------------------------------------------------------- links and chemotaxis

use crate::biology::{ChemotaxisRule, LinkUpdate, LinksConfig};

fn linked(mut config: SimulationConfig, lambda: f64, max: f64) -> SimulationConfig {
    config.volume_constraint = Some(VolumeConstraintConfig {
        lambda: per_type(2.0, 2.0),
    });
    config.links = Some(LinksConfig {
        types: vec!["dark".into(), "light".into()],
        lambda,
        target_length: 2.0,
        max_length: max,
        update: LinkUpdate::Fixed,
    });
    config
}

fn link_lengths(sim: &Simulation) -> Vec<f64> {
    let world = sim.model.as_ref().unwrap().world();
    let centre = sim.state.trackers.centre.as_ref().unwrap();
    let mut out = Vec::new();
    for (a, list) in world.links.iter().enumerate() {
        for &b in list.iter().filter(|&&b| b as usize > a) {
            let p = centre.centre(CellId::new(a as u32)).unwrap();
            let q = centre.centre(CellId::new(b)).unwrap();
            out.push(centre.distance(p, q));
        }
    }
    out
}

#[test]
fn links_match_full_recomputation() {
    for (k, mut config) in [small_config(801), small_config_3d(802, 3)]
        .into_iter()
        .enumerate()
    {
        config.temperature = 20.0;
        let mut sim = Simulation::new(linked(config, 0.7, 1e9)).unwrap();
        assert!(
            !link_lengths(&sim).is_empty(),
            "neighbours are linked at t = 0"
        );
        let mut rng = SimRng::seed_from_u64(k as u64);
        sim.run(2);
        sim.verify_invariants().unwrap();
        assert!(sim.energy().links > 0.0);
        check_local_delta(&sim, &mut rng, 300);
        let start = sim.energy().total();
        let mut sum = 0.0;
        for _ in 0..1_500 {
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
fn compucell3d_links_follow_the_plasticity_tracker() {
    // Only dark cells are linked; light cells still gain links to the dark cells they
    // touch whenever they lose a site, as CompuCell3D's tracker does.
    let mut config = linked(small_config_3d(821, 3), 5.0, 6.0);
    config.links.as_mut().unwrap().types = vec!["dark".into()];
    config.links.as_mut().unwrap().update = LinkUpdate::Compucell3d;
    config.temperature = 20.0;
    config.volume_constraint = Some(VolumeConstraintConfig {
        lambda: per_type(8.0, 8.0),
    });
    let mut sim = Simulation::new(config.clone()).unwrap();
    let boundary = config.boundary_condition;
    let linked_type = |sim: &Simulation, id: CellId| {
        !id.is_medium() && sim.config().types().name(sim.cells().cell_type(id)) == "dark"
    };
    let lists = |sim: &Simulation| sim.state.trackers.links.as_ref().unwrap().links.clone();
    assert!(lists(&sim).iter().any(|l| !l.is_empty()), "linked at t = 0");
    let mut checked = 0;
    for _ in 0..20_000 {
        let before = sim.clone();
        if sim.attempt_update() != AttemptOutcome::Accepted {
            continue;
        }
        let site = (0..sim.lattice().len())
            .find(|&s| before.lattice().get(s) != sim.lattice().get(s))
            .unwrap();
        let old = before.lattice().get(site);
        if old.is_medium() {
            continue;
        }
        // The old cell's list: the linked cells it now shares a face with.
        let mut touching = std::collections::BTreeSet::new();
        let sites = sim.lattice().sites();
        for (s, &id) in sites.iter().enumerate() {
            if id != old {
                continue;
            }
            crate::model::steppables::for_each_axial(boundary, false, sim.lattice(), s, |n| {
                let other = sites[n];
                if other != old && linked_type(&sim, other) {
                    touching.insert(other.get());
                }
            });
        }
        let now = lists(&sim);
        assert_eq!(
            now[old.index()],
            touching.iter().copied().collect::<Vec<_>>()
        );
        for &b in &touching {
            assert!(now[b as usize].binary_search(&old.get()).is_ok());
        }
        checked += 1;
        if checked % 50 == 0 {
            sim.verify_invariants().unwrap();
        }
    }
    // ΔH is CompuCell3D's, not a difference of a Hamiltonian (the lists are history and
    // need not be returned), so it is not compared with a full recomputation.
    assert!(checked > 100, "{checked}");
    let m = sim.biology().unwrap();
    assert_eq!(m.get("disappeared"), Some(0.0));
    assert!(m.get("links").unwrap() > 0.0);
    assert!(m.get("ruptured_links").is_some());

    // A checkpoint carries the lists: the resumed run continues bit for bit.
    sim.run(3);
    let bytes = sim.checkpoint().unwrap();
    let mut resumed = Simulation::resume(&bytes).unwrap();
    assert_eq!(resumed.state_hash(), sim.state_hash());
    sim.run(4);
    resumed.run(4);
    assert_eq!(resumed.state_hash(), sim.state_hash());
    assert_eq!(resumed.biology(), sim.biology());
    resumed.verify_invariants().unwrap();
}

#[test]
fn links_pull_cells_together_and_break_for_good() {
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let run = |lambda: f64, target: f64| {
        let mut config = linked(small_config_3d(811, 3), lambda, 1e9);
        config.links.as_mut().unwrap().target_length = target;
        config.temperature = 20.0;
        config.volume_constraint = Some(VolumeConstraintConfig {
            lambda: per_type(8.0, 8.0),
        });
        let mut sim = Simulation::new(config).unwrap();
        sim.run(30);
        assert_eq!(sim.biology().unwrap().get("disappeared"), Some(0.0));
        mean(&link_lengths(&sim))
    };
    let free = run(0.0, 0.0);
    let (short, long) = (run(20.0, 0.0), run(20.0, 8.0));
    assert!(
        short < free - 0.1 && long > free + 0.3,
        "{short} {free} {long}"
    );

    // A short maximum: every longer link breaks at the end of the first MCS and never
    // forms again.
    let mut sim = Simulation::new(linked(small_config(812), 1.0, 4.5)).unwrap();
    let n0 = link_lengths(&sim).len();
    sim.run(1);
    let m = sim.biology().unwrap();
    let (left, broken) = (m.get("links").unwrap(), m.get("ruptured_links").unwrap());
    assert!(broken > 0.0);
    assert_eq!(left + broken, n0 as f64);
    assert!(link_lengths(&sim).iter().all(|&l| l <= 4.5));
    sim.run(20);
    let m = sim.biology().unwrap();
    assert!(m.get("links").unwrap() <= left);
    assert_eq!(
        m.get("links").unwrap() + m.get("ruptured_links").unwrap(),
        n0 as f64
    );
    sim.verify_invariants().unwrap();
}

/// A static field equal to the x coordinate, and chemotaxis of dark cells.
fn chemotactic(lambda: f64, towards: Vec<String>, saturation: Option<f64>) -> Simulation {
    use crate::neighborhood::{Boundaries, BoundaryCondition::NonPeriodic};
    let mut config = small_config(821);
    config.boundary_condition = Boundaries {
        x: NonPeriodic,
        y: NonPeriodic,
        z: NonPeriodic,
    };
    config.volume_constraint = Some(VolumeConstraintConfig {
        lambda: per_type(2.0, 2.0),
    });
    config.fields = vec![FieldConfig {
        name: "attractant".into(),
        solver: FieldSolverConfig::Explicit { steps_per_mcs: 1 },
        diffusion: 0.0,
        ..Default::default()
    }];
    config.chemotaxis = vec![ChemotaxisRule {
        field: "attractant".into(),
        cell_type: "dark".into(),
        lambda,
        saturation,
        towards,
        extension_only: false,
        sensitive_only: false,
    }];
    config.validate().unwrap();
    let mut sim = Simulation::new(config).unwrap();
    let w = sim.lattice().width() as usize;
    let world = sim.model.as_mut().unwrap().world_mut();
    for (s, v) in world.fields[0].values.iter_mut().enumerate() {
        *v = (s % w) as f64;
    }
    sim
}

#[test]
fn chemotaxis_follows_the_merks_rule() {
    use crate::model::terms::{EnergyTerm, Term};
    for saturation in [None, Some(3.0)] {
        let sim = chemotactic(5.0, vec!["medium".into()], saturation);
        let model = sim.model.as_ref().unwrap();
        let term = model
            .terms()
            .iter()
            .find(|t| matches!(t, Term::Chemotaxis(_)))
            .unwrap();
        let f = |c: f64| saturation.map_or(c, |s| c / (s + c));
        let lattice = sim.lattice();
        let w = lattice.width() as usize;
        let cells = sim.cells();
        let (mut checked, mut inhibited) = (0, 0);
        for site in 1..lattice.len() - 1 {
            for source in [site - 1, site + 1] {
                let (old, new) = (lattice.get(site), lattice.get(source));
                let (to, tn) = (cells.cell_type(old).index(), cells.cell_type(new).index());
                let e = term.delta(model.world(), &sim.state, site, source, &[], old, new);
                let gain = 5.0 * (f((source % w) as f64) - f((site % w) as f64));
                let expected = if (tn == 1 && to == 0) || (to == 1 && tn == 0) {
                    checked += 1;
                    gain
                } else {
                    if (tn == 1 || to == 1) && old != new {
                        inhibited += 1;
                    }
                    0.0
                };
                assert_eq!(e, expected, "site {site} from {source}");
            }
        }
        assert!(checked > 0 && inhibited > 0, "{checked} {inhibited}");
    }
}

#[test]
fn chemotaxis_moves_cells_up_the_gradient() {
    let mean_x = |sim: &Simulation| {
        let l = sim.lattice();
        let (mut sum, mut n) = (0.0, 0.0);
        for (s, id) in l.sites().iter().enumerate() {
            if !id.is_medium() && sim.cells().cell_type(*id).index() == 1 {
                sum += (s % l.width() as usize) as f64;
                n += 1.0;
            }
        }
        sum / n
    };
    let drift = |lambda: f64| {
        let mut sim = chemotactic(lambda, vec![], None);
        let x0 = mean_x(&sim);
        sim.run(25);
        sim.verify_invariants().unwrap();
        mean_x(&sim) - x0
    };
    let (down, none, up) = (drift(-8.0), drift(0.0), drift(8.0));
    assert!(down < none - 0.5 && none < up - 0.5, "{down} {none} {up}");
}

#[test]
fn links_and_chemotaxis_validate_and_round_trip() {
    let mut config = linked(small_config(1), 400.0, 20.0);
    config.validate().unwrap();
    let sim = chemotactic(1.0, vec!["medium".into(), "light".into()], Some(1.0));
    let mut both = sim.config().clone();
    both.links = config.links.clone();
    both.validate().unwrap();
    let text = serde_yaml_ng::to_string(&both).unwrap();
    assert!(text.contains("type: dark"), "{text}");
    let back: SimulationConfig = serde_yaml_ng::from_str(&text).unwrap();
    assert_eq!(back, both);
    config.links.as_mut().unwrap().max_length = 0.0;
    assert!(config.validate().is_err());
    let mut bad = both.clone();
    bad.chemotaxis[0].field = "nothing".into();
    assert!(bad.validate().is_err());
    let mut bad = both;
    bad.chemotaxis[0].saturation = Some(0.0);
    assert!(bad.validate().is_err());
}

// ------------------------------------------------------------------- checkpoints

#[test]
fn a_resumed_run_continues_exactly() {
    let text = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/golden_options.json"),
    )
    .unwrap();
    let doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    for name in [
        "biology-death",
        "biology-fields",
        "biology-behaviour",
        "biology-links-chemotaxis",
        "biology-links-compucell3d",
    ] {
        let case = doc["cases"]
            .as_array()
            .unwrap()
            .iter()
            .find(|c| c["name"] == name)
            .unwrap();
        let config: SimulationConfig = serde_json::from_value(case["simulation"].clone()).unwrap();
        let mut whole = Simulation::new(config).unwrap();
        whole.run(6);
        let bytes = whole.checkpoint().unwrap();
        let mut resumed = Simulation::resume(&bytes).unwrap();
        assert_eq!(resumed.state_hash(), whole.state_hash(), "{name}");
        whole.run(8);
        resumed.run(8);
        assert_eq!(resumed.state_hash(), whole.state_hash(), "{name}");
        assert_eq!(resumed.accepted(), whole.accepted(), "{name}");
        assert_eq!(resumed.completed_mcs(), whole.completed_mcs(), "{name}");
        assert_eq!(resumed.biology(), whole.biology(), "{name}");
        assert_eq!(resumed.measurements(), whole.measurements(), "{name}");
        resumed.verify_invariants().unwrap();
        // Every truncation is an error, never a panic or a huge allocation.
        let step = (bytes.len() / 97).max(1);
        for end in (0..bytes.len()).step_by(step) {
            assert!(
                Simulation::resume(&bytes[..end]).is_err(),
                "{name} at {end}"
            );
        }
    }
    assert!(Simulation::resume(b"TSCKPT01").is_err(), "truncated");
    assert!(Simulation::resume(b"not a checkpoint").is_err());
}
