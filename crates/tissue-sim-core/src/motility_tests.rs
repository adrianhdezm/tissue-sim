//! Tests of persistent motility, frozen types and the scattered initial condition
//! (Beltman et al. 2007).

use super::Simulation;
use crate::biology::VolumeConstraintConfig;
use crate::cell::CellId;
use crate::config::{SimulationConfig, SurfaceConstraintConfig};
use crate::hamiltonian::AdhesionMatrix;
use crate::motility::PersistenceRule;
use crate::scatter::{RodsConfig, ScatterConfig};
use crate::type_map::{TypeMap, TypeValues};

/// A small lymph-node-like lattice: T cells, DCs and frozen rods in a 30³ torus, with
/// the paper's energies scaled down by 10⁵.
fn lymph_node(seed: u64, mu_max: f64) -> SimulationConfig {
    let mut c = SimulationConfig {
        width: 30,
        height: 30,
        depth: 30,
        neighbor_order: Some(3),
        seed,
        temperature: 5.0,
        attempts_per_site_per_mcs: 1,
        cell_types: vec!["t_cell".into(), "dc".into(), "rn".into()],
        // Medium (ECM), T cell, DC, RN.
        adhesion_matrix: AdhesionMatrix::new([
            [0.0, 5.0, 0.05, 0.0],
            [5.0, 10.0, 5.03, 5.0],
            [0.05, 5.03, 0.1, 0.05],
            [0.0, 5.0, 0.05, 0.0],
        ]),
        target_cell_areas: TypeMap::from_pairs([("t_cell", 60), ("dc", 400), ("rn", 1)]),
        volume_constraint: Some(VolumeConstraintConfig {
            lambda: TypeValues::from_pairs([("t_cell", 5.0), ("dc", 5.0), ("rn", 0.0)]),
        }),
        surface_constraint: Some(SurfaceConstraintConfig {
            lambda: 0.0,
            target: TypeValues::from_pairs([("t_cell", 0.0), ("dc", 2000.0), ("rn", 0.0)]),
            lambda_by_type: TypeValues::from_pairs([("dc", 0.006)]),
            neighbor_order: None,
        }),
        persistence: vec![PersistenceRule {
            cell_type: "t_cell".into(),
            mu_max,
            interval_mcs: 10,
            rho: 3.0,
            retractions: false,
            lattice_positions: false,
            min_displacement: 0.0,
            on_stop: crate::motility::OnStop::Clear,
            restart: None,
        }],
        frozen_types: vec!["rn".into()],
        ..Default::default()
    };
    c.initialization.scatter = Some(ScatterConfig {
        side: 3,
        counts: TypeMap::from_pairs([("t_cell", 40), ("dc", 3)]),
        rods: Some(RodsConfig {
            cell_type: "rn".into(),
            count: 60,
            radius: 1.0,
            length: 8.0,
        }),
    });
    c.normalize();
    c
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Minimum-image vector from `p` to `q` on a periodic cube of side `n`.
fn vector(p: [f64; 3], q: [f64; 3], n: f64) -> [f64; 3] {
    std::array::from_fn(|a| {
        let mut d = q[a] - p[a];
        if 2.0 * d > n {
            d -= n;
        } else if 2.0 * d < -n {
            d += n;
        }
        d
    })
}

#[test]
fn scattered_start_is_typed_at_t0_and_valid() {
    let sim = Simulation::new(lymph_node(1, 4.0)).unwrap();
    sim.verify_invariants().unwrap();
    assert_eq!(sim.mcs(), 0.0);
    let types = sim.types();
    let (t, dc) = (types.id("t_cell").unwrap(), types.id("dc").unwrap());
    let cells = sim.cells();
    assert_eq!(cells.ids().filter(|&i| cells.cell_type(i) == t).count(), 40);
    assert_eq!(cells.ids().filter(|&i| cells.cell_type(i) == dc).count(), 3);
    for id in cells.ids().take(43) {
        assert_eq!(cells.area(id), 27);
        let (d, mu) = sim.heading(id).unwrap();
        if cells.cell_type(id) == t {
            assert!((dot(d, d) - 1.0).abs() < 1e-12);
            assert_eq!(mu, 4.0);
        } else {
            assert_eq!((d, mu), ([0.0; 3], 0.0));
        }
    }
}

/// μ cos α of cell `id` towards `site` in `sim`.
fn pull(sim: &Simulation, id: CellId, site: usize) -> f64 {
    let (d, m) = sim.heading(id).unwrap();
    let p = sim.cell_centre(id).unwrap();
    let (x, y, z) = sim.lattice().coords3(site);
    let v = vector(p, [x as f64, y as f64, z as f64], 30.0);
    if dot(v, v) == 0.0 {
        // The site at the centre itself: no direction, no bias.
        return 0.0;
    }
    m * dot(v, d) / dot(v, v).sqrt()
}

#[test]
fn persistence_adds_minus_mu_cos_alpha_to_extensions_only() {
    persistence_term(false);
}

#[test]
fn persistence_with_retractions_adds_plus_mu_cos_alpha_to_retractions() {
    persistence_term(true);
}

fn persistence_term(retractions: bool) {
    // At t = 0 two projects that differ only in μ_max have the same lattice and the same
    // directions, so their ΔH differ by exactly the persistence term.
    let with = |mu_max| {
        let mut c = lymph_node(5, mu_max);
        c.persistence[0].retractions = retractions;
        Simulation::new(c).unwrap()
    };
    let (mu, base) = (with(3.5), with(0.0));
    assert_eq!(mu.lattice().sites(), base.lattice().sites());
    let t = mu.types().id("t_cell").unwrap();
    let n = mu.lattice().len();
    let (mut extensions, mut others) = (0, 0);
    for k in 0..4000 {
        let site = (k * 7919) % n;
        let new = CellId::new((k % mu.cells().len()) as u32);
        let old = mu.lattice().get(site);
        if old == new {
            continue;
        }
        let got = mu.delta_energy(site, new) - base.delta_energy(site, new);
        let motile = |id: CellId| !id.is_medium() && mu.cells().cell_type(id) == t;
        let mut expected = 0.0;
        if motile(new) {
            extensions += 1;
            expected -= pull(&mu, new, site);
        } else {
            others += 1;
        }
        if retractions && motile(old) {
            expected += pull(&mu, old, site);
        }
        assert!((got - expected).abs() < 1e-9, "{got} vs {expected}");
    }
    assert!(extensions > 100 && others > 100);
}

#[test]
fn headings_follow_the_displacement_with_the_turning_penalty() {
    let mut sim = Simulation::new(lymph_node(7, 4.0)).unwrap();
    let t = sim.types().id("t_cell").unwrap();
    let ids: Vec<CellId> = sim
        .cells()
        .ids()
        .filter(|&i| sim.cells().cell_type(i) == t)
        .collect();
    let before: Vec<_> = ids
        .iter()
        .map(|&i| (sim.cell_centre(i).unwrap(), sim.heading(i).unwrap()))
        .collect();
    sim.run(9);
    // Not yet renewed.
    for (&i, (_, h)) in ids.iter().zip(&before) {
        assert_eq!(sim.heading(i).unwrap(), *h);
    }
    sim.run(1);
    for (&i, (p, (d0, _))) in ids.iter().zip(&before) {
        let v = vector(*p, sim.cell_centre(i).unwrap(), 30.0);
        let norm = dot(v, v).sqrt();
        let (d, mu) = sim.heading(i).unwrap();
        if norm == 0.0 {
            continue;
        }
        let u = v.map(|x| x / norm);
        for a in 0..3 {
            assert!((d[a] - u[a]).abs() < 1e-12);
        }
        let expected = 4.0 * (-3.0 * (1.0 - dot(u, *d0))).exp();
        assert!((mu - expected).abs() < 1e-12, "{mu} vs {expected}");
    }
    sim.verify_invariants().unwrap();
}

#[test]
fn lattice_positions_measure_rounded_displacements() {
    let mut c = lymph_node(9, 4.0);
    c.persistence[0].lattice_positions = true;
    let mut sim = Simulation::new(c).unwrap();
    let t = sim.types().id("t_cell").unwrap();
    let ids: Vec<CellId> = sim
        .cells()
        .ids()
        .filter(|&i| sim.cells().cell_type(i) == t)
        .collect();
    let round = |p: [f64; 3]| p.map(f64::round);
    let start: Vec<_> = ids
        .iter()
        .map(|&i| (round(sim.cell_centre(i).unwrap()), sim.heading(i).unwrap()))
        .collect();
    sim.run(10);
    let mut zero = 0;
    for (&i, (p, (d0, _))) in ids.iter().zip(&start) {
        let v = vector(*p, round(sim.cell_centre(i).unwrap()), 30.0);
        let norm = dot(v, v).sqrt();
        let (d, mu) = sim.heading(i).unwrap();
        if norm == 0.0 {
            // No rounded displacement: no direction until the next update.
            zero += 1;
            assert_eq!(d, [0.0; 3]);
            continue;
        }
        let u = v.map(|x| x / norm);
        for a in 0..3 {
            assert!((d[a] - u[a]).abs() < 1e-12);
        }
        let expected = 4.0 * (-3.0 * (1.0 - dot(u, *d0))).exp();
        assert!((mu - expected).abs() < 1e-12);
        // Rounded displacements are integer vectors.
        assert!(v.iter().all(|x| (x - x.round()).abs() < 1e-9));
    }
    assert!(zero < ids.len());
    sim.verify_invariants().unwrap();
}

#[test]
fn displacements_below_min_displacement_count_as_stops() {
    let mut c = lymph_node(9, 4.0);
    c.persistence[0].min_displacement = 0.3;
    c.persistence[0].on_stop = crate::motility::OnStop::Random;
    c.persistence[0].restart = Some(0.6);
    let mut sim = Simulation::new(c.clone()).unwrap();
    let t = sim.types().id("t_cell").unwrap();
    let ids: Vec<CellId> = sim
        .cells()
        .ids()
        .filter(|&i| sim.cells().cell_type(i) == t)
        .collect();
    let start: Vec<_> = ids
        .iter()
        .map(|&i| (sim.cell_centre(i).unwrap(), sim.heading(i).unwrap()))
        .collect();
    sim.run(10);
    let (mut short, mut long) = (0, 0);
    for (&i, (p, (d0, _))) in ids.iter().zip(&start) {
        let v = vector(*p, sim.cell_centre(i).unwrap(), 30.0);
        let norm = dot(v, v).sqrt();
        let (d, mu) = sim.heading(i).unwrap();
        if norm < 0.3 {
            // A stop: a new random direction at the restart strength.
            short += 1;
            assert!((mu - 0.6 * 4.0).abs() < 1e-12);
            assert!((dot(d, d) - 1.0).abs() < 1e-9);
            assert!(d.iter().zip(&v).any(|(a, b)| (a - b / norm).abs() > 1e-9));
        } else {
            // Renewed from the exact displacement, as without a threshold.
            long += 1;
            for a in 0..3 {
                assert!((d[a] - v[a] / norm).abs() < 1e-12);
            }
            let expected = 4.0 * (-3.0 * (1.0 - dot(d, *d0))).exp();
            assert!((mu - expected).abs() < 1e-12);
        }
    }
    assert!(short > 0 && long > 0, "{short} short, {long} long");
    sim.verify_invariants().unwrap();
    let project = crate::Project {
        name: "threshold".into(),
        simulation: c.clone(),
        ..Default::default()
    };
    assert_eq!(
        crate::Project::from_yaml(&project.to_yaml()).unwrap(),
        project
    );
    c.persistence[0].min_displacement = -1.0;
    assert!(c.validate().is_err());
}

#[test]
fn frozen_rods_never_change_and_motile_cells_move_further() {
    let travel = |mu_max: f64| {
        let mut sim = Simulation::new(lymph_node(11, mu_max)).unwrap();
        let rn = sim.types().id("rn").unwrap();
        let rods: Vec<(usize, CellId)> = sim
            .lattice()
            .sites()
            .iter()
            .enumerate()
            .filter(|(_, id)| !id.is_medium() && sim.cells().cell_type(**id) == rn)
            .map(|(s, &id)| (s, id))
            .collect();
        assert!(rods.len() > 500);
        let t = sim.types().id("t_cell").unwrap();
        let ids: Vec<CellId> = sim
            .cells()
            .ids()
            .filter(|&i| sim.cells().cell_type(i) == t)
            .collect();
        // Track every T cell through 10-MCS steps, unwrapping by the minimum image.
        let mut pos: Vec<[f64; 3]> = ids.iter().map(|&i| sim.cell_centre(i).unwrap()).collect();
        let mut unwrapped = pos.clone();
        for _ in 0..12 {
            sim.run(10);
            for (k, &i) in ids.iter().enumerate() {
                let now = sim.cell_centre(i).unwrap();
                let v = vector(pos[k], now, 30.0);
                for a in 0..3 {
                    unwrapped[k][a] += v[a];
                }
                pos[k] = now;
            }
        }
        for &(s, id) in &rods {
            assert_eq!(sim.lattice().get(s), id);
        }
        sim.verify_invariants().unwrap();
        let start: Vec<[f64; 3]> = {
            let fresh = Simulation::new(lymph_node(11, mu_max)).unwrap();
            ids.iter().map(|&i| fresh.cell_centre(i).unwrap()).collect()
        };
        let mut sum = 0.0;
        for (p, q) in start.iter().zip(&unwrapped) {
            let v = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
            sum += dot(v, v);
        }
        sum / ids.len() as f64
    };
    let (still, motile) = (travel(0.0), travel(60.0));
    assert!(motile > 4.0 * still, "MSD {motile} vs {still}");
}

#[test]
fn a_resumed_motile_run_continues_exactly() {
    let mut whole = Simulation::new(lymph_node(3, 4.0)).unwrap();
    whole.run(15);
    let bytes = whole.checkpoint().unwrap();
    let mut resumed = Simulation::resume(&bytes).unwrap();
    assert_eq!(resumed.state_hash(), whole.state_hash());
    whole.run(12);
    resumed.run(12);
    assert_eq!(resumed.state_hash(), whole.state_hash());
    resumed.verify_invariants().unwrap();
}

#[test]
fn validation_rejects_bad_blocks() {
    let ok = lymph_node(1, 1.0);
    ok.validate().unwrap();
    let mut c = ok.clone();
    c.frozen_types = vec!["medium".into()];
    assert!(c.validate().is_err());
    let mut c = ok.clone();
    c.persistence[0].interval_mcs = 0;
    assert!(c.validate().is_err());
    let mut c = ok.clone();
    c.persistence.push(c.persistence[0].clone());
    assert!(c.validate().is_err());
    let mut c = ok.clone();
    c.depth = 1;
    assert!(c.validate().is_err(), "rods need 3D");
    let mut c = ok;
    c.initialization.pif = Some("x.pif".into());
    assert!(c.validate().is_err());
}

#[test]
fn project_round_trips_through_yaml() {
    let project = crate::Project {
        name: "lymph".into(),
        simulation: lymph_node(1, 2.0),
        ..Default::default()
    };
    let yaml = project.to_yaml();
    assert_eq!(crate::Project::from_yaml(&yaml).unwrap(), project, "{yaml}");
}

#[test]
fn a_permutation_sweep_visits_every_site_once_per_pass_and_resumes_exactly() {
    let mut c = lymph_node(13, 4.0);
    c.sweep = crate::config::Sweep::Permutation;
    let mut sim = Simulation::new(c.clone()).unwrap();
    // After one MCS (one pass of N attempts) every site was a target exactly once: the
    // order is a permutation and the pass is complete.
    sim.run(1);
    let sweep = sim.sweep().unwrap();
    assert_eq!(sweep.next, sweep.order.len());
    let mut sorted = sweep.order.clone();
    sorted.sort_unstable();
    assert!(sorted.iter().enumerate().all(|(k, &s)| s as usize == k));
    sim.run(4);
    sim.verify_invariants().unwrap();
    // A different trajectory from random targets with the same seed.
    let mut random = Simulation::new(lymph_node(13, 4.0)).unwrap();
    random.run(5);
    assert_ne!(random.state_hash(), sim.state_hash());
    // Mid-pass checkpoint and resume.
    sim.run_attempts(sim.attempts_per_mcs() / 3);
    let bytes = sim.checkpoint().unwrap();
    let mut resumed = Simulation::resume(&bytes).unwrap();
    assert_eq!(resumed.sweep(), sim.sweep());
    sim.run(6);
    resumed.run(6);
    assert_eq!(resumed.state_hash(), sim.state_hash());
    let project = crate::Project {
        name: "sweep".into(),
        simulation: c,
        ..Default::default()
    };
    assert_eq!(
        crate::Project::from_yaml(&project.to_yaml()).unwrap(),
        project
    );
}

#[test]
fn a_random_stop_draws_a_new_direction_at_the_restart_strength() {
    let mut c = lymph_node(9, 4.0);
    c.persistence[0].lattice_positions = true;
    c.persistence[0].on_stop = crate::motility::OnStop::Random;
    c.persistence[0].restart = Some(0.6);
    let mut sim = Simulation::new(c.clone()).unwrap();
    let t = sim.types().id("t_cell").unwrap();
    let ids: Vec<CellId> = sim
        .cells()
        .ids()
        .filter(|&i| sim.cells().cell_type(i) == t)
        .collect();
    let round = |p: [f64; 3]| p.map(f64::round);
    let start: Vec<_> = ids
        .iter()
        .map(|&i| (round(sim.cell_centre(i).unwrap()), sim.heading(i).unwrap()))
        .collect();
    sim.run(10);
    let mut stopped = 0;
    for (&i, (p, (d0, _))) in ids.iter().zip(&start) {
        let v = vector(*p, round(sim.cell_centre(i).unwrap()), 30.0);
        let (d, mu) = sim.heading(i).unwrap();
        assert!((dot(d, d) - 1.0).abs() < 1e-12, "always a direction");
        if dot(v, v) == 0.0 {
            stopped += 1;
            assert!((mu - 0.6 * 4.0).abs() < 1e-12);
            assert_ne!(d, *d0, "a new direction");
        }
    }
    assert!(stopped > 0, "some cells did not move in 10 MCS");
    sim.verify_invariants().unwrap();
    let mut bad = c;
    bad.persistence[0].restart = Some(1.5);
    assert!(bad.validate().is_err());
}
