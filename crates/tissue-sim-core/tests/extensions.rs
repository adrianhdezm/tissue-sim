//! Per-type target areas, typing by position, equilibration overrides and medium
//! nucleation (the model options needed by Glazier & Graner 1993).

#![allow(clippy::field_reassign_with_default)]

mod common;

use common::small_config;
use tissue_sim_core::{
    AdhesionMatrix, CellId, CellType, CellTyping, Project, Side, Simulation, SimulationConfig,
};

/// Mean (x, y) of every cell's sites, indexed by cell id.
fn centroids(sim: &Simulation) -> Vec<(f64, f64)> {
    let lattice = sim.lattice();
    let n = sim.cells().len();
    let mut sums = vec![(0.0_f64, 0.0_f64, 0.0_f64); n];
    for (i, id) in lattice.sites().iter().enumerate() {
        let (x, y) = lattice.coords(i);
        let s = &mut sums[id.index()];
        *s = (s.0 + x as f64, s.1 + y as f64, s.2 + 1.0);
    }
    sums.into_iter()
        .map(|(x, y, c)| (x / c.max(1.0), y / c.max(1.0)))
        .collect()
}

fn ids_of(sim: &Simulation, cell_type: CellType) -> Vec<CellId> {
    let cells = sim.cells();
    cells
        .ids()
        .filter(|&id| cells.cell_type(id) == cell_type)
        .collect()
}

#[test]
fn unset_options_leave_yaml_and_trajectory_unchanged() {
    let project = Project::from_yaml("version: 1\nname: plain\n").unwrap();
    let yaml = project.to_yaml();
    for key in [
        "target_cell_area_dark",
        "target_cell_area_light",
        "medium_nucleation_probability",
        "equilibration_temperature",
        "equilibration_lambda_area",
        "equilibration_adhesion_matrix",
        "typing",
        "light_side",
    ] {
        assert!(!yaml.contains(key), "{key} written although unset:\n{yaml}");
    }

    // Overrides equal to the run's values do not change the trajectory.
    let plain = small_config(3, 36, 48, 5);
    let mut explicit = plain.clone();
    explicit.target_cell_area_dark = Some(plain.target_cell_area);
    explicit.target_cell_area_light = Some(plain.target_cell_area);
    explicit.initialization.equilibration_temperature = Some(plain.temperature);
    explicit.initialization.equilibration_lambda_area = Some(plain.lambda_area);
    explicit.initialization.equilibration_adhesion_matrix = Some(plain.adhesion_matrix.clone());
    let (mut a, mut b) = (
        Simulation::new(plain).unwrap(),
        Simulation::new(explicit).unwrap(),
    );
    a.run(3);
    b.run(3);
    assert_eq!(a.state_hash(), b.state_hash());
}

#[test]
fn new_options_round_trip_through_yaml() {
    let text = "version: 1
name: options
simulation:
  target_cell_area_light: 20
  medium_nucleation_probability: 0.5
  initialization:
    equilibration_temperature: 5.0
    equilibration_lambda_area: 1.0
    equilibration_adhesion_matrix:
      - [0.0, 8.0, 8.0]
      - [8.0, 2.0, 2.0]
      - [8.0, 2.0, 2.0]
    typing: by_position
    light_side: bottom
";
    let project = Project::from_yaml(text).unwrap();
    let s = &project.simulation;
    assert_eq!(s.target_area(CellType::Light), 20);
    assert_eq!(s.target_area(CellType::Dark), 40);
    assert_eq!(s.medium_nucleation_probability, 0.5);
    assert_eq!(s.initialization.typing, CellTyping::ByPosition);
    assert_eq!(s.initialization.light_side, Side::Bottom);
    assert_eq!(s.initialization.equilibration_temperature, Some(5.0));
    let again = Project::from_yaml(&project.to_yaml()).unwrap();
    assert_eq!(again, project);
}

#[test]
fn invalid_options_are_rejected() {
    let mut c = SimulationConfig::default();
    c.target_cell_area_light = Some(0);
    assert!(
        c.validate()
            .unwrap_err()
            .to_string()
            .contains("target_cell_area_light")
    );

    for p in [-0.1, 1.0, f64::NAN] {
        let mut c = SimulationConfig::default();
        c.medium_nucleation_probability = p;
        assert!(
            c.validate()
                .unwrap_err()
                .to_string()
                .contains("medium_nucleation_probability")
        );
    }

    let mut c = SimulationConfig::default();
    c.initialization.equilibration_temperature = Some(-1.0);
    assert!(
        c.validate()
            .unwrap_err()
            .to_string()
            .contains("equilibration_temperature")
    );

    let mut c = SimulationConfig::default();
    c.initialization.equilibration_lambda_area = Some(f64::NAN);
    assert!(
        c.validate()
            .unwrap_err()
            .to_string()
            .contains("equilibration_lambda_area")
    );

    let mut m = [[0.0; 3]; 3];
    m[1][2] = 1.0; // asymmetric
    let matrix: AdhesionMatrix = serde_json::from_value(serde_json::json!(m)).unwrap();
    let mut c = SimulationConfig::default();
    c.initialization.equilibration_adhesion_matrix = Some(matrix);
    assert!(c.validate().is_err());

    assert!(
        Project::from_yaml(
            "version: 1\nname: x\nsimulation:\n  initialization:\n    typing: halves\n"
        )
        .is_err()
    );
}

#[test]
fn cells_take_the_target_area_of_their_type() {
    let mut c = small_config(5, 36, 64, 5);
    c.target_cell_area_light = Some(20);
    c.target_cell_area_dark = Some(50);
    c.initialization.equilibration_cell_type = "dark".into();
    // The aggregate is tiled for the equilibration type's area.
    assert_eq!(c.aggregate_side(), 42); // round(√(36 · 50))
    let mut sim = Simulation::new(c).unwrap();
    let cells = sim.cells();
    for id in cells.ids() {
        let expected = match cells.cell_type(id) {
            CellType::Light => 20,
            CellType::Dark => 50,
            other => unreachable!("{other:?}"),
        };
        assert_eq!(cells.target_area(id), expected);
    }
    // Light cells shrink towards their smaller target.
    sim.run(30);
    let mean = |t| {
        let ids = ids_of(&sim, t);
        ids.iter()
            .map(|&id| sim.cells().area(id) as f64)
            .sum::<f64>()
            / ids.len() as f64
    };
    assert!(
        mean(CellType::Light) < 30.0,
        "light {}",
        mean(CellType::Light)
    );
    assert!(mean(CellType::Dark) > 40.0, "dark {}", mean(CellType::Dark));
    sim.verify_invariants().unwrap();
}

#[test]
fn typing_by_position_puts_light_cells_on_the_chosen_side() {
    for (side, dark_fraction) in [
        (Side::Top, 0.5),
        (Side::Bottom, 0.5),
        (Side::Left, 0.25),
        (Side::Right, 0.75),
    ] {
        let mut c = small_config(7, 36, 48, 5);
        c.initialization.typing = CellTyping::ByPosition;
        c.initialization.light_side = side;
        c.initialization.dark_fraction = dark_fraction;
        let sim = Simulation::new(c).unwrap();
        let centre = centroids(&sim);
        let coordinate = |id: CellId| {
            let (x, y) = centre[id.index()];
            match side {
                Side::Top => y,
                Side::Bottom => -y,
                Side::Left => x,
                Side::Right => -x,
                Side::Front | Side::Back => unreachable!("2D"),
            }
        };
        let light = ids_of(&sim, CellType::Light);
        let dark = ids_of(&sim, CellType::Dark);
        assert_eq!(dark.len(), (dark_fraction * 36.0_f64).round() as usize);
        let light_max = light
            .iter()
            .map(|&id| coordinate(id))
            .fold(f64::MIN, f64::max);
        let dark_min = dark
            .iter()
            .map(|&id| coordinate(id))
            .fold(f64::MAX, f64::min);
        assert!(light_max <= dark_min, "{side:?}: {light_max} > {dark_min}");
    }
}

#[test]
fn typing_by_position_draws_no_random_numbers() {
    // Same lattice after initialization, with or without random typing: typing by
    // position consumes nothing, so the subsequent random stream differs from random
    // typing's but is the stream left by equilibration.
    let mut random = small_config(9, 36, 48, 5);
    random.initialization.dark_fraction = 0.0; // all light either way
    let mut positional = random.clone();
    positional.initialization.typing = CellTyping::ByPosition;
    let (a, b) = (
        Simulation::new(random).unwrap(),
        Simulation::new(positional).unwrap(),
    );
    assert_eq!(a.snapshot().lattice, b.snapshot().lattice);
    assert_eq!(a.snapshot().cell_types, b.snapshot().cell_types);
}

#[test]
fn equilibration_overrides_give_one_initial_pattern_for_every_run_parameter() {
    let base = || {
        let mut c = small_config(11, 36, 48, 20);
        c.initialization.equilibration_temperature = Some(5.0);
        c.initialization.equilibration_lambda_area = Some(1.0);
        c.initialization.equilibration_adhesion_matrix = Some(c.adhesion_matrix.clone());
        c
    };
    let reference = Simulation::new(base()).unwrap();
    for (temperature, lambda) in [(0.0, 1.0), (40.0, 1.0), (5.0, 0.1), (5.0, 10.0)] {
        let mut c = base();
        c.temperature = temperature;
        c.lambda_area = lambda;
        c.adhesion_matrix =
            serde_json::from_value(serde_json::json!([[0, 12, 12], [12, 8, 6], [12, 6, 10]]))
                .unwrap();
        let sim = Simulation::new(c).unwrap();
        assert_eq!(
            sim.snapshot().lattice,
            reference.snapshot().lattice,
            "T {temperature}, λ {lambda}"
        );
        assert_eq!(sim.snapshot().cell_types, reference.snapshot().cell_types);
        // The run uses its own parameters after equilibration.
        assert_eq!(sim.temperature(), temperature);
        assert_eq!(sim.lambda_area(), lambda);
    }
    // Without overrides, the run's parameters also drive equilibration.
    let mut hot = small_config(11, 36, 48, 20);
    hot.temperature = 40.0;
    assert_ne!(
        Simulation::new(hot).unwrap().snapshot().lattice,
        reference.snapshot().lattice
    );
}

#[test]
fn medium_nucleation_opens_vacancies_inside_the_aggregate() {
    // Medium sites not 4-connected to the lattice border: without nucleation the medium
    // can only advance from the aggregate's edge, so there are none.
    let enclosed_medium = |sim: &Simulation| {
        let lattice = sim.lattice();
        let (w, h) = (lattice.width() as usize, lattice.height() as usize);
        let mut seen = vec![false; w * h];
        let mut stack: Vec<(usize, usize)> = (0..w)
            .flat_map(|x| [(x, 0), (x, h - 1)])
            .chain((0..h).flat_map(|y| [(0, y), (w - 1, y)]))
            .collect();
        while let Some((x, y)) = stack.pop() {
            let i = y * w + x;
            if seen[i] || !lattice.at(x as u32, y as u32).is_medium() {
                continue;
            }
            seen[i] = true;
            if x > 0 {
                stack.push((x - 1, y));
            }
            if x + 1 < w {
                stack.push((x + 1, y));
            }
            if y > 0 {
                stack.push((x, y - 1));
            }
            if y + 1 < h {
                stack.push((x, y + 1));
            }
        }
        (0..w * h)
            .filter(|&i| !seen[i] && lattice.at((i % w) as u32, (i / w) as u32).is_medium())
            .count()
    };
    // The Fig. 28 setting on a smaller aggregate: small light cells, T = 5.
    let mut c = small_config(13, 144, 100, 5);
    c.temperature = 5.0;
    c.target_cell_area_light = Some(20);
    let mut off = Simulation::new(c.clone()).unwrap();
    c.medium_nucleation_probability = 0.5;
    let mut on = Simulation::new(c).unwrap();
    // Nucleation starts at t = 0: the initial condition is the same, and so is its
    // annealed copy (measurement annealing never nucleates).
    assert_eq!(on.snapshot().lattice, off.snapshot().lattice);
    assert_eq!(on.annealed(2).state_hash(), off.annealed(2).state_hash());
    let (mut most_off, mut most_on) = (0, 0);
    for _ in 0..10 {
        off.run(1);
        on.run(1);
        most_off = most_off.max(enclosed_medium(&off));
        most_on = most_on.max(enclosed_medium(&on));
    }
    on.verify_invariants().unwrap();
    assert_eq!(most_off, 0);
    assert!(most_on > 0);
}
