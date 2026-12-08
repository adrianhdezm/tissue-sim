//! Named cell types: more than two types, renamed types, and their validation.

#![allow(clippy::field_reassign_with_default)]

mod common;

use common::small_config;
use tissue_sim_core::{
    AdhesionMatrix, CellId, CellTypes, Measurements, Project, Simulation, SimulationConfig, TypeMap,
};

/// Three types `a` (cohesive), `b`, `c` (least cohesive), 60 cells on a 64² lattice.
fn three_types(seed: u64) -> SimulationConfig {
    let mut c = small_config(seed, 60, 64, 2);
    c.cell_types = vec!["a".into(), "b".into(), "c".into()];
    c.adhesion_matrix = AdhesionMatrix::from_rows(vec![
        vec![0.0, 16.0, 16.0, 16.0],
        vec![16.0, 2.0, 11.0, 12.0],
        vec![16.0, 11.0, 14.0, 13.0],
        vec![16.0, 12.0, 13.0, 15.0],
    ]);
    c.initialization.type_fractions = TypeMap::from_pairs([("a", 0.5), ("b", 0.3), ("c", 0.2)]);
    c.target_cell_areas = TypeMap::from_pairs([("c", 30)]);
    c
}

#[test]
fn three_types_run_and_measure() {
    let config = three_types(7);
    config.validate().unwrap();
    let mut sim = Simulation::new(config).unwrap();
    let m = sim.measurements();
    assert_eq!(m.cells_by_type, vec![30, 18, 12]);
    assert_eq!(m.get("c_cells"), Some(12.0));
    // Type `c` takes its own target area, the others the default.
    let cells = sim.cells();
    for id in cells.ids() {
        let expected = if cells.cell_type(id).index() == 3 {
            30
        } else {
            40
        };
        assert_eq!(cells.target_area(id), expected);
    }
    for _ in 0..10 {
        sim.run(2);
        sim.verify_invariants().unwrap();
        let m = sim.measurements();
        assert!((m.fraction_sum() - 1.0).abs() < 1e-12);
        assert_eq!(m.columns().len(), m.values().len());
        assert_eq!(m.boundaries.len(), 3 + 3 + 3);
        let edge: f64 = ["a", "b", "c"]
            .iter()
            .map(|t| m.get(&format!("boundary_{t}_medium")).unwrap())
            .sum();
        assert!((m.aggregate_perimeter - edge).abs() < 1e-9);
    }
}

#[test]
fn renaming_two_types_changes_nothing_but_names() {
    let base = small_config(3, 36, 48, 2);
    let mut renamed = base.clone();
    renamed.cell_types = vec!["epi".into(), "mes".into()];
    let (mut a, mut b) = (
        Simulation::new(base).unwrap(),
        Simulation::new(renamed).unwrap(),
    );
    a.run(10);
    b.run(10);
    assert_eq!(a.state_hash(), b.state_hash());
    let (ma, mb) = (a.measurements(), b.measurements());
    assert_eq!(ma.values(), mb.values());
    assert_eq!(mb.columns()[11], "epi_cells");
    let snap = b.snapshot();
    assert_eq!(snap.type_names, ["epi", "mes"]);
    // Default names are omitted from snapshots.
    assert!(
        !serde_json::to_string(&a.snapshot())
            .unwrap()
            .contains("type_names")
    );
}

#[test]
fn three_type_project_round_trips_through_yaml() {
    let mut project = Project::default();
    project.simulation = three_types(1);
    project.simulation.normalize();
    project.validate().unwrap();
    let yaml = project.to_yaml();
    assert!(
        yaml.contains("cell_types: [a, b, c]") || yaml.contains("- a"),
        "{yaml}"
    );
    let back = Project::from_yaml(&yaml).unwrap();
    assert_eq!(back, project);
    let json = Project::from_json(&project.to_json()).unwrap();
    assert_eq!(json, project);
    // Fits may name per-type columns of the declared types.
    let cols = Measurements::columns_for(&CellTypes::new(vec!["a".into(), "b".into(), "c".into()]));
    assert!(cols.iter().any(|c| c == "fraction_b_c"));
}

#[test]
fn invalid_type_declarations_are_rejected() {
    type Edit = Box<dyn Fn(&mut SimulationConfig)>;
    let cases: Vec<(&str, Edit)> = vec![
        ("cell_types", Box::new(|c| c.cell_types = vec![])),
        (
            "cell_types",
            Box::new(|c| c.cell_types = vec!["medium".into(), "b".into()]),
        ),
        (
            "cell_types",
            Box::new(|c| c.cell_types = vec!["a".into(), "a".into()]),
        ),
        (
            "cell_types",
            Box::new(|c| c.cell_types = vec!["A".into(), "b".into()]),
        ),
        (
            "adhesion_matrix",
            Box::new(|c| c.cell_types = vec!["a".into(), "b".into(), "c".into()]),
        ),
        (
            "target_cell_areas",
            Box::new(|c| c.target_cell_areas = TypeMap::from_pairs([("blue", 30)])),
        ),
        (
            "initialization.type_fractions",
            Box::new(|c| {
                c.initialization.type_fractions =
                    TypeMap::from_pairs([("dark", 0.5), ("light", 0.2)])
            }),
        ),
        (
            "initialization.equilibration_cell_type",
            Box::new(|c| c.initialization.equilibration_cell_type = "blue".into()),
        ),
    ];
    for (field, edit) in cases {
        let mut c = small_config(1, 16, 40, 0);
        edit(&mut c);
        let err = c.validate().expect_err(field).to_string();
        assert!(err.contains(field), "{field}: {err}");
    }
    // Three types need explicit fractions.
    let mut c = three_types(1);
    c.initialization.type_fractions = TypeMap::new();
    assert!(c.validate().is_err());
}

mod transitions {
    use super::*;
    use tissue_sim_core::{
        ConditionConfig, DomainConfig, GradientConfig, GradientOrigin, MorphogenesisConfig, Side,
        TransitionConfig,
    };

    fn gradient(origin: GradientOrigin) -> GradientConfig {
        GradientConfig {
            name: "fgf".into(),
            origin,
            points: vec![[10.0, 1.0], [30.0, 0.0]],
        }
    }

    fn row(from: &str, to: &str, when: Vec<ConditionConfig>) -> TransitionConfig {
        TransitionConfig {
            from: from.into(),
            to: to.into(),
            when,
        }
    }

    fn cond(field: &str, above: Option<f64>, below: Option<f64>) -> ConditionConfig {
        ConditionConfig {
            field: field.into(),
            above,
            below,
        }
    }

    /// Mean of field `name` over the sites of each cell.
    fn means(sim: &Simulation, name: &str) -> Vec<f64> {
        let field = sim.field(name).unwrap();
        let mut sum = vec![0.0; sim.cells().len()];
        for (s, id) in sim.lattice().sites().iter().enumerate() {
            sum[id.index()] += field[s];
        }
        // Indexed by cell id (the medium included).
        (0..sim.cells().len() as u32)
            .map(|i| sum[i as usize] / sim.cells().area(CellId::new(i)).max(1) as f64)
            .collect::<Vec<_>>()
    }

    #[test]
    fn first_matching_row_wins_and_conditions_use_cell_means() {
        let mut c = three_types(5);
        c.initialization.type_fractions = TypeMap::from_pairs([("a", 0.0), ("b", 1.0), ("c", 0.0)]);
        c.morphogenesis = Some(MorphogenesisConfig {
            proximal_side: Side::Top,
            gradients: vec![gradient(GradientOrigin::Base)],
            type_transitions: vec![
                row("b", "a", vec![cond("fgf", Some(0.6), None)]),
                // Never reached by cells the first row took.
                row("b", "c", vec![cond("fgf", Some(0.2), None)]),
            ],
            ..MorphogenesisConfig::default()
        });
        c.validate().unwrap();
        let mut sim = Simulation::new(c).unwrap();
        assert_eq!(sim.field_names(), ["fgf"]);
        // The field is the piecewise-linear profile of the distal coordinate (y here).
        let f = sim.field("fgf").unwrap();
        let w = sim.lattice().width() as usize;
        assert_eq!(f[5 * w], 1.0);
        assert_eq!(f[20 * w], 0.5);
        assert_eq!(f[40 * w], 0.0);
        sim.run(1);
        sim.verify_invariants().unwrap();
        // Means after the step equal those the step saw (no copy in between).
        let mean = means(&sim, "fgf");
        let cells = sim.cells();
        let mut changed = [0; 4];
        for id in cells.ids().filter(|&id| cells.is_active(id)) {
            let (t, m) = (cells.cell_type(id).index(), mean[id.index()]);
            let expected = if m > 0.6 {
                1
            } else if m > 0.2 {
                3
            } else {
                2
            };
            assert_eq!(t, expected, "cell {} mean {m}", id.get());
            changed[t] += 1;
        }
        assert!(
            changed[1] > 0 && changed[2] > 0 && changed[3] > 0,
            "{changed:?}"
        );
        let m = sim.morphogenesis().unwrap();
        assert_eq!(m.differentiations, (changed[1] + changed[3]) as u64);
    }

    #[test]
    fn conditions_combine_with_and() {
        let mut c = small_config(9, 36, 48, 2);
        c.morphogenesis = Some(MorphogenesisConfig {
            gradients: vec![
                gradient(GradientOrigin::Base),
                GradientConfig {
                    name: "flat".into(),
                    origin: GradientOrigin::Base,
                    points: vec![[0.0, 0.3]],
                },
            ],
            type_transitions: vec![row(
                "light",
                "dark",
                vec![cond("fgf", Some(0.0), None), cond("flat", None, Some(0.3))],
            )],
            ..MorphogenesisConfig::default()
        });
        let mut sim = Simulation::new(c).unwrap();
        let before = sim.measurements().cells_by_type;
        sim.run(3);
        // `flat` is 0.3 everywhere: `below 0.3` never holds, so nothing changes.
        assert_eq!(sim.measurements().cells_by_type, before);
        assert_eq!(sim.morphogenesis().unwrap().differentiations, 0);
    }

    #[test]
    fn tip_gradients_follow_the_growing_domain() {
        let mut c = small_config(2, 16, 60, 0);
        c.initialization.region = Some(tissue_sim_core::Region {
            x: 10,
            y: 0,
            width: 40,
            height: 10,
            ..Default::default()
        });
        c.morphogenesis = Some(MorphogenesisConfig {
            proximal_side: Side::Top,
            domain: Some(DomainConfig {
                initial_length: 20,
                growth_per_mcs: 1.0,
                start_mcs: 0,
                density_trigger: None,
            }),
            gradients: vec![gradient(GradientOrigin::Tip)],
            ..MorphogenesisConfig::default()
        });
        c.validate().unwrap();
        let mut sim = Simulation::new(c).unwrap();
        let w = sim.lattice().width() as usize;
        // Domain length 20: a site at distal 5 is 15 from the tip.
        assert_eq!(sim.field("fgf").unwrap()[5 * w], 1.0 - (15.0 - 10.0) / 20.0);
        sim.run(5);
        // Length 25: 20 from the tip.
        assert_eq!(sim.field("fgf").unwrap()[5 * w], 0.5);
    }

    #[test]
    fn invalid_transitions_are_rejected() {
        let base = || {
            let mut c = small_config(1, 16, 40, 0);
            c.morphogenesis = Some(MorphogenesisConfig {
                gradients: vec![gradient(GradientOrigin::Base)],
                type_transitions: vec![row("light", "dark", vec![cond("fgf", Some(0.5), None)])],
                ..MorphogenesisConfig::default()
            });
            c
        };
        base().validate().unwrap();
        type Edit = Box<dyn Fn(&mut MorphogenesisConfig)>;
        let cases: Vec<(&str, Edit)> = vec![
            (
                "when[0].field",
                Box::new(|m| m.type_transitions[0].when[0].field = "activator".into()),
            ),
            (
                "when[0].field",
                Box::new(|m| m.type_transitions[0].when[0].field = "fgf2".into()),
            ),
            (
                "when[0]",
                Box::new(|m| m.type_transitions[0].when[0].below = Some(0.1)),
            ),
            (
                "when[0]",
                Box::new(|m| m.type_transitions[0].when[0].above = None),
            ),
            ("when", Box::new(|m| m.type_transitions[0].when.clear())),
            (
                "type_transitions[0]",
                Box::new(|m| m.type_transitions[0].to = "light".into()),
            ),
            (
                "type_transitions[0]",
                Box::new(|m| m.type_transitions[0].from = "blue".into()),
            ),
            (
                "points",
                Box::new(|m| m.gradients[0].points = vec![[1.0, 0.0], [1.0, 1.0]]),
            ),
            ("points", Box::new(|m| m.gradients[0].points.clear())),
            ("name", Box::new(|m| m.gradients[0].name = "sam".into())),
            (
                "name",
                Box::new(|m| m.gradients.push(gradient(GradientOrigin::Tip))),
            ),
        ];
        for (field, edit) in cases {
            let mut c = base();
            edit(c.morphogenesis.as_mut().unwrap());
            let err = c.validate().expect_err(field).to_string();
            assert!(err.contains(field), "{field}: {err}");
        }
    }

    #[test]
    fn transition_tables_round_trip_through_yaml() {
        let yaml = r#"
name: map
simulation:
  width: 48
  height: 48
  cell_types: [non_condensing, condensing]
  initialization:
    cell_count: 36
    equilibration_mcs: 0
  morphogenesis:
    gradients:
      - name: fgf
        origin: tip
        points: [[0, 1.0], [8, 1.0], [24, 0.0]]
    type_transitions:
      - from: non_condensing
        to: condensing
        when:
          - field: fgf
            below: 0.5
"#;
        let project = Project::from_yaml(yaml).unwrap();
        let morph = project.simulation.morphogenesis.as_ref().unwrap();
        assert_eq!(morph.gradients[0].origin, GradientOrigin::Tip);
        assert_eq!(morph.type_transitions[0].when[0].below, Some(0.5));
        let back = Project::from_yaml(&project.to_yaml()).unwrap();
        assert_eq!(back, project);
        // The default equilibration type stands for the first declared type.
        assert_eq!(
            project.simulation.initialization.equilibration_cell_type,
            "non_condensing"
        );
    }
}
