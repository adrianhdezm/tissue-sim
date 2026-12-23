//! The 2D hexagonal lattice: its neighbourhood, the surface it gives a cell, diffusion
//! on it, and what the configuration refuses.
//!
//! The arrangement follows CompuCell3D's `<LatticeType>Hexagonal</LatticeType>`: site
//! `(x, y)` sits at `(x + ½·[y even], y·√3/2)`, so every site has six nearest neighbours
//! at distance 1 and which `x` reaches the two in an adjacent row depends on the parity
//! of `y`.

#![allow(clippy::field_reassign_with_default)]

mod common;

use common::small_config;
use tissue_sim_core::{
    BoundaryCondition, CellId, Geometry, Lattice, LatticeKind, Neighbors, Simulation,
    SimulationConfig, SurfaceConstraintConfig, TypeValues, VolumeConstraintConfig, hex_offsets,
};

/// How much surface one bond is worth on a hexagonal lattice (CompuCell3D's `surfaceMF`).
const MF: f64 = 0.620_403_239_401_399_7;

fn hex_config(seed: u64, side: u32, cells: u32) -> SimulationConfig {
    let mut c = small_config(seed, cells, side, 10);
    c.lattice = LatticeKind::Hexagonal;
    c
}

/// Face bonds of `cell` to sites held by anything else, counted here from the lattice
/// with the six nearest neighbours of a hexagonal lattice: the cell's surface.
fn hex_surface(lattice: &Lattice, cell: CellId) -> u32 {
    let (w, h) = (lattice.width() as i64, lattice.height() as i64);
    let mut surface = 0;
    for y in 0..h {
        let (dl, dr) = if y % 2 == 0 { (0, 1) } else { (-1, 0) };
        let faces = [(-1, 0), (1, 0), (dl, -1), (dr, -1), (dl, 1), (dr, 1)];
        for x in 0..w {
            if lattice.get((y * w + x) as usize) != cell {
                continue;
            }
            for (dx, dy) in faces {
                let (nx, ny) = ((x + dx).rem_euclid(w), (y + dy).rem_euclid(h));
                if lattice.get((ny * w + nx) as usize) != cell {
                    surface += 1;
                }
            }
        }
    }
    surface
}

/// Real position of site `(x, y)` on a hexagonal lattice, in units of the site spacing.
fn position(x: f64, y: f64) -> (f64, f64) {
    let shift = if (y as i64).rem_euclid(2) == 0 {
        0.5
    } else {
        0.0
    };
    (x + shift, y * (3.0f64).sqrt() / 2.0)
}

#[test]
fn the_shells_hold_six_six_six_and_twelve_sites() {
    // 1, √3, 2, √7: the distance shells of a triangular lattice.
    for (order, expected) in [(1, 6), (2, 12), (3, 18), (4, 30)] {
        let [even, odd] = hex_offsets(order);
        assert_eq!(even.len(), expected, "order {order}, even rows");
        assert_eq!(odd.len(), expected, "order {order}, odd rows");
    }
}

#[test]
fn every_neighbour_sits_at_the_distance_its_shell_says() {
    let shells = [1.0, (3.0f64).sqrt(), 2.0, (7.0f64).sqrt()];
    for (parity, offsets) in hex_offsets(4).iter().enumerate() {
        let y = parity as f64;
        let (ox, oy) = position(10.0, y);
        let mut distances: Vec<f64> = offsets
            .iter()
            .map(|o| {
                let (nx, ny) = position(10.0 + o[0] as f64, y + o[1] as f64);
                ((nx - ox).powi(2) + (ny - oy).powi(2)).sqrt()
            })
            .collect();
        // The list is ordered shell by shell.
        for w in distances.windows(2) {
            assert!(w[0] <= w[1] + 1e-9, "{distances:?}");
        }
        assert!(
            distances
                .iter()
                .all(|d| shells.iter().any(|s| (s - d).abs() < 1e-9)),
            "{distances:?}"
        );
        distances.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        assert_eq!(distances.len(), 4);
    }
}

#[test]
fn the_two_parities_name_the_same_six_directions() {
    // Entry k of an even row's list must point the same way as entry k of an odd row's,
    // or an index into one list would mean something else in the other.
    let [even, odd] = hex_offsets(4);
    for (k, (a, b)) in even.iter().zip(&odd).enumerate() {
        let (ox, oy) = position(10.0, 0.0);
        let (ax, ay) = position(10.0 + a[0] as f64, a[1] as f64);
        let (px, py) = position(10.0, 1.0);
        let (bx, by) = position(10.0 + b[0] as f64, 1.0 + b[1] as f64);
        let (dax, day) = (ax - ox, ay - oy);
        let (dbx, dby) = (bx - px, by - py);
        assert!(
            (dax - dbx).abs() < 1e-9 && (day - dby).abs() < 1e-9,
            "direction {k}: {dax},{day} vs {dbx},{dby}"
        );
    }
}

#[test]
fn neighbours_are_mutual_on_a_periodic_lattice() {
    let geometry =
        Geometry::new(12, 12, 1, BoundaryCondition::Periodic.into()).on(LatticeKind::Hexagonal);
    let n = Neighbors::new(&geometry, 1, 1, Default::default());
    assert_eq!(n.size(), 6);
    let mut buf = [0u32; 56];
    for site in 0..geometry.len() {
        let around: Vec<u32> = n.of(site, &mut buf).to_vec();
        assert_eq!(around.len(), 6);
        let mut sorted = around.clone();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(sorted.len(), 6, "site {site} has a repeated neighbour");
        for other in around {
            let back = n.of(other as usize, &mut buf).to_vec();
            assert!(back.contains(&(site as u32)), "{site} ↔ {other}");
        }
    }
}

/// The surface of a compact cell, which is what the shared-surface rules of a model are
/// measured in. A square lattice gives a cell of `V` sites about `4√V` face bonds, a
/// hexagonal one about `4√3·√V` — the reason a threshold does not carry over.
#[test]
fn a_compact_cell_has_about_four_root_three_root_v_surface() {
    let mut config = hex_config(7, 60, 1);
    config.initialization.cell_count = 1;
    config.target_cell_area = 400;
    config.lambda_area = 1.0;
    config.initialization.equilibration_mcs = 200;
    let sim = Simulation::new(config).expect("hexagonal simulation");
    let id = sim.cells().ids().next().expect("one cell");
    let area = sim.cells().area(id) as f64;
    let surface = hex_surface(sim.lattice(), id) as f64;
    let expected = 4.0 * (3.0f64).sqrt() * area.sqrt();
    // In surface units (a bond is worth MF of them) that is about 4.30√V, the same as
    // the 4√V a square lattice gives a square cell: the point of the factor.
    assert!(
        (surface * MF / (4.3 * area.sqrt()) - 1.0).abs() < 0.2,
        "{} surface units for {area} sites",
        surface * MF
    );
    assert!(
        (surface / expected - 1.0).abs() < 0.2,
        "surface {surface} of a cell of {area} sites, expected about {expected}"
    );
}

#[test]
fn diffusion_conserves_mass_and_spreads_the_same_way_along_both_axes() {
    use tissue_sim_core::{FieldConfig, FieldSolverConfig};
    let mut config = hex_config(8, 40, 1);
    config.fields = vec![FieldConfig {
        name: "signal".into(),
        solver: FieldSolverConfig::Explicit { steps_per_mcs: 1 },
        diffusion: 0.1,
        ..Default::default()
    }];
    let mut sim = Simulation::new(config).expect("hexagonal simulation");
    let (w, h) = (
        sim.lattice().width() as usize,
        sim.lattice().height() as usize,
    );
    let centre = (h / 2) * w + w / 2;
    let mut seed = vec![0.0; w * h];
    seed[centre] = 1.0;
    assert!(sim.set_field("signal", &seed));
    for _ in 0..40 {
        sim.run(1);
    }
    let values = sim.field("signal").expect("field").to_vec();
    let total: f64 = values.iter().sum();
    assert!((total - 1.0).abs() < 1e-9, "mass {total}");
    // Second moments in real coordinates: a hexagonal lattice is isotropic, so the
    // spread along x and y must agree.
    let (cx, cy) = position((w / 2) as f64, (h / 2) as f64);
    let (mut vx, mut vy) = (0.0, 0.0);
    for (s, &v) in values.iter().enumerate() {
        let (x, y) = position((s % w) as f64, (s / w) as f64);
        vx += v * (x - cx).powi(2);
        vy += v * (y - cy).powi(2);
    }
    assert!(vx > 0.0 && (vx / vy - 1.0).abs() < 0.1, "vx {vx}, vy {vy}");
}

/// The surface constraint's energy must be computed from the hexagonal faces, not the
/// square ones, and a bond must be worth `surface_factor()` of surface, as CompuCell3D's
/// `surfaceMF` makes it: the energy is `λ Σ (mf·b − S)²` over the cells, with `b` the
/// cell's face bonds.
#[test]
fn the_surface_energy_counts_the_hexagonal_faces() {
    let mut config = hex_config(9, 30, 12);
    config.neighbor_order = Some(1);
    config.lambda_area = 0.0;
    config.volume_constraint = Some(VolumeConstraintConfig {
        lambda: TypeValues::from_pairs([("dark", 2.0), ("light", 2.0)]),
    });
    config.surface_constraint = Some(SurfaceConstraintConfig {
        lambda: 1.5,
        target: TypeValues::from_pairs([("dark", 20.0), ("light", 20.0)]),
        ..Default::default()
    });
    let sim = Simulation::new(config).expect("hexagonal simulation");
    let expected: f64 = sim
        .cells()
        .ids()
        .filter(|&id| sim.cells().area(id) > 0)
        .map(|id| {
            let s = hex_surface(sim.lattice(), id) as f64 * MF;
            1.5 * (s - 20.0).powi(2)
        })
        .sum();
    let energy = sim.energy().surface;
    assert!(
        (energy - expected).abs() < 1e-6,
        "surface energy {energy}, expected {expected}"
    );
}

#[test]
fn the_configuration_refuses_a_hexagonal_lattice_it_cannot_run() {
    let mut three_d = hex_config(10, 12, 4);
    three_d.depth = 4;
    assert!(three_d.validate().is_err(), "hexagonal is 2D only");

    let mut odd = hex_config(11, 12, 4);
    odd.height = 13;
    odd.boundary_condition = BoundaryCondition::Periodic.into();
    assert!(
        odd.validate().is_err(),
        "an odd height breaks the row parity across a periodic seam"
    );

    let mut odd_open = hex_config(12, 24, 4);
    odd_open.height = 25;
    odd_open.boundary_condition = BoundaryCondition::NonPeriodic.into();
    odd_open.validate().expect("no seam, so no parity to break");
}

#[test]
fn a_square_lattice_is_unchanged_by_the_hexagonal_code() {
    // The same configuration on the default lattice keeps its four face neighbours.
    let geometry = Geometry::new(8, 8, 1, BoundaryCondition::Periodic.into());
    let n = Neighbors::new(&geometry, 1, 1, Default::default());
    assert_eq!(n.size(), 4);
}
