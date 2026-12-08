//! Physics checks of the 3D model (`docs/performance.md` and the model's §12 cite the
//! numbers it prints):
//!
//! 1. a single cell that starts as a cube relaxes towards a sphere, and how well depends
//!    on the neighbour order of its bonds;
//! 2. two-type sorting in 3D follows the J hierarchy (dark cells sort in, light cells
//!    engulf them);
//! 3. an aggregate rounds off faster when the cell–medium J is larger.
//!
//! ```text
//! cargo run --release -p tissue-sim-core --example physics_3d
//! ```

use tissue_sim_core::{AdhesionMatrix, BoundaryCondition, CellId, Simulation, SimulationConfig};

/// π^{1/3} (6V)^{2/3} / A: 1 for a ball, 0.806 for a cube.
fn sphericity(volume: f64, area: f64) -> f64 {
    std::f64::consts::PI.cbrt() * (6.0 * volume).powf(2.0 / 3.0) / area
}

/// Mean half-extent of the sites of `id` along the four body diagonals over that along
/// the three axes: 1 for a ball, √3 ≈ 1.73 for an axis-aligned cube.
fn diagonal_ratio(sim: &Simulation, id: CellId) -> f64 {
    let lattice = sim.lattice();
    let points: Vec<[f64; 3]> = lattice
        .sites()
        .iter()
        .enumerate()
        .filter(|(_, c)| **c == id)
        .map(|(s, _)| {
            let (x, y, z) = lattice.coords3(s);
            [x as f64, y as f64, z as f64]
        })
        .collect();
    let n = points.len() as f64;
    let c: [f64; 3] = std::array::from_fn(|k| points.iter().map(|p| p[k]).sum::<f64>() / n);
    let extent = |u: [f64; 3]| {
        let norm = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        points
            .iter()
            .map(|p| ((0..3).map(|k| (p[k] - c[k]) * u[k]).sum::<f64>() / norm).abs())
            .fold(0.0, f64::max)
    };
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let diagonals = [
        [1.0, 1.0, 1.0],
        [1.0, 1.0, -1.0],
        [1.0, -1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ];
    let mean = |dirs: &[[f64; 3]]| dirs.iter().map(|&u| extent(u)).sum::<f64>() / dirs.len() as f64;
    mean(&diagonals) / mean(&axes)
}

fn base(side: u32) -> SimulationConfig {
    let mut c = SimulationConfig::default();
    (c.width, c.height, c.depth) = (side, side, side);
    c.boundary_condition = BoundaryCondition::NonPeriodic.into();
    c.attempts_per_site_per_mcs = 4;
    c.initialization.equilibration_mcs = 0;
    c.initialization.size_jitter = 0.0;
    c
}

fn single_cell() {
    println!("## 1. A single cell relaxing from a 10³ cube (40³ lattice, 400 MCS)\n");
    println!(
        "| Bond order | Neighbours | Sphericity (start → end) | Diagonal/axis extent (start → end) |"
    );
    println!("|---|---|---|---|");
    for (order, k) in [(1, 6.0), (2, 18.0), (3, 26.0)] {
        let mut c = base(40);
        c.neighbor_order = Some(order);
        c.proposal_neighbor_order = Some(1);
        c.target_cell_area = 1000;
        c.lambda_area = 1.0;
        // The same surface energy per face of a flat interface for every order: a face
        // of the cube cuts 1, 5 and 9 bonds per site at orders 1, 2 and 3.
        let per_face = [1.0, 5.0, 9.0][order as usize - 1];
        let j = 6.0 / per_face;
        c.adhesion_matrix = AdhesionMatrix::new([[0.0, j, j], [j, 0.0, 0.0], [j, 0.0, 0.0]]);
        c.temperature = 3.0;
        c.initialization.cell_count = 1;
        let mut sim = Simulation::new(c).unwrap();
        let id = CellId::new(1);
        let shape = |sim: &Simulation| {
            let m = sim.measurements();
            (
                sphericity(sim.cells().area(id) as f64, m.aggregate_perimeter),
                diagonal_ratio(sim, id),
            )
        };
        let (s0, r0) = shape(&sim);
        sim.run(400);
        let (s1, r1) = shape(&sim);
        println!("| {order} | {k} | {s0:.3} → {s1:.3} | {r0:.3} → {r1:.3} |");
    }
    println!();
}

fn sorting() {
    println!(
        "## 2. Two-type sorting (Graner–Glazier J, 36³ lattice, 125 cells of 64 sites, order 3)\n"
    );
    let mut c = base(36);
    c.neighbor_order = Some(3);
    c.proposal_neighbor_order = Some(1);
    c.target_cell_area = 64;
    c.lambda_area = 1.0;
    // The 2D published hierarchy: J_dd < J_dl < J_ll < J_dm = J_lm (scaled to 26 bonds).
    let s = 8.0 / 26.0;
    c.adhesion_matrix = AdhesionMatrix::new([
        [0.0, 16.0 * s, 16.0 * s],
        [16.0 * s, 2.0 * s, 11.0 * s],
        [16.0 * s, 11.0 * s, 14.0 * s],
    ]);
    c.temperature = 3.0;
    c.initialization.cell_count = 125;
    c.initialization.dark_fraction = 0.5;
    c.initialization.equilibration_mcs = 20;
    let mut sim = Simulation::new(c).unwrap();
    println!(
        "| MCS | dark–light fraction | dark–medium fraction | light–medium fraction | fragmented cells |"
    );
    println!("|---|---|---|---|---|");
    let mut t = 0;
    for target in [0, 50, 200, 600] {
        sim.run(target - t);
        t = target;
        let m = sim.annealed(2).measurements();
        let f = |col: &str| m.get(col).unwrap();
        println!(
            "| {t} | {:.3} | {:.3} | {:.3} | {} |",
            f("fraction_dark_light"),
            f("fraction_dark_medium"),
            f("fraction_light_medium"),
            m.fragmented_cells
        );
    }
    println!();
}

fn rounding() {
    println!(
        "## 3. Aggregate rounding against the cell–medium J (27 cells of 125 sites, 40³, order 3)\n"
    );
    println!("| J(cell, medium) | Sphericity at 0, 5, 10, 20, 50, 200 MCS |");
    println!("|---|---|");
    for j_cm in [1.5, 3.0, 6.0] {
        let mut c = base(40);
        c.neighbor_order = Some(3);
        c.proposal_neighbor_order = Some(1);
        c.target_cell_area = 125;
        c.lambda_area = 1.0;
        let j_cc = 1.0;
        c.adhesion_matrix =
            AdhesionMatrix::new([[0.0, j_cm, j_cm], [j_cm, j_cc, j_cc], [j_cm, j_cc, j_cc]]);
        c.temperature = 3.0;
        c.initialization.cell_count = 27;
        let mut sim = Simulation::new(c).unwrap();
        let mut values = Vec::new();
        let mut t = 0;
        for target in [0, 5, 10, 20, 50, 200] {
            sim.run(target - t);
            t = target;
            let m = sim.measurements();
            values.push(format!(
                "{:.3}",
                sphericity(m.aggregate_area as f64, m.aggregate_perimeter)
            ));
        }
        println!("| {j_cm} | {} |", values.join(", "));
    }
    println!();
}

fn main() {
    let only: Option<String> = std::env::args().nth(1);
    let run = |name: &str| only.as_deref().is_none_or(|o| o == name);
    if run("cell") {
        single_cell();
    }
    if run("sorting") {
        sorting();
    }
    if run("rounding") {
        rounding();
    }
}
