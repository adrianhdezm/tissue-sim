//! Type–type correlation function.
//!
//! Glazier & Graner (1993, Figs. 13d, 21b) follow sorting with a "type–type correlation"
//! without defining it precisely. TissueSim measures, for every distance `r` along the
//! lattice axes, how much more often two sites of *different cells* have the same cell
//! type than they would if the types were placed at random:
//!
//! ```text
//! P(r)  = (# pairs at distance r with the same type) / (# pairs at distance r)
//! P₀    = Σ_t f_t²,   f_t = fraction of the non-medium sites that have type t
//! C(r)  = (P(r) − P₀) / (1 − P₀)
//! ```
//!
//! A pair is two sites `r` apart along one lattice axis (x, y and, in 3D, z), both in
//! cells (not the medium) and in *different* cells, so the trivial correlation inside a
//! cell does not enter. C = 0 for types placed at random, C < 0 for an alternating
//! (checkerboard) arrangement and C → 1 for sorted domains much larger than `r`. Pairs
//! across a periodic boundary wrap; across a fixed boundary they are skipped. C(r) is 0
//! when no pair exists or when the non-medium sites all have one type.

use crate::neighborhood::BoundaryCondition;
use crate::simulation::Simulation;

/// Largest distance measured by default (sites).
pub const DEFAULT_MAX_DISTANCE: u32 = 32;

/// The distances `1..=n` that fit a lattice: `max_distance`, at most half of the smallest
/// extent of the axes that have more than one site.
pub fn distances(dims: [u32; 3], max_distance: u32) -> u32 {
    dims.iter()
        .filter(|&&n| n > 1)
        .map(|&n| n / 2)
        .min()
        .unwrap_or(0)
        .min(max_distance)
}

/// C(r) for `r = 1..=distances(dims, max_distance)` (index `r − 1`); see the module
/// documentation.
pub fn type_correlation(sim: &Simulation, max_distance: u32) -> Vec<f64> {
    let lattice = sim.lattice();
    let cells = sim.cells();
    let geometry = sim.config().geometry();
    let dims = geometry.dims();
    let [w, h, d] = dims.map(|v| v as usize);
    let n = distances(dims, max_distance) as usize;

    // Type code per site (0 = medium) and the type fractions of the non-medium sites.
    let codes: Vec<u8> = (0..lattice.len())
        .map(|s| cells.cell_type(lattice.get(s)).index() as u8)
        .collect();
    let mut by_type = [0u64; 256];
    for &c in &codes {
        by_type[c as usize] += 1;
    }
    let occupied: u64 = by_type[1..].iter().sum();
    let p0: f64 = by_type[1..]
        .iter()
        .map(|&k| {
            let f = k as f64 / occupied.max(1) as f64;
            f * f
        })
        .sum();

    let mut same = vec![0u64; n];
    let mut total = vec![0u64; n];
    let stride = [1, w, w * h];
    for (axis, &extent) in [w, h, d].iter().enumerate() {
        if extent <= 1 {
            continue;
        }
        let periodic = geometry.boundaries.axis(axis) == BoundaryCondition::Periodic;
        for s in 0..codes.len() {
            let ts = codes[s];
            if ts == 0 {
                continue;
            }
            let id = lattice.get(s);
            let at = (s / stride[axis]) % extent;
            for r in 1..=n {
                let to = at + r;
                let other = if to < extent {
                    s + r * stride[axis]
                } else if periodic {
                    s + r * stride[axis] - extent * stride[axis]
                } else {
                    break;
                };
                let tb = codes[other];
                if tb == 0 || lattice.get(other) == id {
                    continue;
                }
                total[r - 1] += 1;
                same[r - 1] += (tb == ts) as u64;
            }
        }
    }
    (0..n)
        .map(|i| {
            if total[i] == 0 || p0 >= 1.0 {
                0.0
            } else {
                (same[i] as f64 / total[i] as f64 - p0) / (1.0 - p0)
            }
        })
        .collect()
}

/// CSV column names of a correlation row with `n` distances: `mcs, c_1, …, c_n`.
pub fn csv_header(n: u32) -> String {
    std::iter::once("mcs".to_owned())
        .chain((1..=n).map(|r| format!("c_{r}")))
        .collect::<Vec<_>>()
        .join(",")
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use super::*;
    use crate::cell::{CellId, CellType};
    use crate::config::SimulationConfig;

    /// A 40 × 40 periodic lattice of 4 × 4 single-type blocks (cells), typed by `typing`.
    fn blocks(typing: impl Fn(u32, u32) -> bool) -> Simulation {
        let mut c = SimulationConfig::default();
        (c.width, c.height) = (40, 40);
        c.initialization.cell_count = 100;
        c.initialization.equilibration_mcs = 0;
        c.initialization.size_jitter = 0.0;
        c.target_cell_area = 4; // a small initial aggregate; every site is repainted
        let mut sim = Simulation::new(c).unwrap();
        let state = sim.state_mut();
        for s in 0..state.lattice.len() {
            let (x, y) = state.lattice.coords(s);
            let id = CellId::new(1 + (y / 4) * 10 + x / 4);
            if state.lattice.get(s) != id {
                state.apply_copy(s, id);
            }
        }
        for y in 0..10 {
            for x in 0..10 {
                let t = if typing(x, y) {
                    CellType::new(1)
                } else {
                    CellType::new(2)
                };
                state.cells.set_type(CellId::new(1 + y * 10 + x), t);
            }
        }
        sim
    }

    #[test]
    fn checkerboard_is_anticorrelated_and_halves_are_correlated() {
        let checker = type_correlation(&blocks(|x, y| (x + y) % 2 == 0), 8);
        assert_eq!(checker.len(), 8);
        // Different-cell pairs at r ≤ 4 along an axis are in the next block, the other
        // type: perfect anticorrelation.
        for r in 1..=4 {
            assert_eq!(checker[r - 1], -1.0, "r = {r}");
        }
        // Two halves (x < 20 dark): at r = 1, 18 of the 20 different-cell pairs per row
        // and column are homotypic, so P = 0.9 and C = 0.8; C falls with r.
        let halves = type_correlation(&blocks(|x, _| x < 5), 8);
        assert!((halves[0] - 0.8).abs() < 1e-12, "{halves:?}");
        assert!(halves[7] < halves[0]);
        // Everything one type: no contrast, C = 0.
        let one = type_correlation(&blocks(|_, _| true), 8);
        assert!(one.iter().all(|&c| c == 0.0));
    }

    #[test]
    fn distances_fit_the_lattice() {
        assert_eq!(distances([300, 300, 1], 32), 32);
        assert_eq!(distances([40, 20, 1], 32), 10);
        assert_eq!(distances([40, 40, 40], 64), 20);
        assert_eq!(csv_header(3), "mcs,c_1,c_2,c_3");
    }
}
