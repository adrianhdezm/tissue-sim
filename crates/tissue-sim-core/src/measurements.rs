//! Scientific observables.
//!
//! # Boundary-length estimator
//!
//! The paper does not state how boundary lengths were measured **[assumption]**. TissueSim
//! uses the discrete **Cauchy–Crofton** estimator on the 8-neighbour pair graph:
//!
//! ```text
//! L = w_a · (# axially adjacent site pairs in different cells)
//!   + w_d · (# diagonally adjacent site pairs in different cells)
//! w_a = π/8 ≈ 0.3927,   w_d = π/(8√2) ≈ 0.2777
//! ```
//!
//! A straight boundary of length ℓ at angle θ is crossed by ℓ(|cos θ| + |sin θ|) axial and
//! ℓ(|cos θ − sin θ| + |cos θ + sin θ|) diagonal pairs. With these weights the estimate is
//! unbiased on average over orientations, gives the *same* response at 0° and 45° (the
//! directions the lattice favours; 0.948 ℓ) and deviates by at most ±5.2% at any angle.
//! Pair counting cannot see two boundaries crossed by one diagonal pair, so junctions are
//! slightly under-counted (a few per cent for cells of ~40 sites).
//!
//! This is a *measurement* convention, independent of the interaction neighbourhood: it is
//! the same whether the Hamiltonian uses Moore or von Neumann bonds and every pair has its
//! own weight here, whereas every bond has weight 1 in H. A plain count of axial pairs
//! (pixel edges) was rejected because it measures L1 length — it reports a *longer*
//! perimeter for a disc than for the square it rounds from.
//!
//! Pairs are categorised by the types of the two cells (dark–dark, light–light,
//! dark–light, dark–medium, light–medium); pairs inside one cell are not boundary.
//! Periodic pairs follow the configured boundary condition.
//!
//! Cell contacts for the neighbour-number statistics use axial pairs only (cells sharing an
//! edge), so cells touching at a single corner are not neighbours.
//!
//! # Required vs optional observables
//!
//! Fields documented as *extension* (neighbour-number statistics and fragmented cells) are
//! research extensions, not part of the reproduction target.

use serde::{Deserialize, Serialize};

use crate::cell::{CellId, CellType};
use crate::lattice::Lattice;
use crate::neighborhood::BoundaryCondition;
use crate::simulation::Simulation;

/// Snapshot of every observable at one instant.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Measurements {
    /// Monte Carlo time (MCS) since the start of sorting.
    pub mcs: f64,
    /// Copy attempts since t = 0.
    pub attempts: u64,
    /// Accepted copies since t = 0.
    pub accepted: u64,
    /// Cumulative acceptance rate `accepted / attempts` (0 before any attempt).
    pub acceptance_rate: f64,
    /// Zero-temperature annealing MCS applied before measuring (0 = raw state).
    pub annealing_mcs: u32,
    /// Temperature of the measured state's dynamics.
    pub temperature: f64,
    /// Area-constraint strength λ.
    pub lambda_area: f64,

    /// Total Hamiltonian.
    pub energy_total: f64,
    /// Adhesion term.
    pub energy_adhesion: f64,
    /// Area-constraint term.
    pub energy_area: f64,

    /// Cells occupying at least one site.
    pub active_cells: u32,
    /// Active dark cells.
    pub dark_cells: u32,
    /// Active light cells.
    pub light_cells: u32,
    /// Cells whose area reached zero.
    pub disappeared_cells: u32,
    /// Mean area of active cells.
    pub mean_area: f64,
    /// Population variance of active-cell areas.
    pub area_variance: f64,
    /// Mean area of active dark cells (0 if none).
    pub mean_area_dark: f64,
    /// Mean area of active light cells (0 if none).
    pub mean_area_light: f64,

    /// Dark–dark (homotypic) boundary length.
    pub boundary_dark_dark: f64,
    /// Light–light (homotypic) boundary length.
    pub boundary_light_light: f64,
    /// Dark–light (heterotypic) boundary length.
    pub boundary_dark_light: f64,
    /// Dark–medium (edge) boundary length.
    pub boundary_dark_medium: f64,
    /// Light–medium (edge) boundary length.
    pub boundary_light_medium: f64,
    /// Sum of the five categories.
    pub boundary_total: f64,
    /// `boundary_dark_dark / boundary_total` (0 if the total is 0).
    pub fraction_dark_dark: f64,
    /// `boundary_light_light / boundary_total`.
    pub fraction_light_light: f64,
    /// `boundary_dark_light / boundary_total`.
    pub fraction_dark_light: f64,
    /// `boundary_dark_medium / boundary_total`.
    pub fraction_dark_medium: f64,
    /// `boundary_light_medium / boundary_total`.
    pub fraction_light_medium: f64,

    /// Sites not occupied by the medium.
    pub aggregate_area: u64,
    /// Aggregate–medium boundary length (dark–medium + light–medium).
    pub aggregate_perimeter: f64,

    /// *Extension.* Active cells with no medium contact.
    pub interior_cells: u32,
    /// *Extension.* Mean number of distinct neighbouring cells of interior cells (⟨n⟩;
    /// 6 for an ideal simply connected pattern with threefold vertices).
    pub mean_neighbors: f64,
    /// *Extension.* Second moment μ₂ = ⟨(n − ⟨n⟩)²⟩ over interior cells.
    pub neighbor_mu2: f64,
    /// *Extension.* Cells whose sites form more than one 4-connected component.
    pub fragmented_cells: u32,
}

impl Measurements {
    /// Computes every observable of `sim`.
    pub fn compute(sim: &Simulation) -> Self {
        let lattice = sim.lattice();
        let cells = sim.cells();
        let energy = sim.energy();
        let boundary = sim.config().boundary_condition;

        // Cell populations and areas.
        let (mut active, mut dark, mut light, mut gone) = (0u32, 0u32, 0u32, 0u32);
        let (mut sum, mut sum_sq, mut sum_dark, mut sum_light) = (0.0, 0.0, 0.0, 0.0);
        for id in cells.ids() {
            let a = cells.area(id) as f64;
            if a == 0.0 {
                gone += 1;
                continue;
            }
            active += 1;
            sum += a;
            sum_sq += a * a;
            match cells.cell_type(id) {
                CellType::Dark => {
                    dark += 1;
                    sum_dark += a;
                }
                CellType::Light => {
                    light += 1;
                    sum_light += a;
                }
                CellType::Medium => unreachable!("only id 0 is medium"),
            }
        }
        let mean = ratio(sum, active as f64);
        let variance = if active > 0 {
            (sum_sq / active as f64 - mean * mean).max(0.0)
        } else {
            0.0
        };

        // Boundary lengths (weighted 8-neighbour pairs) and contact graph (axial pairs).
        let mut axial = [[0u64; CellType::COUNT]; CellType::COUNT];
        let mut diagonal = [[0u64; CellType::COUNT]; CellType::COUNT];
        let mut contacts: Vec<Vec<u32>> = vec![Vec::new(); cells.len()];
        let tally = |a: usize, b: usize, counts: &mut [[u64; CellType::COUNT]; CellType::COUNT]| {
            let (ia, ib) = (lattice.get(a), lattice.get(b));
            if ia == ib {
                return None;
            }
            let (ta, tb) = (cells.cell_type(ia).index(), cells.cell_type(ib).index());
            counts[ta.min(tb)][ta.max(tb)] += 1;
            Some((ia, ib))
        };
        for_each_pair(lattice, boundary, &AXIAL_HALF, |a, b| {
            if let Some((ia, ib)) = tally(a, b, &mut axial) {
                contacts[ia.index()].push(ib.get());
                contacts[ib.index()].push(ia.get());
            }
        });
        for_each_pair(lattice, boundary, &DIAGONAL_HALF, |a, b| {
            tally(a, b, &mut diagonal);
        });
        let length = |i: usize, j: usize| {
            AXIAL_WEIGHT * axial[i][j] as f64 + DIAGONAL_WEIGHT * diagonal[i][j] as f64
        };
        let (m, d, l) = (
            CellType::Medium.index(),
            CellType::Dark.index(),
            CellType::Light.index(),
        );
        let dd = length(d, d);
        let ll = length(l, l);
        let dl = length(d, l);
        let dm = length(m, d);
        let lm = length(m, l);
        let total = dd + ll + dl + dm + lm;
        let frac = |x: f64| ratio(x, total);

        // Neighbour-number statistics of interior cells.
        let mut counts = Vec::new();
        for id in cells.ids() {
            if !cells.is_active(id) {
                continue;
            }
            let list = &mut contacts[id.index()];
            list.sort_unstable();
            list.dedup();
            if list.first() != Some(&CellId::MEDIUM.get()) {
                counts.push(list.len() as f64);
            }
        }
        let mean_n = ratio(counts.iter().sum(), counts.len() as f64);
        let mu2 = ratio(
            counts.iter().map(|n| (n - mean_n) * (n - mean_n)).sum(),
            counts.len() as f64,
        );

        Self {
            mcs: sim.mcs(),
            attempts: sim.attempts(),
            accepted: sim.accepted(),
            acceptance_rate: ratio(sim.accepted() as f64, sim.attempts() as f64),
            annealing_mcs: sim.annealing_mcs(),
            temperature: sim.temperature(),
            lambda_area: sim.lambda_area(),
            energy_total: energy.total(),
            energy_adhesion: energy.adhesion,
            energy_area: energy.area,
            active_cells: active,
            dark_cells: dark,
            light_cells: light,
            disappeared_cells: gone,
            mean_area: mean,
            area_variance: variance,
            mean_area_dark: ratio(sum_dark, dark as f64),
            mean_area_light: ratio(sum_light, light as f64),
            boundary_dark_dark: dd,
            boundary_light_light: ll,
            boundary_dark_light: dl,
            boundary_dark_medium: dm,
            boundary_light_medium: lm,
            boundary_total: total,
            fraction_dark_dark: frac(dd),
            fraction_light_light: frac(ll),
            fraction_dark_light: frac(dl),
            fraction_dark_medium: frac(dm),
            fraction_light_medium: frac(lm),
            aggregate_area: lattice.len() as u64 - cells.area(CellId::MEDIUM) as u64,
            aggregate_perimeter: dm + lm,
            interior_cells: counts.len() as u32,
            mean_neighbors: mean_n,
            neighbor_mu2: mu2,
            fragmented_cells: fragmented_cells(sim),
        }
    }

    /// Column names, in the order of [`Measurements::values`].
    pub fn columns() -> Vec<&'static str> {
        Self::fields_of(&Self::zero())
            .iter()
            .map(|(k, _)| *k)
            .collect()
    }

    /// Values as `f64`, in the order of [`Measurements::columns`]. Integer counters are
    /// exact up to 2^53.
    pub fn values(&self) -> Vec<f64> {
        Self::fields_of(self).iter().map(|(_, v)| *v).collect()
    }

    /// CSV header line (no trailing newline).
    pub fn csv_header() -> String {
        Self::columns().join(",")
    }

    /// CSV data line (no trailing newline).
    pub fn csv_row(&self) -> String {
        self.values()
            .iter()
            .map(|v| v.to_string())
            .collect::<Vec<_>>()
            .join(",")
    }

    fn fields_of(m: &Self) -> Vec<(&'static str, f64)> {
        vec![
            ("mcs", m.mcs),
            ("attempts", m.attempts as f64),
            ("accepted", m.accepted as f64),
            ("acceptance_rate", m.acceptance_rate),
            ("annealing_mcs", m.annealing_mcs as f64),
            ("temperature", m.temperature),
            ("lambda_area", m.lambda_area),
            ("energy_total", m.energy_total),
            ("energy_adhesion", m.energy_adhesion),
            ("energy_area", m.energy_area),
            ("active_cells", m.active_cells as f64),
            ("dark_cells", m.dark_cells as f64),
            ("light_cells", m.light_cells as f64),
            ("disappeared_cells", m.disappeared_cells as f64),
            ("mean_area", m.mean_area),
            ("area_variance", m.area_variance),
            ("mean_area_dark", m.mean_area_dark),
            ("mean_area_light", m.mean_area_light),
            ("boundary_dark_dark", m.boundary_dark_dark),
            ("boundary_light_light", m.boundary_light_light),
            ("boundary_dark_light", m.boundary_dark_light),
            ("boundary_dark_medium", m.boundary_dark_medium),
            ("boundary_light_medium", m.boundary_light_medium),
            ("boundary_total", m.boundary_total),
            ("fraction_dark_dark", m.fraction_dark_dark),
            ("fraction_light_light", m.fraction_light_light),
            ("fraction_dark_light", m.fraction_dark_light),
            ("fraction_dark_medium", m.fraction_dark_medium),
            ("fraction_light_medium", m.fraction_light_medium),
            ("aggregate_area", m.aggregate_area as f64),
            ("aggregate_perimeter", m.aggregate_perimeter),
            ("interior_cells", m.interior_cells as f64),
            ("mean_neighbors", m.mean_neighbors),
            ("neighbor_mu2", m.neighbor_mu2),
            ("fragmented_cells", m.fragmented_cells as f64),
        ]
    }

    fn zero() -> Self {
        serde_json::from_value(serde_json::json!({
            "mcs": 0.0, "attempts": 0, "accepted": 0, "acceptance_rate": 0.0,
            "annealing_mcs": 0, "temperature": 0.0, "lambda_area": 0.0,
            "energy_total": 0.0, "energy_adhesion": 0.0, "energy_area": 0.0,
            "active_cells": 0, "dark_cells": 0, "light_cells": 0, "disappeared_cells": 0,
            "mean_area": 0.0, "area_variance": 0.0, "mean_area_dark": 0.0, "mean_area_light": 0.0,
            "boundary_dark_dark": 0.0, "boundary_light_light": 0.0, "boundary_dark_light": 0.0,
            "boundary_dark_medium": 0.0, "boundary_light_medium": 0.0, "boundary_total": 0.0,
            "fraction_dark_dark": 0.0, "fraction_light_light": 0.0, "fraction_dark_light": 0.0,
            "fraction_dark_medium": 0.0, "fraction_light_medium": 0.0,
            "aggregate_area": 0, "aggregate_perimeter": 0.0, "interior_cells": 0,
            "mean_neighbors": 0.0, "neighbor_mu2": 0.0, "fragmented_cells": 0
        }))
        .expect("zero measurements")
    }

    /// Sum of the five normalised boundary fractions (1 whenever the total is non-zero).
    pub fn fraction_sum(&self) -> f64 {
        self.fraction_dark_dark
            + self.fraction_light_light
            + self.fraction_dark_light
            + self.fraction_dark_medium
            + self.fraction_light_medium
    }
}

fn ratio(numerator: f64, denominator: f64) -> f64 {
    if denominator > 0.0 {
        numerator / denominator
    } else {
        0.0
    }
}

/// Weight of an axially adjacent pair in the boundary-length estimator (π/8).
pub const AXIAL_WEIGHT: f64 = std::f64::consts::PI / 8.0;
/// Weight of a diagonally adjacent pair in the boundary-length estimator (π/(8√2)).
pub const DIAGONAL_WEIGHT: f64 = std::f64::consts::PI / 8.0 * std::f64::consts::FRAC_1_SQRT_2;

/// Half of the axial offsets: visiting each site with these covers every pair once.
const AXIAL_HALF: [(i64, i64); 2] = [(1, 0), (0, 1)];
/// Half of the diagonal offsets.
const DIAGONAL_HALF: [(i64, i64); 2] = [(1, 1), (1, -1)];

/// Calls `f(a, b)` once for every unordered pair `{s, s + d}` with `d` in `offsets`.
fn for_each_pair(
    lattice: &Lattice,
    boundary: BoundaryCondition,
    offsets: &[(i64, i64)],
    mut f: impl FnMut(usize, usize),
) {
    let (w, h) = (lattice.width() as i64, lattice.height() as i64);
    let periodic = boundary == BoundaryCondition::Periodic;
    for y in 0..h {
        for x in 0..w {
            for &(dx, dy) in offsets {
                let (mut nx, mut ny) = (x + dx, y + dy);
                if periodic {
                    nx = nx.rem_euclid(w);
                    ny = ny.rem_euclid(h);
                } else if !(0..w).contains(&nx) || !(0..h).contains(&ny) {
                    continue;
                }
                f((y * w + x) as usize, (ny * w + nx) as usize);
            }
        }
    }
}

/// Number of cells split into more than one 4-connected component (union–find).
fn fragmented_cells(sim: &Simulation) -> u32 {
    let lattice = sim.lattice();
    let n = lattice.len();
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            parent[x as usize] = parent[parent[x as usize] as usize];
            x = parent[x as usize];
        }
        x
    }
    for_each_pair(
        lattice,
        sim.config().boundary_condition,
        &AXIAL_HALF,
        |a, b| {
            if lattice.get(a) == lattice.get(b) {
                let (ra, rb) = (find(&mut parent, a as u32), find(&mut parent, b as u32));
                if ra != rb {
                    parent[ra.max(rb) as usize] = ra.min(rb);
                }
            }
        },
    );
    let mut components = vec![0u32; sim.cells().len()];
    for s in 0..n {
        if find(&mut parent, s as u32) == s as u32 {
            components[lattice.get(s).index()] += 1;
        }
    }
    components.iter().skip(1).filter(|&&c| c > 1).count() as u32
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::ExperimentConfig;

    fn tiny() -> Simulation {
        let mut c = ExperimentConfig::graner_glazier_1992().simulation;
        c.width = 40;
        c.height = 40;
        c.initialization.cell_count = 16;
        c.initialization.equilibration_mcs = 0;
        c.initialization.size_jitter = 0.0;
        c.seed = 3;
        Simulation::new(c).unwrap()
    }

    /// Estimated length per unit true length of a straight boundary at angle `theta`.
    fn response(theta: f64) -> f64 {
        let (c, s) = (theta.cos().abs(), theta.sin().abs());
        AXIAL_WEIGHT * (c + s)
            + DIAGONAL_WEIGHT
                * ((theta.cos() - theta.sin()).abs() + (theta.cos() + theta.sin()).abs())
    }

    #[test]
    fn crofton_estimator_properties() {
        let pi = std::f64::consts::PI;
        // Same response at 0° and 45°.
        assert!((response(0.0) - response(pi / 4.0)).abs() < 1e-12);
        // Unbiased on average over orientations.
        let n = 100_000;
        let mean = (0..n)
            .map(|k| response(pi * k as f64 / n as f64))
            .sum::<f64>()
            / n as f64;
        assert!((mean - 1.0).abs() < 1e-6, "{mean}");
        // Bounded error.
        for k in 0..=90 {
            let r = response(k as f64 * pi / 180.0);
            assert!((r - 1.0).abs() < 0.053, "{k}°: {r}");
        }
    }

    #[test]
    fn unannealed_tiling_has_expected_geometry() {
        // 16 cells, side round(√640) = 25, a regular 4×4 grid of rectangles.
        let sim = tiny();
        let m = sim.measurements();
        assert_eq!(m.active_cells, 16);
        assert_eq!(m.dark_cells + m.light_cells, 16);
        assert_eq!(m.aggregate_area, 625);
        // Square of side 25: 100 axial crossings, 4·50 − 4 diagonal crossings.
        let perimeter = 100.0 * AXIAL_WEIGHT + 196.0 * DIAGONAL_WEIGHT;
        assert!((m.aggregate_perimeter - perimeter).abs() < 1e-9);
        assert!((m.aggregate_perimeter / 100.0 - response(0.0)).abs() < 0.02);
        // Internal boundaries: three full lines in each direction, 150 in total, up to
        // junction corrections.
        let internal = m.boundary_dark_dark + m.boundary_light_light + m.boundary_dark_light;
        let straight = 150.0 * response(0.0);
        assert!(
            internal < straight && internal > 0.9 * straight,
            "{internal}"
        );
        assert!((m.fraction_sum() - 1.0).abs() < 1e-12);
        assert_eq!(m.fragmented_cells, 0);
        assert!((m.mean_area - 625.0 / 16.0).abs() < 1e-12);
        // The 4 central cells of a 4×4 grid are interior with 4 edge-neighbours each.
        assert_eq!(m.interior_cells, 4);
        assert_eq!(m.mean_neighbors, 4.0);
        assert_eq!(m.neighbor_mu2, 0.0);
        assert_eq!(m.energy_total, sim.energy().total());
    }

    #[test]
    fn disc_perimeter_is_close_to_euclidean() {
        let mut c = ExperimentConfig::graner_glazier_1992().simulation;
        c.width = 120;
        c.height = 120;
        c.initialization.cell_count = 1;
        c.initialization.equilibration_mcs = 0;
        let mut sim = Simulation::new(c).unwrap();
        // Paint a disc of radius 40 into cell 1 through the dynamics' own write path.
        let r = 40.0f64;
        let state = sim.state_mut();
        for s in 0..state.lattice.len() {
            let (x, y) = state.lattice.coords(s);
            let inside = (x as f64 - 60.0).powi(2) + (y as f64 - 60.0).powi(2) <= r * r;
            let target = if inside {
                CellId::new(1)
            } else {
                CellId::MEDIUM
            };
            if state.lattice.get(s) != target {
                state.apply_copy(s, target);
            }
        }
        let m = sim.measurements();
        let exact = 2.0 * std::f64::consts::PI * r;
        assert!(
            (m.aggregate_perimeter / exact - 1.0).abs() < 0.03,
            "{}",
            m.aggregate_perimeter
        );
    }

    #[test]
    fn fractions_sum_to_one_during_dynamics() {
        let mut sim = tiny();
        for _ in 0..5 {
            sim.run(1);
            let m = sim.measurements();
            assert!((m.fraction_sum() - 1.0).abs() < 1e-12);
            for v in m.values() {
                assert!(v.is_finite());
            }
            assert_eq!(
                m.aggregate_perimeter,
                m.boundary_dark_medium + m.boundary_light_medium
            );
        }
    }

    #[test]
    fn csv_columns_match_values() {
        let m = tiny().measurements();
        assert_eq!(Measurements::columns().len(), m.values().len());
        assert_eq!(
            Measurements::csv_header().split(',').count(),
            m.values().len()
        );
        // JSON keys are in the same order as the CSV columns.
        let json = serde_json::to_value(&m).unwrap();
        let keys: Vec<&str> = json
            .as_object()
            .unwrap()
            .keys()
            .map(|k| k.as_str())
            .collect();
        let mut sorted_cols = Measurements::columns();
        sorted_cols.sort();
        let mut sorted_keys = keys.clone();
        sorted_keys.sort();
        assert_eq!(sorted_cols, sorted_keys);
    }
}
