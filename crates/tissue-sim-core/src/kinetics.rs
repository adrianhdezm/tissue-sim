//! Poissonian kinetics and proliferation (Belousov et al., *Phys. Rev. Lett.* **132**,
//! 248401 (2024)).
//!
//! # Poissonian kinetics
//!
//! With a `kinetics` block, every site attempts a change at a Poissonian *action rate*
//! α(τ) set by the type τ of the cell (or medium) that occupies it. When site i, of value
//! σ, attempts, its possible new values σ⁽ᵐ⁾ are the distinct values ≠ σ among its
//! proposal neighbours (the 6 face neighbours with `proposal_neighbor_order: 1`), and it
//! takes value σ⁽ᵐ⁾ with probability (eqs. 17–18 of the paper)
//!
//! ```text
//! p(σ → σ⁽ᵐ⁾) = w_m / (1 + Σ_n w_n),   w_m = α(σ⁽ᵐ⁾)/α(σ) · exp(−ΔH_m / T + φ)
//! ```
//!
//! and keeps its value with probability 1 / (1 + Σ_n w_n). φ is the *active exponent*
//! (eq. 20: the same for every non-trivial change); φ = 0 gives detailed balance between
//! two values. A candidate that a constraint (e.g. connectivity) refuses is not offered.
//!
//! **Time.** One MCS is a time step Δt (`time_step`) and holds one attempt per site:
//! the target is drawn uniformly, as in the Metropolis dynamics, and the attempt goes
//! ahead with probability α(τ)·Δt (thinning). Each site therefore attempts at rate α(τ),
//! exactly, as long as α·Δt ≤ 1; this is the uniformised continuous-time process, not a
//! τ-leap approximation.
//!
//! # Proliferation
//!
//! A `proliferation` block (needs `volume_constraint`) grows the target volume of each
//! cell of the listed types by `volume_rate` per MCS until the cell's actual volume
//! reaches its division volume, then cuts it by a plane (`division_method`). Each cell
//! draws its division volume when it is born (or at t = 0): the fixed `division_volume`,
//! or one of the `division_volumes` (the empirical distribution) uniformly at random. With
//! `continue_cycles`, a cell draws at t = 0 among the volumes above its own, so that a run
//! started from a grown aggregate does not divide its larger cells at once. Both halves
//! keep the mother's type and take half her target volume.

use serde::{Deserialize, Serialize};

use crate::cell::{CellId, CellType, CellTypes, Cells};
use crate::error::{Result, SimulationError};
use crate::lattice::Lattice;
use crate::morphogenesis::{Division, TypeValues};

/// The `kinetics` block: Poissonian action rates (see the module documentation).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct KineticsConfig {
    /// Physical time of one MCS (the unit of the action rates; e.g. minutes).
    pub time_step: f64,
    /// Action rate of medium sites.
    pub medium_action_rate: f64,
    /// Action rate of the sites of each cell type.
    pub action_rates: TypeValues,
    /// Active exponent φ added to the log-weight of every non-trivial change (0:
    /// detailed balance).
    #[serde(skip_serializing_if = "is_zero")]
    pub active_exponent: f64,
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

/// The kinetics resolved to type indices, for the attempt loop.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Kinetics {
    /// α·Δt by type (the probability that a drawn site attempts).
    pub attempt: [f64; CellType::MAX],
    /// ln α by type.
    pub log_rate: [f64; CellType::MAX],
    /// Active exponent φ.
    pub phi: f64,
}

impl KineticsConfig {
    pub(crate) fn resolve(&self, types: &CellTypes) -> Kinetics {
        let mut rates = self.action_rates.by_type(types);
        rates[CellType::Medium.index()] = self.medium_action_rate;
        Kinetics {
            attempt: rates.map(|a| a * self.time_step),
            log_rate: rates.map(f64::ln),
            phi: self.active_exponent,
        }
    }

    pub(crate) fn validate(&self, sim: &crate::config::SimulationConfig) -> Result<()> {
        let types = sim.types();
        if !(self.time_step.is_finite() && self.time_step > 0.0) {
            return Err(SimulationError::invalid(
                "kinetics.time_step",
                "must be a finite number > 0",
            ));
        }
        self.action_rates
            .validate("kinetics.action_rates", true, &types)?;
        if !self.active_exponent.is_finite() {
            return Err(SimulationError::invalid(
                "kinetics.active_exponent",
                "must be finite",
            ));
        }
        let mut rates = vec![("medium".to_string(), self.medium_action_rate)];
        for t in types.biological() {
            rates.push((
                types.name(t).to_string(),
                self.action_rates.get(types.name(t)),
            ));
        }
        for (name, a) in rates {
            if !(a.is_finite() && a > 0.0) {
                return Err(SimulationError::invalid(
                    "kinetics.action_rates",
                    format!("the action rate of `{name}` must be > 0"),
                ));
            }
            if a * self.time_step > 1.0 {
                return Err(SimulationError::invalid(
                    "kinetics.time_step",
                    format!("α·Δt must be at most 1 (`{name}`: {})", a * self.time_step),
                ));
            }
        }
        if sim.attempts_per_site_per_mcs != 1 {
            return Err(SimulationError::invalid(
                "attempts_per_site_per_mcs",
                "must be 1 with kinetics (one attempt per site per time step)",
            ));
        }
        if sim.sweep != crate::config::Sweep::Random {
            return Err(SimulationError::invalid(
                "sweep",
                "must be random with kinetics",
            ));
        }
        if sim.medium_nucleation_probability > 0.0 {
            return Err(SimulationError::invalid(
                "medium_nucleation_probability",
                "cannot be combined with kinetics",
            ));
        }
        Ok(())
    }
}

/// The `proliferation` block (see the module documentation).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ProliferationConfig {
    /// The growing and dividing types.
    pub types: Vec<String>,
    /// Growth of the target volume per MCS.
    pub volume_rate: f64,
    /// Division volume of every cell (used when `division_volumes` is empty).
    #[serde(skip_serializing_if = "is_zero")]
    pub division_volume: f64,
    /// Empirical division volumes: each cell draws one uniformly.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub division_volumes: Vec<f64>,
    /// At t = 0, set every cell's target volume to its actual volume (an aggregate grown
    /// by an earlier run keeps its cells' sizes) instead of its type's target.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub targets_from_volume: bool,
    /// At t = 0, draw each cell's division volume among the `division_volumes` above its
    /// actual volume (the largest if none is), so that the cell cycles of a grown
    /// aggregate go on. Without it every cell draws from the whole distribution, and a
    /// cell already larger than its draw divides at once.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub continue_cycles: bool,
    /// How a dividing cell is cut (`long_axis`: perpendicular to the longest axis of its
    /// gyration tensor).
    pub division_method: Division,
}

/// The proliferation block resolved to type indices.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Proliferation {
    pub types: [bool; CellType::MAX],
    pub volume_rate: f64,
    pub division_volume: f64,
    pub division_volumes: Vec<f64>,
    pub targets_from_volume: bool,
    pub continue_cycles: bool,
    pub method: Division,
}

impl ProliferationConfig {
    pub(crate) fn resolve(&self, types: &CellTypes) -> Proliferation {
        let mut mask = [false; CellType::MAX];
        for name in &self.types {
            mask[types.id(name).expect("validated type").index()] = true;
        }
        Proliferation {
            types: mask,
            volume_rate: self.volume_rate,
            division_volume: self.division_volume,
            division_volumes: self.division_volumes.clone(),
            targets_from_volume: self.targets_from_volume,
            continue_cycles: self.continue_cycles,
            method: self.division_method,
        }
    }

    pub(crate) fn validate(&self, sim: &crate::config::SimulationConfig) -> Result<()> {
        let types = sim.types();
        if self.types.is_empty() {
            return Err(SimulationError::invalid(
                "proliferation.types",
                "must list at least one type",
            ));
        }
        for name in &self.types {
            if types.id(name).is_none() {
                return Err(SimulationError::invalid(
                    "proliferation.types",
                    format!("`{name}` is not a cell type"),
                ));
            }
        }
        if !(self.volume_rate.is_finite() && self.volume_rate >= 0.0) {
            return Err(SimulationError::invalid(
                "proliferation.volume_rate",
                "must be a finite number ≥ 0",
            ));
        }
        let ok = |v: f64| v.is_finite() && v >= 2.0;
        if self.division_volumes.is_empty() {
            if !ok(self.division_volume) {
                return Err(SimulationError::invalid(
                    "proliferation.division_volume",
                    "must be at least 2 (or give division_volumes)",
                ));
            }
        } else if !self.division_volumes.iter().all(|&v| ok(v)) {
            return Err(SimulationError::invalid(
                "proliferation.division_volumes",
                "every volume must be at least 2",
            ));
        }
        if sim.volume_constraint.is_none() {
            return Err(SimulationError::invalid(
                "proliferation",
                "needs volume_constraint: cells grow their real target volume",
            ));
        }
        if sim
            .cell_behaviour
            .as_ref()
            .is_some_and(|b| !b.division.is_empty())
        {
            return Err(SimulationError::invalid(
                "proliferation",
                "cannot be combined with cell_behaviour.division",
            ));
        }
        Ok(())
    }
}

/// The sorting score of the paper: with r the distances of the cell centroids from
/// their common centre (the mean of the centroids of the cells of both types),
///
/// s = 1/(N_out N_in) Σ_i Σ_j sign(r_out,j − r_in,i),
///
/// 1 when every cell of the `outer` type lies farther out than every cell of the `inner`
/// type. `None` without cells of both types. Positions are unwrapped across periodic
/// edges by the lattice geometry's minimum image around each cell's first site.
pub fn sorting_score(
    lattice: &Lattice,
    cells: &Cells,
    inner: CellType,
    outer: CellType,
) -> Option<f64> {
    let shapes = cell_shapes(lattice, cells);
    let mut centres = Vec::new();
    for (id, s) in shapes.iter().enumerate() {
        if let Some(s) = s {
            let t = cells.cell_type(CellId::new(id as u32));
            if t == inner || t == outer {
                centres.push((t == outer, s.centre));
            }
        }
    }
    let n = centres.len() as f64;
    if n == 0.0 {
        return None;
    }
    let mut c = [0.0; 3];
    for (_, p) in &centres {
        for k in 0..3 {
            c[k] += p[k] / n;
        }
    }
    let r = |p: &[f64; 3]| {
        ((p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2)).sqrt()
    };
    let outs: Vec<f64> = centres.iter().filter(|e| e.0).map(|e| r(&e.1)).collect();
    let ins: Vec<f64> = centres.iter().filter(|e| !e.0).map(|e| r(&e.1)).collect();
    if outs.is_empty() || ins.is_empty() {
        return None;
    }
    let mut sum = 0.0;
    for &o in &outs {
        for &i in &ins {
            sum += if o > i {
                1.0
            } else if o < i {
                -1.0
            } else {
                0.0
            };
        }
    }
    Some(sum / (outs.len() * ins.len()) as f64)
}

/// Centre and gyration tensor of one cell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellShape {
    /// Volume (sites).
    pub volume: u32,
    /// Centre of mass (lattice units; may lie outside the lattice across a periodic edge).
    pub centre: [f64; 3],
    /// Eigenvalues of the gyration tensor, largest first.
    pub gyration: [f64; 3],
}

impl CellShape {
    /// √(λ_min/λ_max): the ratio of the shortest to the longest axis (1 for a sphere).
    pub fn aspect_ratio(&self) -> f64 {
        let [a, _, c] = self.gyration;
        if a > 0.0 {
            (c / a).max(0.0).sqrt()
        } else {
            1.0
        }
    }

    /// √(λ_mid/λ_max).
    pub fn aspect_ratio_mid(&self) -> f64 {
        let [a, b, _] = self.gyration;
        if a > 0.0 {
            (b / a).max(0.0).sqrt()
        } else {
            1.0
        }
    }
}

/// Centre and gyration tensor of every cell, by id (`None` for the medium and cells with
/// no site). Periodic edges are unwrapped around each cell's first site.
pub fn cell_shapes(lattice: &Lattice, cells: &Cells) -> Vec<Option<CellShape>> {
    let n = cells.len();
    let (w, h, d) = (
        lattice.width() as i64,
        lattice.height() as i64,
        lattice.depth() as i64,
    );
    let mut anchor: Vec<Option<[i64; 3]>> = vec![None; n];
    let mut sum = vec![[0.0f64; 3]; n];
    let mut sq = vec![[0.0f64; 6]; n];
    let mut count = vec![0u32; n];
    let unwrap = |x: i64, a: i64, len: i64| {
        let mut dx = x - a;
        if dx > len / 2 {
            dx -= len;
        } else if dx < -len / 2 {
            dx += len;
        }
        a + dx
    };
    for (s, id) in lattice.sites().iter().enumerate() {
        if id.is_medium() {
            continue;
        }
        let k = id.index();
        let s = s as i64;
        let (x, y, z) = (s % w, (s / w) % h, s / (w * h));
        let a = *anchor[k].get_or_insert([x, y, z]);
        let p = [
            unwrap(x, a[0], w) as f64,
            unwrap(y, a[1], h) as f64,
            unwrap(z, a[2], d) as f64,
        ];
        count[k] += 1;
        for j in 0..3 {
            sum[k][j] += p[j];
        }
        let q = &mut sq[k];
        q[0] += p[0] * p[0];
        q[1] += p[1] * p[1];
        q[2] += p[2] * p[2];
        q[3] += p[0] * p[1];
        q[4] += p[0] * p[2];
        q[5] += p[1] * p[2];
    }
    (0..n)
        .map(|k| {
            if count[k] == 0 {
                return None;
            }
            let v = count[k] as f64;
            let c = sum[k].map(|x| x / v);
            let q = sq[k];
            let m = [
                [
                    q[0] / v - c[0] * c[0],
                    q[3] / v - c[0] * c[1],
                    q[4] / v - c[0] * c[2],
                ],
                [
                    q[3] / v - c[0] * c[1],
                    q[1] / v - c[1] * c[1],
                    q[5] / v - c[1] * c[2],
                ],
                [
                    q[4] / v - c[0] * c[2],
                    q[5] / v - c[1] * c[2],
                    q[2] / v - c[2] * c[2],
                ],
            ];
            let mut e = symmetric_eigenvalues(m);
            e.sort_by(|a, b| b.total_cmp(a));
            Some(CellShape {
                volume: count[k],
                centre: c,
                gyration: e,
            })
        })
        .collect()
}

/// Eigenvalues of a symmetric 3 × 3 matrix (closed form, Smith 1961).
fn symmetric_eigenvalues(a: [[f64; 3]; 3]) -> [f64; 3] {
    let p1 = a[0][1].powi(2) + a[0][2].powi(2) + a[1][2].powi(2);
    if p1 == 0.0 {
        return [a[0][0], a[1][1], a[2][2]];
    }
    let q = (a[0][0] + a[1][1] + a[2][2]) / 3.0;
    let p2 = (a[0][0] - q).powi(2) + (a[1][1] - q).powi(2) + (a[2][2] - q).powi(2) + 2.0 * p1;
    let p = (p2 / 6.0).sqrt();
    let b = |i: usize, j: usize| (a[i][j] - if i == j { q } else { 0.0 }) / p;
    let det = b(0, 0) * (b(1, 1) * b(2, 2) - b(1, 2) * b(2, 1))
        - b(0, 1) * (b(1, 0) * b(2, 2) - b(1, 2) * b(2, 0))
        + b(0, 2) * (b(1, 0) * b(2, 1) - b(1, 1) * b(2, 0));
    let r = (det / 2.0).clamp(-1.0, 1.0);
    let phi = r.acos() / 3.0;
    let e1 = q + 2.0 * p * phi.cos();
    let e3 = q + 2.0 * p * (phi + 2.0 * std::f64::consts::PI / 3.0).cos();
    [e1, 3.0 * q - e1 - e3, e3]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::SimulationConfig;
    use crate::simulation::Simulation;

    /// One cell in the medium: every site has at most two values around it, so the
    /// kinetics obeys detailed balance whatever the action rates.
    #[allow(clippy::field_reassign_with_default)]
    fn one_cell(kinetics: Option<(f64, f64)>) -> SimulationConfig {
        let mut c = SimulationConfig::default();
        c.width = 14;
        c.height = 14;
        c.seed = 5;
        c.temperature = 6.0;
        c.lambda_area = 1.0;
        c.target_cell_area = 30;
        c.initialization.cell_count = 1;
        c.initialization.dark_fraction = 1.0;
        c.initialization.equilibration_mcs = 0;
        if let Some((medium, cell)) = kinetics {
            c.attempts_per_site_per_mcs = 1;
            c.kinetics = Some(KineticsConfig {
                time_step: 0.5,
                medium_action_rate: medium,
                action_rates: TypeValues::from_pairs([("dark", cell), ("light", cell)]),
                active_exponent: 0.0,
            });
        }
        c
    }

    /// Mean and standard error (batch means) of the energy over a long run.
    fn mean_energy(config: SimulationConfig, mcs_per_sample: u64) -> (f64, f64) {
        let mut sim = Simulation::new(config).unwrap();
        sim.run(200 * mcs_per_sample);
        let batches: Vec<f64> = (0..40)
            .map(|_| {
                (0..50)
                    .map(|_| {
                        sim.run(mcs_per_sample);
                        sim.energy().total()
                    })
                    .sum::<f64>()
                    / 50.0
            })
            .collect();
        let m = batches.iter().sum::<f64>() / 40.0;
        let v = batches.iter().map(|b| (b - m).powi(2)).sum::<f64>() / 39.0;
        (m, (v / 40.0).sqrt())
    }

    #[test]
    fn action_rates_do_not_change_the_equilibrium() {
        // The stationary distribution is exp(−H/T) for any action rates. (The Metropolis
        // dynamics, whose proposals weigh each value by its count among the neighbours,
        // is not compared: its proposals are not symmetric between the two values.)
        let (m0, e0) = mean_energy(one_cell(Some((1.0, 1.0))), 20);
        for rates in [(0.4, 2.0), (2.0, 0.4)] {
            let (m, e) = mean_energy(one_cell(Some(rates)), 30);
            let z = (m - m0) / (e * e + e0 * e0).sqrt();
            assert!(z.abs() < 4.0, "rates {rates:?}: {m} ± {e} vs {m0} ± {e0}");
        }
    }

    #[test]
    fn larger_action_rates_relax_faster() {
        // The same square cell: copies happen in proportion to the action rates.
        let mut slow = Simulation::new(one_cell(Some((0.1, 0.1)))).unwrap();
        let mut fast = Simulation::new(one_cell(Some((1.9, 1.9)))).unwrap();
        assert_eq!(slow.energy().total(), fast.energy().total());
        slow.run(4);
        fast.run(4);
        assert!(
            fast.accepted() > 5 * slow.accepted(),
            "{} vs {}",
            fast.accepted(),
            slow.accepted()
        );
    }

    #[test]
    fn eigenvalues_of_a_known_matrix() {
        let mut e = symmetric_eigenvalues([[2.0, 1.0, 0.0], [1.0, 2.0, 0.0], [0.0, 0.0, 5.0]]);
        e.sort_by(|a, b| b.total_cmp(a));
        for (x, y) in e.iter().zip([5.0, 3.0, 1.0]) {
            assert!((x - y).abs() < 1e-12, "{e:?}");
        }
    }
}
