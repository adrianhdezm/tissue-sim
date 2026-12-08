//! Metropolis copy-attempt dynamics and the random-number conventions behind it.
//!
//! # One attempt
//!
//! 1. Draw a target site `s` uniformly from all lattice sites.
//! 2. Draw a direction `d` uniformly from the proposal offsets (by default the bond
//!    offsets); the source site is `s + d` (uniform proposal over neighbour directions;
//!    Graner & Glazier only state that a site may flip "only to a spin belonging to one
//!    of its neighbors").
//!    With a medium-nucleation probability p > 0, a uniform draw first decides whether
//!    the attempt proposes the medium spin instead (probability p; nucleation of
//!    medium-filled vacancies, Glazier & Graner 1993, Sec. II A 2); otherwise the
//!    direction is drawn as above.
//! 3. If the source does not exist (non-periodic edge) or carries the same spin, the
//!    attempt is a null move.
//! 4. Otherwise compute ΔH = ΔH_adhesion + ΔH_area locally and accept with the
//!    probability below; if accepted, copy the source spin into `s` and update the two
//!    affected cell areas.
//!
//! Every attempt — including null moves — counts towards Monte Carlo time.
//!
//! # Acceptance (k_B = 1)
//!
//! * `T > 0`: P = 1 if ΔH ≤ 0, else exp(−ΔH / T).
//! * `T = 0`: P = 1 if ΔH < 0, ½ if ΔH = 0, 0 if ΔH > 0.
//!
//! At T = 0, |ΔH| ≤ [`ZERO_ENERGY_TOLERANCE`] counts as ΔH = 0, so that non-integer
//! energies that cancel only up to rounding still receive the T = 0 probability ½.
//!
//! # Random-number consumption (reproducibility contract)
//!
//! The generator is ChaCha8 (`rand_chacha`), seeded with `SeedableRng::seed_from_u64`.
//! Each attempt draws, in order: one `u32` stream value (or more, on Lemire rejection)
//! for the target site; only if the medium-nucleation probability is positive, one `u64`
//! to decide nucleation; unless nucleating, one `u32` (or more) for the direction; and —
//! only if 0 < P < 1 — one `u64` for the acceptance test. All arithmetic is integer
//! except the acceptance test, whose `exp` comes from the pure-Rust `libm` crate so
//! native and WebAssembly builds evaluate it identically.

use rand_chacha::ChaCha8Rng;
use rand_chacha::rand_core::Rng;

use crate::cell::{CellId, Cells};
use crate::hamiltonian::{ContactTable, adhesion_delta_over, area_delta};
use crate::lattice::Lattice;
use crate::model::watchers::{CellWatcher, Trackers};
use crate::neighborhood::{Bonds, Lookup, MAX_NEIGHBORS, NO_NEIGHBOR, Neighbors};

/// Random-number generator used by every simulation.
pub type SimRng = ChaCha8Rng;

/// |ΔH| at or below this value is treated as zero by the T = 0 rule.
pub const ZERO_ENERGY_TOLERANCE: f64 = 1e-9;

/// Uniform integer in `0..n` (Lemire's nearly-divisionless method; exact, no bias).
#[inline]
pub fn uniform_below(rng: &mut impl Rng, n: u32) -> u32 {
    debug_assert!(n > 0);
    let mut product = rng.next_u32() as u64 * n as u64;
    let mut low = product as u32;
    if low < n {
        let threshold = n.wrapping_neg() % n;
        while low < threshold {
            product = rng.next_u32() as u64 * n as u64;
            low = product as u32;
        }
    }
    (product >> 32) as u32
}

/// Uniform `f64` in `[0, 1)` with 53 random bits.
#[inline]
pub fn uniform_unit(rng: &mut impl Rng) -> f64 {
    (rng.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
}

/// Acceptance probability of a move with energy change `delta` at `temperature`.
#[inline]
pub fn acceptance_probability(delta: f64, temperature: f64) -> f64 {
    if temperature > 0.0 {
        if delta <= 0.0 {
            1.0
        } else {
            libm::exp(-delta / temperature)
        }
    } else if delta < -ZERO_ENERGY_TOLERANCE {
        1.0
    } else if delta > ZERO_ENERGY_TOLERANCE {
        0.0
    } else {
        0.5
    }
}

/// Draws the acceptance decision. Consumes a random number only when 0 < P < 1.
#[inline]
pub fn accept(delta: f64, temperature: f64, rng: &mut impl Rng) -> bool {
    let p = acceptance_probability(delta, temperature);
    if p >= 1.0 {
        true
    } else if p <= 0.0 {
        false
    } else {
        uniform_unit(rng) < p
    }
}

/// Physical parameters that may change during a run.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Parameters {
    pub temperature: f64,
    pub lambda_area: f64,
    pub contact: ContactTable,
    pub medium_nucleation_probability: f64,
}

impl Parameters {
    /// The run's parameters, as configured.
    pub fn from_config(config: &crate::config::SimulationConfig) -> Self {
        Self {
            temperature: config.temperature,
            lambda_area: config.core_lambda_area(),
            contact: config.adhesion_matrix.table(),
            medium_nucleation_probability: config.medium_nucleation_probability,
        }
    }
}

/// Lattice, cell metadata, neighbour table and cell watchers: everything the dynamics
/// mutates or reads.
#[derive(Clone, Debug)]
pub(crate) struct State {
    pub lattice: Lattice,
    pub cells: Cells,
    pub neighbors: Neighbors,
    /// Per-cell quantities beyond the area, kept up to date by every accepted copy (empty
    /// unless an extension needs them).
    pub trackers: Trackers,
}

/// Result of one copy attempt.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AttemptOutcome {
    /// Proposed source lies outside a non-periodic lattice.
    NoNeighbor,
    /// Source and target already belong to the same cell.
    SameCell,
    /// Move evaluated and rejected.
    Rejected,
    /// Move evaluated and accepted.
    Accepted,
    /// The target site lies outside the domain cells may occupy (morphogenesis domain).
    OutsideDomain,
}

impl State {
    /// Total local energy change of copying `new` into `site` (currently `old`).
    #[inline]
    pub fn delta_energy(&self, params: &Parameters, site: usize, old: CellId, new: CellId) -> f64 {
        let mut buf = [0; MAX_NEIGHBORS];
        adhesion_delta_over(
            &self.lattice,
            &self.cells,
            self.neighbors.of(site, &mut buf),
            &params.contact,
            old,
            new,
        ) + area_delta(&self.cells, params.lambda_area, old, new)
    }

    /// Writes `new` into `site`, keeping areas consistent.
    #[inline]
    pub fn apply_copy(&mut self, site: usize, new: CellId) {
        let old = self.lattice.get(site);
        self.lattice.set(site, new);
        self.cells.transfer_site(old, new);
    }

    /// Writes `new` into `site` and updates every watcher as well (used outside the hot
    /// loop: steppables and tests).
    pub fn apply_copy_tracked(&mut self, site: usize, new: CellId) {
        if !self.trackers.is_empty() {
            let old = self.lattice.get(site);
            let mut buf = [0; MAX_NEIGHBORS];
            self.trackers
                .on_copy(&self.lattice, self.neighbors.of(site, &mut buf), old, new);
        }
        self.apply_copy(site, new);
    }

    /// One Metropolis copy attempt.
    #[inline]
    pub fn attempt(&mut self, params: &Parameters, rng: &mut SimRng) -> AttemptOutcome {
        self.attempt_with(params, &Uncoupled, rng)
    }

    /// One Metropolis copy attempt with an extra coupling (domain restriction and a
    /// potential-energy term). With [`Uncoupled`] this compiles to exactly the plain
    /// attempt: the same arithmetic and the same random numbers.
    pub fn attempt_with<C: Coupling>(
        &mut self,
        params: &Parameters,
        coupling: &C,
        rng: &mut SimRng,
    ) -> AttemptOutcome {
        self.dispatch(params, coupling, rng, 1).1
    }

    /// Runs `attempts` attempts and returns how many were accepted.
    pub fn run(&mut self, params: &Parameters, rng: &mut SimRng, attempts: u64) -> u64 {
        self.run_with(params, &Uncoupled, rng, attempts)
    }

    /// [`State::run`] with a coupling.
    pub fn run_with<C: Coupling>(
        &mut self,
        params: &Parameters,
        coupling: &C,
        rng: &mut SimRng,
        attempts: u64,
    ) -> u64 {
        self.dispatch(params, coupling, rng, attempts).0
    }

    /// Runs `attempts` attempts with the loop compiled for this state's lookup strategy
    /// and proposal map; returns the accepted count and the last outcome.
    fn dispatch<C: Coupling>(
        &mut self,
        params: &Parameters,
        coupling: &C,
        rng: &mut SimRng,
        attempts: u64,
    ) -> (u64, AttemptOutcome) {
        // The lookup is immutable and shared: cloning it clones `Arc`s, once per call.
        let bonds = self.neighbors.bonds().clone();
        let map = self.neighbors.proposal_map().clone();
        let count = self.neighbors.proposal_count() as u32;
        match (&bonds, map.is_empty()) {
            (Bonds::Table(t), true) => {
                self.run_in::<C, _, false>(t, &map, count, params, coupling, rng, attempts)
            }
            (Bonds::Table(t), false) => {
                self.run_in::<C, _, true>(t, &map, count, params, coupling, rng, attempts)
            }
            (Bonds::Offsets(t), true) => {
                self.run_in::<C, _, false>(t, &map, count, params, coupling, rng, attempts)
            }
            (Bonds::Offsets(t), false) => {
                self.run_in::<C, _, true>(t, &map, count, params, coupling, rng, attempts)
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn run_in<C: Coupling, L: Lookup, const MAPPED: bool>(
        &mut self,
        lookup: &L,
        map: &[u8],
        proposals: u32,
        params: &Parameters,
        coupling: &C,
        rng: &mut SimRng,
        attempts: u64,
    ) -> (u64, AttemptOutcome) {
        let mut buf = [0u32; MAX_NEIGHBORS];
        let mut accepted = 0;
        let mut last = AttemptOutcome::SameCell;
        for _ in 0..attempts {
            last = self.attempt_in::<C, L, MAPPED>(
                lookup, map, proposals, &mut buf, params, coupling, rng,
            );
            if last == AttemptOutcome::Accepted {
                accepted += 1;
            }
        }
        (accepted, last)
    }

    /// One attempt (see the module documentation).
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn attempt_in<C: Coupling, L: Lookup, const MAPPED: bool>(
        &mut self,
        lookup: &L,
        map: &[u8],
        proposals: u32,
        buf: &mut [u32; MAX_NEIGHBORS],
        params: &Parameters,
        coupling: &C,
        rng: &mut SimRng,
    ) -> AttemptOutcome {
        let target = uniform_below(rng, self.lattice.len() as u32) as usize;
        let around = lookup.around(target, buf);
        let nucleate = params.medium_nucleation_probability > 0.0
            && uniform_unit(rng) < params.medium_nucleation_probability;
        // A nucleated medium spin has no source site: the target stands in for it.
        let (new, source) = if nucleate {
            (CellId::MEDIUM, target)
        } else {
            let direction = uniform_below(rng, proposals) as usize;
            let source = if MAPPED {
                around[map[direction] as usize]
            } else {
                around[direction]
            };
            if source == NO_NEIGHBOR {
                return AttemptOutcome::NoNeighbor;
            }
            (self.lattice.get(source as usize), source as usize)
        };
        let old = self.lattice.get(target);
        if old == new {
            return AttemptOutcome::SameCell;
        }
        if C::ACTIVE && !coupling.allows(target) {
            return AttemptOutcome::OutsideDomain;
        }
        let mut delta = adhesion_delta_over(
            &self.lattice,
            &self.cells,
            around,
            &params.contact,
            old,
            new,
        ) + area_delta(&self.cells, params.lambda_area, old, new);
        let temperature = if C::ACTIVE {
            delta += coupling.delta(self, target, source, around, old, new);
            coupling.temperature(self, old, new, params.temperature)
        } else {
            params.temperature
        };
        if accept(delta, temperature, rng) {
            if C::ACTIVE && !self.trackers.is_empty() {
                self.trackers.on_copy(&self.lattice, around, old, new);
            }
            self.apply_copy(target, new);
            AttemptOutcome::Accepted
        } else {
            AttemptOutcome::Rejected
        }
    }
}

/// Extra parts that couple the copy dynamics to a model (see the `model` module):
/// constraints on the sites a copy may write, and energy terms beyond the core
/// Hamiltonian.
pub(crate) trait Coupling {
    /// Whether the coupling does anything; `false` removes it at compile time.
    const ACTIVE: bool;
    /// Whether a copy into `site` is allowed.
    fn allows(&self, site: usize) -> bool;
    /// Energy change, beyond the core Hamiltonian, of copying `new` from `source` into
    /// `site` (currently `old`); `around` are the bond neighbours of `site`. `source` is
    /// `site` itself when the medium spin is nucleated.
    fn delta(
        &self,
        state: &State,
        site: usize,
        source: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) -> f64;
    /// Temperature of a copy of `new` into a site of `old`; `base` is the run's
    /// temperature.
    fn temperature(&self, state: &State, old: CellId, new: CellId, base: f64) -> f64;
}

/// No coupling: the plain Cellular Potts dynamics.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Uncoupled;

impl Coupling for Uncoupled {
    const ACTIVE: bool = false;
    #[inline(always)]
    fn allows(&self, _site: usize) -> bool {
        true
    }
    #[inline(always)]
    fn delta(&self, _: &State, _: usize, _: usize, _: &[u32], _: CellId, _: CellId) -> f64 {
        0.0
    }
    #[inline(always)]
    fn temperature(&self, _: &State, _: CellId, _: CellId, base: f64) -> f64 {
        base
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand_chacha::rand_core::SeedableRng;

    #[test]
    fn positive_temperature_rule() {
        assert_eq!(acceptance_probability(-3.0, 10.0), 1.0);
        assert_eq!(acceptance_probability(0.0, 10.0), 1.0);
        let p = acceptance_probability(5.0, 10.0);
        assert!((p - (-0.5f64).exp()).abs() < 1e-15);
        assert_eq!(acceptance_probability(1e6, 1.0), 0.0);
    }

    #[test]
    fn zero_temperature_rule_gives_one_half_at_zero() {
        assert_eq!(acceptance_probability(-1.0, 0.0), 1.0);
        assert_eq!(acceptance_probability(0.0, 0.0), 0.5);
        assert_eq!(acceptance_probability(1e-12, 0.0), 0.5);
        assert_eq!(acceptance_probability(1.0, 0.0), 0.0);
    }

    #[test]
    fn zero_temperature_neutral_moves_accepted_half_the_time() {
        let mut rng = SimRng::seed_from_u64(7);
        let n = 200_000;
        let hits = (0..n).filter(|_| accept(0.0, 0.0, &mut rng)).count();
        let frac = hits as f64 / n as f64;
        // σ = sqrt(0.25 / n) ≈ 0.0011; allow 5σ.
        assert!((frac - 0.5).abs() < 0.006, "{frac}");
    }

    #[test]
    fn metropolis_frequency_matches_boltzmann_factor() {
        let mut rng = SimRng::seed_from_u64(11);
        let n = 400_000;
        let hits = (0..n).filter(|_| accept(10.0, 10.0, &mut rng)).count();
        let frac = hits as f64 / n as f64;
        let expected = (-1.0f64).exp();
        let sigma = (expected * (1.0 - expected) / n as f64).sqrt();
        assert!(
            (frac - expected).abs() < 5.0 * sigma,
            "{frac} vs {expected}"
        );
    }

    #[test]
    fn certain_outcomes_consume_no_randomness() {
        let mut a = SimRng::seed_from_u64(3);
        let b = a.clone();
        assert!(accept(-1.0, 10.0, &mut a));
        assert!(!accept(1.0, 0.0, &mut a));
        assert_eq!(a, b);
    }

    #[test]
    fn uniform_below_is_in_range_and_unbiased() {
        let mut rng = SimRng::seed_from_u64(5);
        let n = 7u32;
        let mut counts = [0u32; 7];
        let draws = 140_000;
        for _ in 0..draws {
            let v = uniform_below(&mut rng, n);
            counts[v as usize] += 1;
        }
        let expected = draws as f64 / n as f64;
        for c in counts {
            assert!(
                (c as f64 - expected).abs() < 5.0 * expected.sqrt(),
                "{counts:?}"
            );
        }
        assert_eq!(uniform_below(&mut rng, 1), 0);
    }

    #[test]
    fn uniform_unit_in_half_open_interval() {
        let mut rng = SimRng::seed_from_u64(9);
        for _ in 0..10_000 {
            let u = uniform_unit(&mut rng);
            assert!((0.0..1.0).contains(&u));
        }
    }
}
