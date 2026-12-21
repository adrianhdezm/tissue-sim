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

/// Lattices of at least this many sites keep an occupancy bitmap (see [`State`]).
pub(crate) const OCCUPANCY_MIN_SITES: usize = 1 << 22;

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
    /// Poissonian kinetics (`None`: Metropolis).
    pub kinetics: Option<crate::kinetics::Kinetics>,
}

impl Parameters {
    /// The run's parameters, as configured.
    pub fn from_config(config: &crate::config::SimulationConfig) -> Self {
        Self {
            temperature: config.temperature,
            lambda_area: config.core_lambda_area(),
            contact: config.adhesion_matrix.table(),
            medium_nucleation_probability: config.medium_nucleation_probability,
            kinetics: config.kinetics.as_ref().map(|k| k.resolve(&config.types())),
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
    /// One bit per site, set where a cell (not the medium) sits; built on the first run
    /// of a lattice of at least [`OCCUPANCY_MIN_SITES`] sites. It fits in cache where the
    /// lattice does not, so an attempt between two medium sites ends without reading the
    /// lattice. It never changes an outcome or a random number.
    pub occupancy: Option<Vec<u64>>,
    /// The order of the current pass with `sweep: permutation` (`None`: targets drawn
    /// uniformly with replacement).
    pub sweep: Option<SweepOrder>,
}

/// The visiting order of a permutation sweep: every site once per pass, reshuffled
/// (Fisher–Yates, one bounded draw per site) when a pass ends.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct SweepOrder {
    pub order: Vec<u32>,
    /// Index of the next target in `order`; `order.len()` starts a new pass.
    pub next: usize,
}

impl SweepOrder {
    /// A sweep over `n` sites whose first attempt draws the first order.
    pub fn new(n: usize) -> Self {
        Self {
            order: (0..n as u32).collect(),
            next: n,
        }
    }

    #[inline]
    fn target(&mut self, rng: &mut SimRng) -> usize {
        if self.next == self.order.len() {
            for i in (1..self.order.len()).rev() {
                let j = uniform_below(rng, i as u32 + 1) as usize;
                self.order.swap(i, j);
            }
            self.next = 0;
        }
        let t = self.order[self.next];
        self.next += 1;
        t as usize
    }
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
    /// A constraint refused the copy: the target site lies outside the domain cells may
    /// occupy (morphogenesis), or the copy would change a frozen cell or a protected
    /// dendrite site.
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
        if let Some(bits) = &mut self.occupancy {
            let (word, bit) = (site / 64, 1u64 << (site % 64));
            if new.is_medium() {
                bits[word] &= !bit;
            } else {
                bits[word] |= bit;
            }
        }
    }

    /// The occupancy bitmap of the current lattice.
    pub fn occupancy_of(lattice: &Lattice) -> Vec<u64> {
        let mut bits = vec![0u64; lattice.len().div_ceil(64)];
        for (s, id) in lattice.sites().iter().enumerate() {
            if !id.is_medium() {
                bits[s / 64] |= 1 << (s % 64);
            }
        }
        bits
    }

    /// Writes `new` into `site` and updates every watcher as well (used outside the hot
    /// loop: steppables and tests).
    pub fn apply_copy_tracked(&mut self, site: usize, new: CellId) {
        if !self.trackers.is_empty() {
            let old = self.lattice.get(site);
            let mut buf = [0; MAX_NEIGHBORS];
            self.trackers.on_copy(
                &self.lattice,
                &self.cells,
                site,
                self.neighbors.of(site, &mut buf),
                old,
                new,
            );
        }
        self.apply_copy(site, new);
    }

    /// Whether a cell sits on `site` (requires the occupancy bitmap).
    #[inline(always)]
    fn occupied(&self, site: usize) -> bool {
        let bits = self.occupancy.as_ref().expect("occupancy bitmap");
        bits[site / 64] >> (site % 64) & 1 == 1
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
        if params.kinetics.is_some() {
            return match (&bonds, map.is_empty()) {
                (Bonds::Table(t), true) => {
                    self.run_poisson::<C, _, false>(t, &map, count, params, coupling, rng, attempts)
                }
                (Bonds::Table(t), false) => {
                    self.run_poisson::<C, _, true>(t, &map, count, params, coupling, rng, attempts)
                }
                (Bonds::Offsets(t), true) => {
                    self.run_poisson::<C, _, false>(t, &map, count, params, coupling, rng, attempts)
                }
                (Bonds::Offsets(t), false) => {
                    self.run_poisson::<C, _, true>(t, &map, count, params, coupling, rng, attempts)
                }
            };
        }
        if self.occupancy.is_some() || self.lattice.len() >= OCCUPANCY_MIN_SITES {
            if self.occupancy.is_none() {
                self.occupancy = Some(Self::occupancy_of(&self.lattice));
            }
            return match (&bonds, map.is_empty()) {
                (Bonds::Table(t), true) => self
                    .run_in::<C, _, false, true>(t, &map, count, params, coupling, rng, attempts),
                (Bonds::Table(t), false) => {
                    self.run_in::<C, _, true, true>(t, &map, count, params, coupling, rng, attempts)
                }
                (Bonds::Offsets(t), true) => self
                    .run_in::<C, _, false, true>(t, &map, count, params, coupling, rng, attempts),
                (Bonds::Offsets(t), false) => {
                    self.run_in::<C, _, true, true>(t, &map, count, params, coupling, rng, attempts)
                }
            };
        }
        match (&bonds, map.is_empty()) {
            (Bonds::Table(t), true) => {
                self.run_in::<C, _, false, false>(t, &map, count, params, coupling, rng, attempts)
            }
            (Bonds::Table(t), false) => {
                self.run_in::<C, _, true, false>(t, &map, count, params, coupling, rng, attempts)
            }
            (Bonds::Offsets(t), true) => {
                self.run_in::<C, _, false, false>(t, &map, count, params, coupling, rng, attempts)
            }
            (Bonds::Offsets(t), false) => {
                self.run_in::<C, _, true, false>(t, &map, count, params, coupling, rng, attempts)
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn run_in<C: Coupling, L: Lookup, const MAPPED: bool, const OCCUPANCY: bool>(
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
            last = self.attempt_in::<C, L, MAPPED, OCCUPANCY>(
                lookup, map, proposals, &mut buf, params, coupling, rng,
            );
            if last == AttemptOutcome::Accepted {
                accepted += 1;
            }
        }
        (accepted, last)
    }

    #[allow(clippy::too_many_arguments)]
    fn run_poisson<C: Coupling, L: Lookup, const MAPPED: bool>(
        &mut self,
        lookup: &L,
        map: &[u8],
        proposals: u32,
        params: &Parameters,
        coupling: &C,
        rng: &mut SimRng,
        attempts: u64,
    ) -> (u64, AttemptOutcome) {
        let kinetics = params.kinetics.as_ref().expect("kinetics");
        let mut buf = [0u32; MAX_NEIGHBORS];
        let mut accepted = 0;
        let mut last = AttemptOutcome::SameCell;
        for _ in 0..attempts {
            last = self.attempt_poisson::<C, L, MAPPED>(
                lookup, map, proposals, &mut buf, params, kinetics, coupling, rng,
            );
            if last == AttemptOutcome::Accepted {
                accepted += 1;
            }
        }
        (accepted, last)
    }

    /// One attempt of the Poissonian kinetics (see [`crate::kinetics`]): a uniformly drawn
    /// site attempts with probability α(τ)·Δt, then takes one of the distinct values of
    /// its proposal neighbours, or keeps its own, with the probabilities of eqs. 17–18.
    ///
    /// Random numbers: the target; one `u64` for the thinning unless α·Δt = 1; one `u64`
    /// for the choice when there is at least one candidate.
    #[inline(always)]
    #[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
    fn attempt_poisson<C: Coupling, L: Lookup, const MAPPED: bool>(
        &mut self,
        lookup: &L,
        map: &[u8],
        proposals: u32,
        buf: &mut [u32; MAX_NEIGHBORS],
        params: &Parameters,
        kinetics: &crate::kinetics::Kinetics,
        coupling: &C,
        rng: &mut SimRng,
    ) -> AttemptOutcome {
        let target = uniform_below(rng, self.lattice.len() as u32) as usize;
        let old = self.lattice.get(target);
        let t_old = self.cells.cell_type(old).index();
        let p = kinetics.attempt[t_old];
        if p < 1.0 && uniform_unit(rng) >= p {
            return AttemptOutcome::SameCell;
        }
        // Distinct candidate values among the proposal neighbours, with one source each.
        let mut values = [CellId::MEDIUM; MAX_NEIGHBORS];
        let mut sources = [0usize; MAX_NEIGHBORS];
        let mut n = 0;
        for d in 0..proposals as usize {
            let k = if MAPPED { map[d] as usize } else { d };
            let source = lookup.one(target, k);
            if source == NO_NEIGHBOR {
                continue;
            }
            let v = self.lattice.get(source as usize);
            if v == old || values[..n].contains(&v) {
                continue;
            }
            values[n] = v;
            sources[n] = source as usize;
            n += 1;
        }
        if n == 0 {
            return AttemptOutcome::SameCell;
        }
        let around = lookup.around(target, buf);
        let mut log_w = [f64::NEG_INFINITY; MAX_NEIGHBORS];
        let mut any = false;
        for m in 0..n {
            let new = values[m];
            if C::ACTIVE && !coupling.allows(self, target, old, new) {
                continue;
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
                delta += coupling.delta(self, target, sources[m], around, old, new);
                coupling.temperature(self, old, new, params.temperature)
            } else {
                params.temperature
            };
            let boltzmann = if temperature > 0.0 {
                -delta / temperature
            } else if delta < -ZERO_ENERGY_TOLERANCE {
                f64::INFINITY
            } else if delta > ZERO_ENERGY_TOLERANCE {
                f64::NEG_INFINITY
            } else {
                0.0
            };
            let t_new = self.cells.cell_type(new).index();
            log_w[m] =
                kinetics.log_rate[t_new] - kinetics.log_rate[t_old] + boltzmann + kinetics.phi;
            any = true;
        }
        if !any {
            return AttemptOutcome::OutsideDomain;
        }
        // Softmax over "keep" (log-weight 0) and the candidates, shifted by the maximum.
        let top = log_w[..n].iter().copied().fold(0.0f64, f64::max);
        let weight = |l: f64| {
            if top == f64::INFINITY {
                if l == f64::INFINITY { 1.0 } else { 0.0 }
            } else {
                libm::exp(l - top)
            }
        };
        let keep = weight(0.0);
        let mut total = keep;
        let mut w = [0.0f64; MAX_NEIGHBORS];
        for m in 0..n {
            w[m] = weight(log_w[m]);
            total += w[m];
        }
        let mut u = uniform_unit(rng) * total;
        if u < keep {
            return AttemptOutcome::Rejected;
        }
        u -= keep;
        let mut chosen = None;
        for m in 0..n {
            if w[m] > 0.0 {
                chosen = Some(m);
                if u < w[m] {
                    break;
                }
                u -= w[m];
            }
        }
        let Some(m) = chosen else {
            return AttemptOutcome::Rejected;
        };
        let new = values[m];
        if C::ACTIVE && !self.trackers.is_empty() {
            self.trackers
                .on_copy(&self.lattice, &self.cells, target, around, old, new);
        }
        self.apply_copy(target, new);
        AttemptOutcome::Accepted
    }

    /// One attempt (see the module documentation).
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn attempt_in<C: Coupling, L: Lookup, const MAPPED: bool, const OCCUPANCY: bool>(
        &mut self,
        lookup: &L,
        map: &[u8],
        proposals: u32,
        buf: &mut [u32; MAX_NEIGHBORS],
        params: &Parameters,
        coupling: &C,
        rng: &mut SimRng,
    ) -> AttemptOutcome {
        let target = match &mut self.sweep {
            None => uniform_below(rng, self.lattice.len() as u32) as usize,
            Some(sweep) => sweep.target(rng),
        };
        let nucleate = params.medium_nucleation_probability > 0.0
            && uniform_unit(rng) < params.medium_nucleation_probability;
        // A nucleated medium spin has no source site: the target stands in for it.
        let (new, source) = if nucleate {
            (CellId::MEDIUM, target)
        } else {
            let direction = uniform_below(rng, proposals) as usize;
            // Only the source neighbour is needed until the copy is known to change
            // something: most attempts inside a cell or the medium stop below.
            let k = if MAPPED {
                map[direction] as usize
            } else {
                direction
            };
            let source = lookup.one(target, k);
            if source == NO_NEIGHBOR {
                return AttemptOutcome::NoNeighbor;
            }
            if OCCUPANCY && !self.occupied(target) && !self.occupied(source as usize) {
                return AttemptOutcome::SameCell;
            }
            (self.lattice.get(source as usize), source as usize)
        };
        let old = self.lattice.get(target);
        if old == new {
            return AttemptOutcome::SameCell;
        }
        if C::ACTIVE && !coupling.allows(self, target, old, new) {
            return AttemptOutcome::OutsideDomain;
        }
        let around = lookup.around(target, buf);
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
                self.trackers
                    .on_copy(&self.lattice, &self.cells, target, around, old, new);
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
    /// Whether a copy of `new` into `site` (currently `old`) is allowed.
    fn allows(&self, state: &State, site: usize, old: CellId, new: CellId) -> bool;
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
    fn allows(&self, _: &State, _: usize, _: CellId, _: CellId) -> bool {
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
    fn permutation_sweep_visits_every_site_once_per_pass() {
        let mut rng = SimRng::seed_from_u64(3);
        let mut sweep = SweepOrder::new(97);
        let mut first = Vec::new();
        for pass in 0..4 {
            let mut seen = vec![0u32; 97];
            let mut order = Vec::new();
            for _ in 0..97 {
                let t = sweep.target(&mut rng);
                seen[t] += 1;
                order.push(t);
            }
            assert!(seen.iter().all(|&n| n == 1), "pass {pass}: {seen:?}");
            if pass == 0 {
                first = order;
            } else {
                assert_ne!(order, first, "pass {pass} repeats the first order");
            }
        }
    }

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
