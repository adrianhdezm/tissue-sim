//! The public simulation object.
//!
//! # Time
//!
//! * **attempts** — copy attempts since t = 0 (including null moves);
//! * **accepted** — attempts that changed the lattice;
//! * **MCS** — `attempts / attempts_per_mcs`, with
//!   `attempts_per_mcs = attempts_per_site_per_mcs × width × height` (16 × sites by default).
//!
//! Wall-clock time and rendering frames are the caller's concern and never enter the
//! dynamics.

use rand_chacha::rand_core::SeedableRng;

use crate::cell::{CellId, CellType, Cells};
use crate::config::{CellTyping, SimulationConfig, validate_lambda, validate_temperature};
use crate::error::Result;
use crate::hamiltonian::{EnergyBreakdown, total_energy};
use crate::initialization::{Initializer, assign_types, assign_types_by_position};
use crate::lattice::Lattice;
use crate::measurements::Measurements;
use crate::model::Model;
use crate::model::watchers::Trackers;
use crate::monte_carlo::{AttemptOutcome, Coupling, Parameters, SimRng, State};
use crate::morphogenesis::MorphogenesisMeasurements;
use crate::snapshot::SimulationSnapshot;

/// A Cellular Potts simulation. Fields are private so the lattice can only change through
/// the Monte Carlo dynamics, which keep cell areas and counters consistent.
#[derive(Clone, Debug)]
pub struct Simulation {
    config: SimulationConfig,
    state: State,
    params: Parameters,
    rng: SimRng,
    attempts: u64,
    accepted: u64,
    attempts_per_mcs: u64,
    equilibration_attempts: u64,
    annealing_mcs: u32,
    /// Extensions (energy terms, constraints, watchers, steppables); `None` for the plain
    /// Cellular Potts model.
    model: Option<Box<Model>>,
    /// Whether biology steps run at MCS boundaries (from t = 0 on, never while
    /// equilibrating or annealing).
    biology: bool,
}

impl Simulation {
    /// Builds the reference initial condition (tiling, homotypic equilibration, random
    /// typing) and returns a simulation at t = 0. This runs the full equilibration
    /// synchronously; use [`Initializer`] to spread it over several calls.
    pub fn new(config: SimulationConfig) -> Result<Self> {
        Ok(Initializer::new(config)?.finish())
    }

    pub(crate) fn from_parts(config: SimulationConfig, mut state: State, rng: SimRng) -> Self {
        let params = Parameters::from_config(&config);
        if config.sweep == crate::config::Sweep::Permutation {
            state.sweep = Some(crate::monte_carlo::SweepOrder::new(state.lattice.len()));
        }
        let mut model = Model::new(&config, &state.cells).map(Box::new);
        if let Some(model) = &mut model {
            model.install_trackers(&mut state);
        }
        Self {
            model,
            biology: false,
            attempts_per_mcs: config.attempts_per_mcs(),
            config,
            state,
            params,
            rng,
            attempts: 0,
            accepted: 0,
            equilibration_attempts: 0,
            annealing_mcs: 0,
        }
    }

    /// The random stream, the counters and the model, for [`Simulation::checkpoint`].
    pub(crate) fn checkpoint_parts(&self) -> (&SimRng, [u64; 5], Option<(&Model, &Trackers)>) {
        let counters = [
            self.attempts,
            self.accepted,
            self.equilibration_attempts,
            self.annealing_mcs as u64,
            self.biology as u64,
        ];
        (
            &self.rng,
            counters,
            self.model.as_deref().map(|m| (m, &self.state.trackers)),
        )
    }

    /// Restores what [`Simulation::checkpoint_parts`] gave.
    pub(crate) fn restore_parts(
        &mut self,
        counters: [u64; 5],
        model: impl FnOnce(&mut Model) -> Result<()>,
    ) -> Result<()> {
        self.attempts = counters[0];
        self.accepted = counters[1];
        self.equilibration_attempts = counters[2];
        self.annealing_mcs = counters[3] as u32;
        self.biology = counters[4] == 1;
        if let Some(m) = &mut self.model {
            model(m)?;
            // The per-cell watchers follow the restored cell list.
            m.install_trackers(&mut self.state);
        }
        Ok(())
    }

    /// Starts equilibration: uses the equilibration overrides of the initial condition,
    /// if any, in place of the run's temperature, λ and contact energies. Medium
    /// nucleation is a property of the run only: the initial aggregate never nucleates.
    pub(crate) fn begin_equilibration(&mut self) {
        self.params.medium_nucleation_probability = 0.0;
        let init = &self.config.initialization;
        if let Some(t) = init.equilibration_temperature {
            self.params.temperature = t;
        }
        if let Some(l) = init.equilibration_lambda_area
            && self.config.volume_constraint.is_none()
        {
            self.params.lambda_area = l;
        }
        if let Some(m) = &init.equilibration_adhesion_matrix {
            self.params.contact = m.table();
        }
    }

    /// Ends equilibration: restores the run's parameters, assigns cell types and their
    /// target areas, and restarts the clock.
    pub(crate) fn begin_sorting(&mut self) {
        self.params = Parameters::from_config(&self.config);
        let init = &self.config.initialization;
        let from_file = init.is_given();
        match init.typing {
            _ if from_file => {}
            CellTyping::Random => {
                let fractions = self.config.type_fraction_list();
                assign_types(&mut self.state.cells, &fractions, &mut self.rng)
            }
            CellTyping::ByPosition => assign_types_by_position(
                &mut self.state.cells,
                &self.state.lattice,
                init.dark_fraction,
                init.light_side,
            ),
        }
        let areas = self.config.target_areas();
        self.state.cells.set_target_areas(&areas);
        self.equilibration_attempts = self.attempts;
        self.attempts = 0;
        self.accepted = 0;
        if let Some(model) = &mut self.model {
            model.begin(&mut self.state, &mut self.rng);
            self.biology = true;
        }
    }

    /// Replaces this simulation with a freshly initialised one. On error the current
    /// state is left untouched.
    pub fn reset(&mut self, config: SimulationConfig) -> Result<()> {
        *self = Self::new(config)?;
        Ok(())
    }

    /// One copy attempt.
    pub fn attempt_update(&mut self) -> AttemptOutcome {
        let outcome = match &self.model {
            None => self.state.attempt(&self.params, &mut self.rng),
            Some(model) => self
                .state
                .attempt_with(&self.params, &model.coupling(), &mut self.rng),
        };
        self.attempts += 1;
        if outcome == AttemptOutcome::Accepted {
            self.accepted += 1;
        }
        self.after_attempts();
        outcome
    }

    /// Runs `attempts` copy attempts. With a model, its steppables run each time the
    /// clock completes a whole MCS, so the trajectory does not depend on how a run is
    /// split into calls.
    pub fn run_attempts(&mut self, attempts: u64) {
        if self.model.is_none() {
            self.accepted += self.state.run(&self.params, &mut self.rng, attempts);
            self.attempts += attempts;
            return;
        }
        let mut remaining = attempts;
        while remaining > 0 {
            let chunk = if self.biology {
                let into = self.attempts % self.attempts_per_mcs;
                (self.attempts_per_mcs - into).min(remaining)
            } else {
                remaining
            };
            let Self {
                state,
                params,
                rng,
                model,
                ..
            } = self;
            let coupling = model.as_deref().expect("model").coupling();
            self.accepted += state.run_with(params, &coupling, rng, chunk);
            self.attempts += chunk;
            remaining -= chunk;
            self.after_attempts();
        }
    }

    /// Runs the model's steppables if the clock just completed an MCS.
    fn after_attempts(&mut self) {
        if self.biology && self.attempts % self.attempts_per_mcs == 0 {
            let model = self.model.as_deref_mut().expect("biology implies a model");
            model.step(&mut self.state, &mut self.rng);
        }
    }

    /// Runs exactly one MCS worth of attempts.
    pub fn step(&mut self) {
        self.run_attempts(self.attempts_per_mcs);
    }

    /// Runs `mcs` MCS worth of attempts.
    pub fn run(&mut self, mcs: u64) {
        self.run_attempts(mcs * self.attempts_per_mcs);
    }

    /// Advances until the attempt counter reaches `mcs × attempts_per_mcs` (no-op if
    /// already past). Keeps MCS boundaries exact after fractional `run_attempts` calls.
    pub fn run_until_mcs(&mut self, mcs: u64) {
        let target = mcs * self.attempts_per_mcs;
        if target > self.attempts {
            self.run_attempts(target - self.attempts);
        }
    }

    /// Changes the temperature of the running simulation.
    pub fn set_temperature(&mut self, temperature: f64) -> Result<()> {
        validate_temperature(temperature)?;
        self.params.temperature = temperature;
        self.config.temperature = temperature;
        Ok(())
    }

    /// Changes the area-constraint strength λ of the running simulation.
    pub fn set_lambda_area(&mut self, lambda: f64) -> Result<()> {
        validate_lambda(lambda)?;
        self.config.lambda_area = lambda;
        self.params.lambda_area = self.config.core_lambda_area();
        Ok(())
    }

    /// Returns a copy annealed for `mcs` MCS at T = 0, as Graner & Glazier (1992) do before every
    /// displayed pattern and statistic.
    ///
    /// The copy uses its own generator, seeded deterministically from the run seed and the
    /// current attempt count, so the primary simulation's state and random stream are not
    /// touched. The copy's counters are reset to the primary's values so it reports the
    /// same time; [`Simulation::annealing_mcs`] records the annealing. The annealing never
    /// nucleates medium: it only removes thermal fluctuations from what is measured.
    pub fn annealed(&self, mcs: u32) -> Simulation {
        let mut copy = self.clone();
        copy.params.temperature = 0.0;
        copy.params.medium_nucleation_probability = 0.0;
        copy.biology = false;
        copy.rng = SimRng::seed_from_u64(annealing_seed(self.config.seed, self.attempts));
        copy.run_attempts(mcs as u64 * self.attempts_per_mcs);
        copy.attempts = self.attempts;
        copy.accepted = self.accepted;
        copy.annealing_mcs = self.annealing_mcs + mcs;
        copy
    }

    /// Scientific observables of the current state.
    pub fn measurements(&self) -> Measurements {
        Measurements::compute(self)
    }

    /// Full lattice snapshot.
    pub fn snapshot(&self) -> SimulationSnapshot {
        SimulationSnapshot::capture(self)
    }

    /// Full Hamiltonian, recomputed from scratch.
    pub fn energy(&self) -> EnergyBreakdown {
        let mut energy = total_energy(
            &self.state.lattice,
            &self.state.cells,
            &self.state.neighbors,
            &self.params.contact,
            self.params.lambda_area,
        );
        if let Some(model) = &self.model {
            for (name, value) in model.energies(&self.state) {
                match name {
                    "haptotaxis" => energy.haptotaxis = value,
                    "surface" => energy.surface = value,
                    "area" => energy.area = value,
                    "links" => energy.links = value,
                    "chemotaxis" | "persistence" | "dendrites" | "act" | "connectivity" => {}
                    _ => unreachable!("every term has a breakdown field"),
                }
            }
        }
        energy
    }

    /// Local energy change of copying the spin `new` into `site` (no state change).
    /// Returns 0 if `site` already carries `new`.
    pub fn delta_energy(&self, site: usize, new: CellId) -> f64 {
        let old = self.state.lattice.get(site);
        if old == new {
            return 0.0;
        }
        let plain = self.state.delta_energy(&self.params, site, old, new);
        match &self.model {
            None => plain,
            Some(model) => {
                let mut buf = [0; crate::neighborhood::MAX_NEIGHBORS];
                let around = self.state.neighbors.of(site, &mut buf);
                plain
                    + model
                        .coupling()
                        .delta(&self.state, site, site, around, old, new)
            }
        }
    }

    /// Observables of the morphogenesis extension (`None` without it).
    pub fn morphogenesis(&self) -> Option<MorphogenesisMeasurements> {
        self.model.as_ref()?.measurements(&self.state)
    }

    /// Observables of the biology blocks (death, fields, behaviour, links; `None`
    /// without them).
    pub fn biology(&self) -> Option<crate::biology::BiologyMeasurements> {
        self.model.as_ref()?.biology_measurements(
            &self.state,
            &self.config.types(),
            self.config.has_biology(),
        )
    }

    /// Whether each cell (by id) is sensitive to the chemokine under
    /// `desensitization` (`None` without that block).
    pub fn sensitivity(&self) -> Option<Vec<bool>> {
        self.model.as_ref()?.sensitivity(self.state.cells.len())
    }

    /// Cells that entered and exited so far under `turnover` (`None` without it).
    pub fn turnover_counts(&self) -> Option<(u64, u64)> {
        self.model.as_ref()?.turnover_counts()
    }

    /// Names of the fields of the model, in a fixed order: those of the morphogenesis
    /// extension (`activator`, `inhibitor`, `sam`), the prescribed gradients and the
    /// diffusing fields; empty without them.
    pub fn field_names(&self) -> Vec<String> {
        self.model.as_ref().map_or(Vec::new(), |m| m.field_names())
    }

    /// A field sampled at every lattice site, row-major (`None` if it does not exist).
    pub fn field(&self, name: &str) -> Option<Vec<f64>> {
        self.model.as_ref()?.field(name)
    }

    /// Replaces a diffusing field's values, site by site in row-major order; `false` if
    /// the model has no such field or `values` is the wrong length. Use it to seed a
    /// field before a run.
    pub fn set_field(&mut self, name: &str, values: &[f64]) -> bool {
        self.model
            .as_mut()
            .is_some_and(|m| m.set_field(name, values))
    }

    /// A cell's real target volume (`None` without `volume_constraint`).
    pub fn target_volume(&self, id: CellId) -> Option<f64> {
        self.model.as_ref()?.target_volume(id)
    }

    /// A cell's real target surface (`None` unless the surface has per-cell targets).
    pub fn target_surface(&self, id: CellId) -> Option<f64> {
        self.model.as_ref()?.target_surface(id)
    }

    /// A field sampled at the given sites, in order (`None` if it does not exist); with
    /// [`Lattice::slice_indices`] this samples one slice of a 3D lattice.
    pub fn field_at(&self, name: &str, sites: &[usize]) -> Option<Vec<f64>> {
        self.model.as_ref()?.field_at(name, sites.iter().copied())
    }

    /// Current length of the morphogenesis domain (`None` without the extension).
    pub fn domain_length(&self) -> Option<f64> {
        self.model.as_ref()?.domain_length()
    }

    /// Bytes held by the neighbour lookup.
    pub fn neighbor_memory(&self) -> usize {
        self.state.neighbors.memory()
    }

    /// Whether the neighbour lookup is the full table (strategy A).
    pub fn uses_neighbor_table(&self) -> bool {
        self.state.neighbors.is_table()
    }

    /// The cell types of the configuration.
    pub fn types(&self) -> crate::cell::CellTypes {
        self.config.types()
    }

    /// Configuration in effect (reflects runtime temperature/λ changes).
    pub fn config(&self) -> &SimulationConfig {
        &self.config
    }

    /// Read-only lattice.
    pub fn lattice(&self) -> &Lattice {
        &self.state.lattice
    }

    /// Read-only cell metadata.
    pub fn cells(&self) -> &Cells {
        &self.state.cells
    }

    /// Current temperature.
    pub fn temperature(&self) -> f64 {
        self.params.temperature
    }

    /// Current λ.
    pub fn lambda_area(&self) -> f64 {
        self.params.lambda_area
    }

    /// Copy attempts since t = 0.
    pub fn attempts(&self) -> u64 {
        self.attempts
    }

    /// Accepted copies since t = 0.
    pub fn accepted(&self) -> u64 {
        self.accepted
    }

    /// Attempts per MCS.
    pub fn attempts_per_mcs(&self) -> u64 {
        self.attempts_per_mcs
    }

    /// Attempts spent on homotypic equilibration before t = 0.
    pub fn equilibration_attempts(&self) -> u64 {
        self.equilibration_attempts
    }

    /// Zero-temperature annealing MCS applied to this copy (0 for a primary simulation).
    pub fn annealing_mcs(&self) -> u32 {
        self.annealing_mcs
    }

    /// Monte Carlo time (fractional).
    pub fn mcs(&self) -> f64 {
        self.attempts as f64 / self.attempts_per_mcs as f64
    }

    /// Completed whole MCS.
    pub fn completed_mcs(&self) -> u64 {
        self.attempts / self.attempts_per_mcs
    }

    /// Copies the lattice as raw `u32` ids into `out` (length must equal the site count).
    pub fn copy_lattice_into(&self, out: &mut [u32]) {
        for (o, id) in out.iter_mut().zip(self.state.lattice.sites()) {
            *o = id.get();
        }
    }

    /// Cell types as `u8` codes ([`CellType::index`]), indexed by cell id.
    pub fn cell_type_codes(&self) -> Vec<u8> {
        self.state.cells.types().iter().map(|t| t.code()).collect()
    }

    /// 64-bit FNV-1a digest of the lattice, cell types and counters; used to compare
    /// trajectories across runs and platforms.
    pub fn state_hash(&self) -> u64 {
        let mut hash = Fnv1a::new();
        for id in self.state.lattice.sites() {
            hash.write(&id.get().to_le_bytes());
        }
        for t in self.state.cells.types() {
            hash.write(&[t.code()]);
        }
        hash.write(&self.attempts.to_le_bytes());
        hash.write(&self.accepted.to_le_bytes());
        if let Some(model) = &self.model {
            model.hash_into(&self.state.trackers, &mut |bytes| hash.write(bytes));
        }
        hash.finish()
    }

    /// Checks every structural invariant; returns a description of the first violation.
    pub fn verify_invariants(&self) -> std::result::Result<(), String> {
        let cells = &self.state.cells;
        let sites = self.state.lattice.sites();
        if sites.len() != self.config.geometry().len() {
            return Err("site count changed".into());
        }
        if let Some(id) = sites.iter().find(|id| id.index() >= cells.len()) {
            return Err(format!("site holds unknown cell id {}", id.get()));
        }
        let recount = cells.recount_areas(sites);
        if recount != cells.areas() {
            let bad = (0..recount.len())
                .find(|&i| recount[i] != cells.areas()[i])
                .unwrap_or(0);
            return Err(format!(
                "cell {bad}: stored area {} but lattice has {}",
                cells.areas()[bad],
                recount[bad]
            ));
        }
        for (i, t) in cells.types().iter().enumerate() {
            if (i == 0) != (*t == CellType::Medium) {
                return Err(format!("cell {i} has type {t:?}"));
            }
        }
        let e = self.energy();
        if !e.adhesion.is_finite() || !e.area.is_finite() {
            return Err("non-finite energy".into());
        }
        if self.accepted > self.attempts {
            return Err("more accepted than attempted updates".into());
        }
        if let Some(model) = &self.model {
            model.verify(&self.state.lattice, cells, &self.state.trackers)?;
        }
        if let Some(bits) = &self.state.occupancy
            && *bits != State::occupancy_of(&self.state.lattice)
        {
            return Err("occupancy bitmap out of step with the lattice".into());
        }
        let state = &self.state;
        state
            .trackers
            .verify(&state.lattice, &state.cells, &state.neighbors)?;
        Ok(())
    }

    /// The permutation sweep's order, for checkpoints (`None` with random targets).
    pub(crate) fn sweep(&self) -> Option<&crate::monte_carlo::SweepOrder> {
        self.state.sweep.as_ref()
    }

    /// The permutation sweep's order, for checkpoints.
    pub(crate) fn sweep_mut(&mut self) -> Option<&mut crate::monte_carlo::SweepOrder> {
        self.state.sweep.as_mut()
    }

    #[cfg(test)]
    pub(crate) fn state_mut(&mut self) -> &mut State {
        &mut self.state
    }

    #[cfg(test)]
    pub(crate) fn state(&self) -> &State {
        &self.state
    }

    /// The activity of every site under the Act model (row-major), or `None` without an
    /// `act` block.
    pub fn activity(&self) -> Option<&[u16]> {
        self.state
            .trackers
            .activity
            .as_ref()
            .map(|a| a.activity.as_slice())
    }
}

/// Seed of the annealing generator for a copy taken at `attempts`.
fn annealing_seed(seed: u64, attempts: u64) -> u64 {
    splitmix64(seed ^ splitmix64(attempts ^ 0xA11E_A11E_A11E_A11E))
}

fn splitmix64(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// 64-bit FNV-1a hasher (deterministic on every platform).
pub(crate) struct Fnv1a(u64);

impl Fnv1a {
    pub(crate) fn new() -> Self {
        Self(0xcbf2_9ce4_8422_2325)
    }
    pub(crate) fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 ^= b as u64;
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    pub(crate) fn finish(&self) -> u64 {
        self.0
    }
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use super::*;

    use crate::monte_carlo::uniform_below;
    use crate::neighborhood::{BoundaryCondition, Neighborhood};

    /// Small, fast configuration (36 cells on 48×48) with a short equilibration.
    pub(crate) fn small_config(seed: u64) -> SimulationConfig {
        let mut c = SimulationConfig::default();
        c.width = 48;
        c.height = 48;
        c.seed = seed;
        c.initialization.cell_count = 36;
        c.initialization.equilibration_mcs = 5;
        c
    }

    pub(crate) fn assert_local_matches_global(sim: &Simulation, site: usize, new: CellId) {
        let local = sim.delta_energy(site, new);
        let before = sim.energy().total();
        let mut copy = sim.clone();
        copy.state_mut().apply_copy_tracked(site, new);
        let after = copy.energy().total();
        let global = after - before;
        let scale = 1.0 + before.abs();
        assert!(
            (local - global).abs() <= 1e-9 * scale,
            "site {site} → {}: local {local} vs global {global}",
            new.get()
        );
    }

    #[test]
    fn local_delta_matches_full_recomputation_on_random_states() {
        let variants = [
            (Neighborhood::Moore, BoundaryCondition::Periodic, 10.0, 1.0),
            (
                Neighborhood::Moore,
                BoundaryCondition::NonPeriodic,
                4.0,
                0.3,
            ),
            (
                Neighborhood::VonNeumann,
                BoundaryCondition::Periodic,
                10.0,
                2.5,
            ),
            (
                Neighborhood::VonNeumann,
                BoundaryCondition::NonPeriodic,
                1.0,
                1.0,
            ),
        ];
        for (seed, &(nb, bc, t, lambda)) in variants.iter().enumerate() {
            let mut config = small_config(seed as u64 + 100);
            config.neighborhood = nb;
            config.boundary_condition = bc.into();
            config.temperature = t;
            config.lambda_area = lambda;
            // Non-integer, asymmetric-looking (but symmetric) matrix exercises rounding.
            config.adhesion_matrix = crate::hamiltonian::AdhesionMatrix::new([
                [0.0, 15.5, 16.25],
                [15.5, 2.0, 10.75],
                [16.25, 10.75, 13.5],
            ]);
            let mut sim = Simulation::new(config).unwrap();
            let mut rng = SimRng::seed_from_u64(seed as u64);
            for round in 0..20 {
                sim.run_attempts(5_000);
                let n_sites = sim.lattice().len() as u32;
                let n_cells = sim.cells().len() as u32;
                for _ in 0..50 {
                    let site = uniform_below(&mut rng, n_sites) as usize;
                    // Neighbour copy (the proposals the dynamics makes) …
                    let dir = uniform_below(&mut rng, sim.state.neighbors.size() as u32);
                    let src = sim.state.neighbors.get(site, dir as usize);
                    if src != crate::neighborhood::NO_NEIGHBOR {
                        let new = sim.lattice().get(src as usize);
                        assert_local_matches_global(&sim, site, new);
                    }
                    // … and arbitrary relabelling, including the medium.
                    let new = CellId::new(uniform_below(&mut rng, n_cells));
                    assert_local_matches_global(&sim, site, new);
                }
                assert!(sim.verify_invariants().is_ok(), "round {round}");
            }
        }
    }

    /// A small 3D configuration: 8 cells of volume 27 in a 12³ box.
    pub(crate) fn small_config_3d(seed: u64, order: u32) -> SimulationConfig {
        let mut c = SimulationConfig::default();
        (c.width, c.height, c.depth) = (12, 12, 12);
        c.seed = seed;
        c.neighbor_order = Some(order);
        c.temperature = 30.0;
        c.target_cell_area = 27;
        c.attempts_per_site_per_mcs = 2;
        c.initialization.cell_count = 8;
        c.initialization.equilibration_mcs = 2;
        c
    }

    /// Every 3D order with every combination of boundary conditions, with and without
    /// the surface term: the local ΔH equals the change of the full H, the surface
    /// watcher equals its recount, and both lookup strategies give the same trajectory.
    #[test]
    fn three_d_local_delta_matches_full_recomputation() {
        use crate::config::SurfaceConstraintConfig;
        use crate::morphogenesis::TypeValues;
        use crate::neighborhood::{Boundaries, NeighborLookup};
        use BoundaryCondition::{NonPeriodic as N, Periodic as P};
        let mut seed = 900;
        for order in 1..=crate::neighborhood::MAX_ORDER_3D {
            for (x, y, z) in [(P, P, P), (N, N, N), (P, N, P), (N, P, N)] {
                for surface in [false, true] {
                    seed += 1;
                    let mut config = small_config_3d(seed, order);
                    config.boundary_condition = Boundaries { x, y, z };
                    config.proposal_neighbor_order = Some(1 + seed as u32 % order);
                    if surface {
                        config.surface_constraint = Some(SurfaceConstraintConfig {
                            lambda: 0.3,
                            target: TypeValues::from_pairs([("dark", 40.0), ("light", 55.0)]),
                            ..Default::default()
                        });
                    }
                    config.validate().unwrap();
                    let mut offsets = config.clone();
                    config.neighbor_lookup = NeighborLookup::Table;
                    offsets.neighbor_lookup = NeighborLookup::Offsets;
                    let mut sim = Simulation::new(config).unwrap();
                    let mut other = Simulation::new(offsets).unwrap();
                    assert!(sim.state.neighbors.is_table() && !other.state.neighbors.is_table());
                    let mut rng = SimRng::seed_from_u64(seed);
                    for _ in 0..3 {
                        sim.run(1);
                        other.run(1);
                        assert_eq!(sim.state_hash(), other.state_hash(), "order {order}");
                        let n_sites = sim.lattice().len() as u32;
                        let n_cells = sim.cells().len() as u32;
                        for _ in 0..25 {
                            let site = uniform_below(&mut rng, n_sites) as usize;
                            let dir = uniform_below(&mut rng, sim.state.neighbors.size() as u32);
                            let src = sim.state.neighbors.get(site, dir as usize);
                            if src != crate::neighborhood::NO_NEIGHBOR {
                                let new = sim.lattice().get(src as usize);
                                assert_local_matches_global(&sim, site, new);
                            }
                            let new = CellId::new(uniform_below(&mut rng, n_cells));
                            assert_local_matches_global(&sim, site, new);
                        }
                        sim.verify_invariants().unwrap();
                    }
                }
            }
        }
    }

    #[test]
    fn three_d_tiling_makes_boxes_of_the_target_volume() {
        let mut c = small_config_3d(4, 2);
        c.initialization.equilibration_mcs = 0;
        c.initialization.size_jitter = 0.0;
        let sim = Simulation::new(c.clone()).unwrap();
        // 8 cells of volume 27: a centred 6³ cube cut into 2 × 2 × 2 boxes of 3³.
        assert_eq!(c.aggregate_side(), 6);
        let cells = sim.cells();
        assert_eq!(cells.ids().count(), 8);
        for id in cells.ids() {
            assert_eq!(cells.area(id), 27);
        }
        let (x, y, z) = sim.lattice().coords3(sim.lattice().index3(3, 3, 3));
        assert_eq!((x, y, z), (3, 3, 3));
        assert_eq!(
            sim.lattice().get(sim.lattice().index3(3, 3, 3)),
            CellId::new(1)
        );
        assert_eq!(
            sim.lattice().get(sim.lattice().index3(8, 8, 8)),
            CellId::new(8)
        );
        assert!(sim.lattice().get(sim.lattice().index3(2, 3, 3)).is_medium());
        let m = sim.measurements();
        // Crofton surface of an a³ box in medium: the pairs of half-offset e crossing it
        // number 2·(a³ − Π(a − |e_i|)): 72 per face, 132 per edge and 182 per corner
        // offset.
        let [wf, we, wc] = crate::measurements::CROFTON_WEIGHTS_3D;
        let expected = wf * (3.0 * 72.0) + we * (6.0 * 132.0) + wc * (4.0 * 182.0);
        assert!(
            (m.aggregate_perimeter - expected).abs() < 1e-9,
            "{}",
            m.aggregate_perimeter
        );
        assert_eq!(m.fragmented_cells, 0);
        assert_eq!(sim.attempts_per_mcs(), 2 * 12 * 12 * 12);
        // `auto` uses offsets in 3D and the table in 2D.
        assert!(!sim.uses_neighbor_table());
        assert!(
            Simulation::new(small_config(1))
                .unwrap()
                .uses_neighbor_table()
        );
    }

    #[test]
    fn local_delta_matches_full_recomputation_with_four_types() {
        use crate::type_map::TypeMap;
        for (seed, nb) in [Neighborhood::Moore, Neighborhood::VonNeumann]
            .into_iter()
            .enumerate()
        {
            let mut config = small_config(seed as u64 + 300);
            config.neighborhood = nb;
            config.cell_types = ["a", "b", "c", "d"].map(str::to_owned).to_vec();
            config.adhesion_matrix = crate::hamiltonian::AdhesionMatrix::new([
                [0.0, 15.5, 16.25, 14.0, 12.5],
                [15.5, 2.0, 10.75, 9.0, 8.25],
                [16.25, 10.75, 13.5, 7.5, 6.0],
                [14.0, 9.0, 7.5, 3.25, 11.0],
                [12.5, 8.25, 6.0, 11.0, 5.5],
            ]);
            config.initialization.type_fractions =
                TypeMap::from_pairs([("a", 0.25), ("b", 0.25), ("c", 0.25), ("d", 0.25)]);
            config.target_cell_areas = TypeMap::from_pairs([("c", 30), ("d", 50)]);
            config.validate().unwrap();
            let mut sim = Simulation::new(config).unwrap();
            let mut rng = SimRng::seed_from_u64(seed as u64);
            for round in 0..10 {
                sim.run_attempts(5_000);
                let n_sites = sim.lattice().len() as u32;
                let n_cells = sim.cells().len() as u32;
                for _ in 0..50 {
                    let site = uniform_below(&mut rng, n_sites) as usize;
                    let new = CellId::new(uniform_below(&mut rng, n_cells));
                    assert_local_matches_global(&sim, site, new);
                }
                assert!(sim.verify_invariants().is_ok(), "round {round}");
            }
            let used: std::collections::BTreeSet<u8> = sim.cell_type_codes().into_iter().collect();
            assert_eq!(used.into_iter().collect::<Vec<_>>(), [0, 1, 2, 3, 4]);
        }
    }

    /// Every combination of extension terms, on every neighbourhood and boundary: the
    /// local ΔH equals the change of the full H, accepted ΔH add up to the change of H,
    /// and every watcher equals its recomputation.
    #[test]
    fn extension_terms_match_full_recomputation() {
        use crate::config::SurfaceConstraintConfig;
        use crate::morphogenesis::{MorphogenesisConfig, SamConfig, TypeValues};
        let surface = || SurfaceConstraintConfig {
            lambda: 0.35,
            target: TypeValues::from_pairs([("dark", 21.5), ("light", 30.0)]),
            ..Default::default()
        };
        let haptotaxis = || MorphogenesisConfig {
            sam: Some(SamConfig {
                secretion: TypeValues::from_pairs([("dark", 0.4), ("light", 0.1)]),
                decay: 0.02,
            }),
            haptotaxis: TypeValues::from_pairs([("dark", 2.5), ("light", -0.75)]),
            ..MorphogenesisConfig::default()
        };
        let mut seed = 500;
        for nb in [Neighborhood::Moore, Neighborhood::VonNeumann] {
            for bc in [BoundaryCondition::Periodic, BoundaryCondition::NonPeriodic] {
                for (with_surface, with_haptotaxis) in [(true, false), (true, true), (false, true)]
                {
                    seed += 1;
                    let mut config = small_config(seed);
                    config.neighborhood = nb;
                    config.boundary_condition = bc.into();
                    config.temperature = 6.0;
                    config.surface_constraint = with_surface.then(surface);
                    config.morphogenesis = with_haptotaxis.then(haptotaxis);
                    let mut sim = Simulation::new(config).unwrap();
                    sim.run(2);
                    sim.verify_invariants().unwrap();
                    assert_eq!(sim.energy().surface != 0.0, with_surface);
                    let mut rng = SimRng::seed_from_u64(seed);
                    let (n_sites, n_cells) = (sim.lattice().len() as u32, sim.cells().len() as u32);
                    for _ in 0..150 {
                        let site = uniform_below(&mut rng, n_sites) as usize;
                        let dir = uniform_below(&mut rng, sim.state.neighbors.size() as u32);
                        let src = sim.state.neighbors.get(site, dir as usize);
                        if src != crate::neighborhood::NO_NEIGHBOR {
                            let new = sim.lattice().get(src as usize);
                            assert_local_matches_global(&sim, site, new);
                        }
                        let new = CellId::new(uniform_below(&mut rng, n_cells));
                        assert_local_matches_global(&sim, site, new);
                    }
                    // Within one MCS fields are static: accepted ΔH add up to ΔH_total.
                    let start = sim.energy().total();
                    let mut sum = 0.0;
                    for _ in 0..3_000 {
                        let before = sim.clone();
                        if sim.attempt_update() == AttemptOutcome::Accepted {
                            let site = (0..sim.lattice().len())
                                .find(|&s| before.lattice().get(s) != sim.lattice().get(s))
                                .unwrap();
                            sum += before.delta_energy(site, sim.lattice().get(site));
                        }
                    }
                    let end = sim.energy().total();
                    assert!(
                        (end - start - sum).abs() < 1e-6 * (1.0 + start.abs()),
                        "{nb:?} {bc:?} surface={with_surface}: {} vs {sum}",
                        end - start
                    );
                    sim.verify_invariants().unwrap();
                }
            }
        }
    }

    #[test]
    fn surface_constraint_rounds_cells() {
        // A strong surface constraint with a small target makes cells more compact: the
        // total surface drops below that of the same run without it.
        use crate::config::SurfaceConstraintConfig;
        use crate::morphogenesis::TypeValues;
        let run = |surface: Option<SurfaceConstraintConfig>| {
            let mut config = small_config(77);
            config.surface_constraint = surface;
            let mut sim = Simulation::new(config).unwrap();
            sim.run(20);
            sim.verify_invariants().unwrap();
            let s = crate::model::watchers::SurfaceTracker::default().recount(
                sim.lattice(),
                sim.cells(),
                &sim.state.neighbors,
            );
            s[1..].iter().map(|&x| x as f64).sum::<f64>()
        };
        let free = run(None);
        let constrained = run(Some(SurfaceConstraintConfig {
            lambda: 2.0,
            target: TypeValues::from_pairs([("dark", 10.0), ("light", 10.0)]),
            ..Default::default()
        }));
        assert!(constrained < free, "{constrained} vs {free}");
    }

    #[test]
    fn local_delta_includes_haptotaxis() {
        use crate::morphogenesis::{MorphogenesisConfig, SamConfig, TypeValues};
        let mut config = small_config(31);
        config.morphogenesis = Some(MorphogenesisConfig {
            sam: Some(SamConfig {
                secretion: TypeValues::from_pairs([("dark", 0.7), ("light", 0.2)]),
                decay: 0.05,
            }),
            haptotaxis: TypeValues::from_pairs([("dark", 3.5), ("light", -1.25)]),
            ..MorphogenesisConfig::default()
        });
        let mut sim = Simulation::new(config).unwrap();
        sim.run(3);
        assert!(sim.energy().haptotaxis < 0.0);
        let mut rng = SimRng::seed_from_u64(9);
        let (n_sites, n_cells) = (sim.lattice().len() as u32, sim.cells().len() as u32);
        for _ in 0..300 {
            let site = uniform_below(&mut rng, n_sites) as usize;
            let new = CellId::new(uniform_below(&mut rng, n_cells));
            assert_local_matches_global(&sim, site, new);
        }
        // Within one MCS the field is static, so accepted ΔH add up to the change in H.
        let start = sim.energy().total();
        let mut sum = 0.0;
        for _ in 0..(sim.attempts_per_mcs() / 2) {
            let before = sim.clone();
            if sim.attempt_update() == AttemptOutcome::Accepted {
                let site = (0..sim.lattice().len())
                    .find(|&s| before.lattice().get(s) != sim.lattice().get(s))
                    .unwrap();
                sum += before.delta_energy(site, sim.lattice().get(site));
            }
        }
        let end = sim.energy().total();
        assert!((end - start - sum).abs() < 1e-6 * (1.0 + start.abs()));
    }

    #[test]
    fn local_delta_handles_cell_disappearance() {
        let mut sim = Simulation::new(small_config(1)).unwrap();
        // Shrink cell 1 to a single site by relabelling all but one of its sites to medium.
        let sites: Vec<usize> = (0..sim.lattice().len())
            .filter(|&s| sim.lattice().get(s) == CellId::new(1))
            .collect();
        for &s in &sites[1..] {
            sim.state_mut().apply_copy(s, CellId::MEDIUM);
        }
        assert_eq!(sim.cells().area(CellId::new(1)), 1);
        assert_local_matches_global(&sim, sites[0], CellId::MEDIUM);
        sim.state_mut().apply_copy(sites[0], CellId::MEDIUM);
        assert!(!sim.cells().is_active(CellId::new(1)));
        sim.verify_invariants().unwrap();
    }

    #[test]
    fn energy_tracks_accepted_moves_exactly() {
        // Sum of local ΔH over accepted moves equals the change in full H.
        let mut sim = Simulation::new(small_config(2)).unwrap();
        let start = sim.energy().total();
        let mut sum = 0.0;
        for _ in 0..20_000 {
            let snapshot_site_ids = sim.lattice().sites().to_vec();
            let before = sim.clone();
            if sim.attempt_update() == AttemptOutcome::Accepted {
                let site = (0..snapshot_site_ids.len())
                    .find(|&s| snapshot_site_ids[s] != sim.lattice().get(s))
                    .unwrap();
                sum += before.delta_energy(site, sim.lattice().get(site));
            }
        }
        let end = sim.energy().total();
        assert!((end - start - sum).abs() < 1e-6, "{} vs {sum}", end - start);
    }

    #[test]
    fn same_seed_same_trajectory() {
        let mut a = Simulation::new(small_config(42)).unwrap();
        let mut b = Simulation::new(small_config(42)).unwrap();
        assert_eq!(a.state_hash(), b.state_hash());
        a.run(3);
        b.run_attempts(b.attempts_per_mcs());
        b.run_attempts(2 * b.attempts_per_mcs());
        assert_eq!(a.state_hash(), b.state_hash());
        let c = Simulation::new(small_config(43)).unwrap();
        assert_ne!(a.state_hash(), c.state_hash());
    }

    #[test]
    fn annealing_does_not_touch_the_primary() {
        let mut sim = Simulation::new(small_config(5)).unwrap();
        sim.run(2);
        let hash = sim.state_hash();
        let rng = sim.rng.clone();
        let annealed = sim.annealed(2);
        assert_eq!(sim.state_hash(), hash);
        assert_eq!(sim.rng, rng);
        assert_eq!(sim.temperature(), 10.0);
        assert_eq!(annealed.annealing_mcs(), 2);
        assert_eq!(annealed.attempts(), sim.attempts());
        assert_eq!(annealed.temperature(), 0.0);
        annealed.verify_invariants().unwrap();
        // Annealing is deterministic.
        assert_eq!(annealed.state_hash(), sim.annealed(2).state_hash());
        // Continuing the primary is unaffected by having annealed.
        let mut twin = Simulation::new(small_config(5)).unwrap();
        twin.run(2);
        sim.run(1);
        twin.run(1);
        assert_eq!(sim.state_hash(), twin.state_hash());
    }

    #[test]
    fn zero_temperature_annealing_never_raises_energy() {
        let mut sim = Simulation::new(small_config(6)).unwrap();
        sim.run(3);
        let annealed = sim.annealed(2);
        assert!(annealed.energy().total() <= sim.energy().total());
    }

    #[test]
    fn clock_counts_attempts_in_units_of_sixteen_per_site() {
        let mut sim = Simulation::new(small_config(7)).unwrap();
        assert_eq!(sim.attempts(), 0);
        assert_eq!(sim.attempts_per_mcs(), 16 * 48 * 48);
        assert_eq!(sim.equilibration_attempts(), 5 * 16 * 48 * 48);
        sim.run_attempts(100);
        sim.run_until_mcs(1);
        assert_eq!(sim.attempts(), sim.attempts_per_mcs());
        assert_eq!(sim.completed_mcs(), 1);
        sim.run_until_mcs(1);
        assert_eq!(sim.completed_mcs(), 1);
        assert!(sim.accepted() > 0 && sim.accepted() < sim.attempts());
    }

    #[test]
    fn runtime_parameter_validation() {
        let mut sim = Simulation::new(small_config(8)).unwrap();
        assert!(sim.set_temperature(-1.0).is_err());
        assert!(sim.set_temperature(f64::NAN).is_err());
        assert!(sim.set_lambda_area(-0.1).is_err());
        sim.set_temperature(0.0).unwrap();
        sim.set_lambda_area(2.0).unwrap();
        assert_eq!(sim.config().lambda_area, 2.0);
        let hash = sim.state_hash();
        let mut bad = small_config(8);
        bad.width = 1;
        assert!(sim.reset(bad).is_err());
        assert_eq!(sim.state_hash(), hash);
    }

    #[test]
    fn typing_follows_equilibration() {
        let sim = Simulation::new(small_config(9)).unwrap();
        let dark = sim
            .cells()
            .ids()
            .filter(|&id| sim.cells().cell_type(id) == CellType::Dark)
            .count();
        assert_eq!(dark, 18);
        sim.verify_invariants().unwrap();
    }
}

#[cfg(test)]
#[path = "biology_tests.rs"]
mod biology_tests;
