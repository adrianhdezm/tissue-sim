//! Simulation and experiment configuration, validation and built-in presets.
//!
//! Every field is tagged in the documentation with its provenance:
//!
//! * **[paper]** — stated explicitly by Graner & Glazier (1992);
//! * **[derived]** — follows mathematically from the published model;
//! * **[assumption]** — implementation choice where the paper is silent;
//! * **[extension]** — optional behaviour beyond the original model.

use serde::{Deserialize, Serialize};

use crate::cell::CellType;
use crate::error::{Result, SimulationError};
use crate::hamiltonian::AdhesionMatrix;
use crate::neighborhood::{BoundaryCondition, Neighborhood};

/// Largest lattice accepted (sites). Keeps indices in `u32` and memory bounded.
pub const MAX_SITES: u64 = 1 << 26;

/// Largest seed accepted. Seeds must round-trip through JavaScript numbers (2^53 − 1).
pub const MAX_SEED: u64 = (1 << 53) - 1;

/// Names of the built-in experiment presets.
pub const PRESET_NAMES: &[&str] = &["graner-glazier-1992", "graner-glazier-1992-small"];

/// Physical model, lattice and initial condition of one simulation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SimulationConfig {
    /// Lattice columns. **[assumption]**
    pub width: u32,
    /// Lattice rows. **[assumption]**
    pub height: u32,
    /// Edge treatment. **[assumption]** (paper silent; periodic with a medium margin).
    pub boundary_condition: BoundaryCondition,
    /// Bond / proposal neighbourhood. **[paper]** next-nearest-neighbour (Moore).
    pub neighborhood: Neighborhood,
    /// Seed of the ChaCha8 random stream. **[assumption]**
    pub seed: u64,
    /// Temperature T in energy units (k_B = 1). **[paper]** T = 10.
    pub temperature: f64,
    /// Area-constraint strength λ. **[paper]** λ = 1.
    pub lambda_area: f64,
    /// Target area A of every biological cell (sites). **[paper]** A = 40.
    pub target_cell_area: u32,
    /// Symmetric contact energies J(τ, τ′), indexed medium/dark/light. **[paper]**
    pub adhesion_matrix: AdhesionMatrix,
    /// Copy attempts per lattice site per MCS. **[paper]** 16.
    pub attempts_per_site_per_mcs: u32,
    /// Initial condition (aggregate geometry and type assignment).
    pub initialization: InitializationConfig,
}

/// Initial condition: a square aggregate of rectangular cells, equilibrated as a single
/// cell type, then randomly typed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InitializationConfig {
    /// Number of cells in the aggregate. **[assumption]** (paper does not state it; ≈10³
    /// estimated from Fig. 1 and from the edge-boundary fraction in Fig. 2(b)).
    pub cell_count: u32,
    /// Fraction of cells assigned the dark type. **[assumption]** 0.5.
    pub dark_fraction: f64,
    /// MCS of homotypic equilibration before typing. **[paper]** 400.
    pub equilibration_mcs: u32,
    /// Type used for every cell during equilibration. **[assumption]** dark.
    pub equilibration_cell_type: CellType,
    /// Relative jitter of the rectangle cut positions (0 = identical rectangles, 0.5 =
    /// maximal). **[assumption]** 0.25 — "rectangular cells of various sizes".
    pub size_jitter: f64,
}

/// Measurement and output protocol of an experiment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProtocolConfig {
    /// Length of the sorting run in MCS. **[paper]** 10 000.
    pub simulation_mcs: u64,
    /// Zero-temperature annealing MCS applied (on a copy) before measuring/displaying.
    /// **[paper]** 2.
    pub annealing_mcs: u32,
    /// Times at which full lattice snapshots are saved. **[paper]** Fig. 1 times.
    pub snapshot_mcs: Vec<u64>,
    /// Logarithmically spaced measurement times per decade. **[assumption]**
    pub samples_per_decade: u32,
    /// Additional linear sampling interval in MCS (0 = none). **[assumption]**
    pub sample_interval_mcs: u64,
    /// Inclusive MCS range of the logarithmic fits of Fig. 2(a). **[paper]** [5, 4000].
    pub fit_range_mcs: [u64; 2],
}

/// A named experiment: a simulation plus its measurement protocol.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExperimentConfig {
    /// Preset / experiment name.
    pub name: String,
    /// Free-text description.
    pub description: String,
    /// Model and initial condition.
    pub simulation: SimulationConfig,
    /// Measurement protocol.
    pub protocol: ProtocolConfig,
}

impl SimulationConfig {
    /// Attempts that make up one MCS: `attempts_per_site_per_mcs × width × height`.
    pub fn attempts_per_mcs(&self) -> u64 {
        self.attempts_per_site_per_mcs as u64 * self.width as u64 * self.height as u64
    }

    /// Side length (sites) of the initial square aggregate: `round(√(N·A))`.
    pub fn aggregate_side(&self) -> u32 {
        let area = self.initialization.cell_count as f64 * self.target_cell_area as f64;
        area.sqrt().round().max(1.0) as u32
    }

    /// Checks every parameter; returns the first violation found.
    pub fn validate(&self) -> Result<()> {
        if self.width < 3 || self.height < 3 {
            return Err(SimulationError::invalid(
                "width/height",
                "lattice must be at least 3×3",
            ));
        }
        let sites = self.width as u64 * self.height as u64;
        if sites > MAX_SITES {
            return Err(SimulationError::invalid(
                "width/height",
                format!("lattice has {sites} sites; the maximum is {MAX_SITES}"),
            ));
        }
        if self.seed > MAX_SEED {
            return Err(SimulationError::invalid(
                "seed",
                format!("must be at most 2^53 − 1 = {MAX_SEED}"),
            ));
        }
        validate_temperature(self.temperature)?;
        validate_lambda(self.lambda_area)?;
        if self.target_cell_area == 0 {
            return Err(SimulationError::invalid(
                "target_cell_area",
                "must be at least 1",
            ));
        }
        self.adhesion_matrix.validate()?;
        if self.attempts_per_site_per_mcs == 0 {
            return Err(SimulationError::invalid(
                "attempts_per_site_per_mcs",
                "must be at least 1",
            ));
        }
        self.validate_initialization()
    }

    fn validate_initialization(&self) -> Result<()> {
        let init = &self.initialization;
        if init.cell_count == 0 {
            return Err(SimulationError::invalid(
                "initialization.cell_count",
                "must be at least 1",
            ));
        }
        if !(0.0..=1.0).contains(&init.dark_fraction) {
            return Err(SimulationError::invalid(
                "initialization.dark_fraction",
                "must lie in [0, 1]",
            ));
        }
        if init.equilibration_cell_type == CellType::Medium {
            return Err(SimulationError::invalid(
                "initialization.equilibration_cell_type",
                "must be a biological cell type (dark or light)",
            ));
        }
        if !(0.0..=0.5).contains(&init.size_jitter) {
            return Err(SimulationError::invalid(
                "initialization.size_jitter",
                "must lie in [0, 0.5]",
            ));
        }
        let side = self.aggregate_side();
        let rows = crate::initialization::row_count(init.cell_count);
        let max_per_row = init.cell_count.div_ceil(rows);
        if side < max_per_row || side < rows {
            return Err(SimulationError::invalid(
                "target_cell_area",
                "too small to tile the initial aggregate with rectangles of at least one site",
            ));
        }
        if side + 2 > self.width.min(self.height) {
            return Err(SimulationError::invalid(
                "initialization.cell_count",
                format!(
                    "the initial {side}×{side} aggregate does not fit in a {}×{} lattice with a medium margin",
                    self.width, self.height
                ),
            ));
        }
        Ok(())
    }
}

/// Validates a temperature value.
pub fn validate_temperature(temperature: f64) -> Result<()> {
    if !temperature.is_finite() || temperature < 0.0 {
        return Err(SimulationError::invalid(
            "temperature",
            "must be a finite number ≥ 0",
        ));
    }
    Ok(())
}

/// Validates an area-constraint strength.
pub fn validate_lambda(lambda: f64) -> Result<()> {
    if !lambda.is_finite() || lambda < 0.0 {
        return Err(SimulationError::invalid(
            "lambda_area",
            "must be a finite number ≥ 0",
        ));
    }
    Ok(())
}

impl ProtocolConfig {
    /// Checks the protocol.
    pub fn validate(&self) -> Result<()> {
        if self.simulation_mcs == 0 {
            return Err(SimulationError::invalid(
                "simulation_mcs",
                "must be at least 1",
            ));
        }
        if let Some(&t) = self.snapshot_mcs.iter().find(|&&t| t > self.simulation_mcs) {
            return Err(SimulationError::invalid(
                "snapshot_mcs",
                format!("snapshot time {t} exceeds simulation_mcs"),
            ));
        }
        if self.samples_per_decade == 0 && self.sample_interval_mcs == 0 {
            return Err(SimulationError::invalid(
                "samples_per_decade",
                "at least one of samples_per_decade and sample_interval_mcs must be positive",
            ));
        }
        let [lo, hi] = self.fit_range_mcs;
        if lo == 0 || lo >= hi {
            return Err(SimulationError::invalid(
                "fit_range_mcs",
                "must satisfy 0 < start < end (log axis)",
            ));
        }
        Ok(())
    }

    /// Sorted, de-duplicated measurement times in MCS: 0, the logarithmic grid
    /// `round(10^(k / samples_per_decade))`, multiples of `sample_interval_mcs`, every
    /// snapshot time and `simulation_mcs`.
    pub fn sample_times(&self) -> Vec<u64> {
        let end = self.simulation_mcs;
        let mut times = vec![0, end];
        if self.samples_per_decade > 0 {
            let mut k = 0u32;
            loop {
                let t = 10f64
                    .powf(k as f64 / self.samples_per_decade as f64)
                    .round() as u64;
                if t > end {
                    break;
                }
                times.push(t);
                k += 1;
            }
        }
        if self.sample_interval_mcs > 0 {
            times.extend((0..=end).step_by(self.sample_interval_mcs as usize));
        }
        times.extend(self.snapshot_mcs.iter().copied().filter(|&t| t <= end));
        times.sort_unstable();
        times.dedup();
        times
    }
}

impl ExperimentConfig {
    /// Validates the simulation and the protocol.
    pub fn validate(&self) -> Result<()> {
        self.simulation.validate()?;
        self.protocol.validate()
    }

    /// Parses and validates a JSON experiment document.
    pub fn from_json(json: &str) -> Result<Self> {
        let config: Self =
            serde_json::from_str(json).map_err(|e| SimulationError::Parse(e.to_string()))?;
        config.validate()?;
        Ok(config)
    }

    /// Pretty-printed JSON.
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).expect("configuration serialises")
    }

    /// Looks up a built-in preset by name.
    pub fn preset(name: &str) -> Result<Self> {
        match name {
            "graner-glazier-1992" => Ok(Self::graner_glazier_1992()),
            "graner-glazier-1992-small" => Ok(Self::graner_glazier_1992_small()),
            other => Err(SimulationError::UnknownPreset(other.to_owned())),
        }
    }

    /// Reference reproduction of Graner & Glazier, PRL 69, 2013 (1992).
    ///
    /// Published parameters: T = 10, λ = 1, A = 40, J(d,d) = 2, J(d,l) = 11, J(l,l) = 14,
    /// J(d,M) = J(l,M) = 16, Moore neighbourhood, 1 MCS = 16 × sites, 400 MCS homotypic
    /// equilibration, 2 annealing MCS at T = 0, snapshots at 0, 1, 100, 1000, 4000 and
    /// 10 000 MCS, logarithmic fits over [5, 4000] MCS.
    ///
    /// Implementation choices: 1024 cells (32 rows × 32 rectangles) on a 300 × 300
    /// periodic lattice, half dark, seed 42.
    pub fn graner_glazier_1992() -> Self {
        Self {
            name: "graner-glazier-1992".into(),
            description: "Reproduction of Graner & Glazier, Phys. Rev. Lett. 69, 2013 (1992): \
                          sorting of a randomly typed, pre-equilibrated aggregate of dark \
                          (cohesive) and light cells."
                .into(),
            simulation: SimulationConfig {
                width: 300,
                height: 300,
                boundary_condition: BoundaryCondition::Periodic,
                neighborhood: Neighborhood::Moore,
                seed: 42,
                temperature: 10.0,
                lambda_area: 1.0,
                target_cell_area: 40,
                adhesion_matrix: AdhesionMatrix::graner_glazier_1992(),
                attempts_per_site_per_mcs: 16,
                initialization: InitializationConfig {
                    cell_count: 1024,
                    dark_fraction: 0.5,
                    equilibration_mcs: 400,
                    equilibration_cell_type: CellType::Dark,
                    size_jitter: 0.25,
                },
            },
            protocol: ProtocolConfig {
                simulation_mcs: 10_000,
                annealing_mcs: 2,
                snapshot_mcs: vec![0, 1, 100, 1000, 4000, 10_000],
                samples_per_decade: 20,
                sample_interval_mcs: 0,
                fit_range_mcs: [5, 4000],
            },
        }
    }

    /// Same physics with the smaller system proposed in the project specification
    /// (400 cells on 200 × 200). Used for finite-size comparison and quick runs.
    pub fn graner_glazier_1992_small() -> Self {
        let mut config = Self::graner_glazier_1992();
        config.name = "graner-glazier-1992-small".into();
        config.description = "Graner & Glazier (1992) parameters on a smaller system \
                              (400 cells, 200 × 200 lattice) for finite-size comparison."
            .into();
        config.simulation.width = 200;
        config.simulation.height = 200;
        config.simulation.initialization.cell_count = 400;
        config
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn presets_validate() {
        for name in PRESET_NAMES {
            ExperimentConfig::preset(name).unwrap().validate().unwrap();
        }
        assert!(matches!(
            ExperimentConfig::preset("nope"),
            Err(SimulationError::UnknownPreset(_))
        ));
    }

    #[test]
    fn attempts_per_mcs_uses_sixteen_per_site() {
        let c = ExperimentConfig::graner_glazier_1992().simulation;
        assert_eq!(c.attempts_per_mcs(), 16 * 300 * 300);
    }

    #[test]
    fn json_roundtrip() {
        let c = ExperimentConfig::graner_glazier_1992();
        let parsed = ExperimentConfig::from_json(&c.to_json()).unwrap();
        assert_eq!(parsed, c);
    }

    #[test]
    fn rejects_unknown_fields() {
        let mut v: serde_json::Value =
            serde_json::from_str(&ExperimentConfig::graner_glazier_1992().to_json()).unwrap();
        v["simulation"]["temprature"] = 3.into();
        assert!(matches!(
            ExperimentConfig::from_json(&v.to_string()),
            Err(SimulationError::Parse(_))
        ));
    }

    #[test]
    fn rejects_invalid_values() {
        let base = ExperimentConfig::graner_glazier_1992().simulation;
        type Mutation = Box<dyn Fn(&mut SimulationConfig)>;
        let cases: Vec<Mutation> = vec![
            Box::new(|c| c.temperature = -1.0),
            Box::new(|c| c.temperature = f64::NAN),
            Box::new(|c| c.lambda_area = f64::INFINITY),
            Box::new(|c| c.width = 2),
            Box::new(|c| c.target_cell_area = 0),
            Box::new(|c| c.attempts_per_site_per_mcs = 0),
            Box::new(|c| c.initialization.dark_fraction = 1.5),
            Box::new(|c| c.initialization.cell_count = 0),
            Box::new(|c| c.initialization.cell_count = 5000),
            Box::new(|c| c.initialization.equilibration_cell_type = CellType::Medium),
            Box::new(|c| c.initialization.size_jitter = 0.7),
            Box::new(|c| c.seed = MAX_SEED + 1),
            Box::new(|c| c.width = 300_000),
        ];
        for (i, mutate) in cases.iter().enumerate() {
            let mut c = base.clone();
            mutate(&mut c);
            assert!(c.validate().is_err(), "case {i} should be rejected");
        }
    }

    #[test]
    fn sample_times_are_sorted_unique_and_cover_snapshots() {
        let p = ExperimentConfig::graner_glazier_1992().protocol;
        let t = p.sample_times();
        assert_eq!(t.first(), Some(&0));
        assert_eq!(t.last(), Some(&10_000));
        assert!(t.windows(2).all(|w| w[0] < w[1]));
        for s in &p.snapshot_mcs {
            assert!(t.contains(s));
        }
        // 20 per decade over four decades, rounded and de-duplicated near t = 1.
        let in_fit = t.iter().filter(|&&x| (5..=4000).contains(&x)).count();
        assert!(in_fit > 50, "{in_fit} samples in the fit window");
    }

    #[test]
    fn protocol_validation() {
        let mut p = ExperimentConfig::graner_glazier_1992().protocol;
        p.fit_range_mcs = [0, 10];
        assert!(p.validate().is_err());
        p.fit_range_mcs = [5, 4000];
        p.snapshot_mcs.push(20_000);
        assert!(p.validate().is_err());
    }
}
