//! Multi-model morphogenesis: the CompuCell approach of Izaguirre et al.,
//! *Bioinformatics* **20**, 1129 (2004), on top of the Cellular Potts dynamics.
//!
//! Every sub-model is optional and off unless configured in `simulation.morphogenesis`;
//! a project without that block runs the plain Cellular Potts model exactly as before.
//!
//! | Sub-model | Paper | Here |
//! |---|---|---|
//! | Cell dynamics | CPM, eqs. (1)–(4) | the existing engine |
//! | Haptotaxis / chemotaxis | E = μ(σ)C(x), eq. (3) | `haptotaxis`: potential −Σ μ(τ)·SAM |
//! | Pattern formation | Schnakenberg RD, eq. (5) | `reaction_diffusion` |
//! | Secreted substrate | SAM produced by condensing cells | `sam` |
//! | Growth and division | target area grows, BFS split, Algorithm 3 | `growth` |
//! | Differentiation | type automaton, Algorithm 4 | `differentiation` |
//! | Domain growth | "grow domains for RD and CPM" | `domain` |
//!
//! # Coupling (Algorithm 1)
//!
//! The Potts dynamics run as usual. Each time the clock completes a whole MCS (after
//! t = 0, never during the equilibration of the initial aggregate nor during the T = 0
//! annealing of a measured copy) one *biology step* runs, in this order:
//!
//! 1. the domain grows to `initial_length + growth_per_mcs · max(0, t − start_mcs)`;
//! 2. `steps_per_mcs` reaction–diffusion steps on the integrated rows;
//! 3. SAM decays and is secreted by every site of a secreting cell;
//! 4. cells of type `from` whose mean activator exceeds `threshold` become `to`;
//! 5. growing cells raise their target area; cells that reached twice their type's target
//!    area divide.
//!
//! # Geometry
//!
//! The limb grows away from `proximal_side`. Positions are measured as *lateral* (across
//! the limb) and *distal* (distance from the proximal edge, in lattice sites). Cells may
//! only occupy sites whose distal distance is below the current domain length; a copy
//! into any other site is refused ([`AttemptOutcome::OutsideDomain`]).
//!
//! # Random numbers
//!
//! The biology step draws from the simulation's single stream: at t = 0, two uniforms per
//! reaction–diffusion grid cell (initial noise, only if positive); at every division, one
//! integer choosing the boundary site the split starts from. A project without
//! `morphogenesis` draws exactly the numbers it drew before.
//!
//! # Implementation
//!
//! The block is a *plugin* in the sense of CompuCell3D: it switches on parts of the
//! `model` module (the haptotaxis energy term, the domain constraint and the five
//! steppables above, in that order). This module holds its configuration, validation,
//! geometry and measurements.
//!
//! [`AttemptOutcome::OutsideDomain`]: crate::AttemptOutcome::OutsideDomain

use serde::{Deserialize, Serialize};

use crate::cell::CellType;
use crate::config::{Side, SimulationConfig};
use crate::error::{Result, SimulationError};

// ---------------------------------------------------------------- configuration

/// A value per biological cell type.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct TypeValues {
    /// Value for dark cells.
    pub dark: f64,
    /// Value for light cells.
    pub light: f64,
}

impl TypeValues {
    /// Value for `cell_type` (0 for the medium).
    #[inline]
    pub fn get(&self, cell_type: CellType) -> f64 {
        match cell_type {
            CellType::Medium => 0.0,
            CellType::Dark => self.dark,
            CellType::Light => self.light,
        }
    }

    /// Values indexed by [`CellType::index`].
    pub fn by_index(&self) -> [f64; CellType::COUNT] {
        CellType::ALL.map(|t| self.get(t))
    }

    /// Whether both values are zero.
    pub fn is_zero(&self) -> bool {
        self.dark == 0.0 && self.light == 0.0
    }

    pub(crate) fn validate(&self, field: &str, non_negative: bool) -> Result<()> {
        for v in [self.dark, self.light] {
            if !v.is_finite() || (non_negative && v < 0.0) {
                let what = if non_negative {
                    "values must be finite numbers ≥ 0"
                } else {
                    "values must be finite"
                };
                return Err(SimulationError::invalid(field, what));
            }
        }
        Ok(())
    }
}

/// The `simulation.morphogenesis` block.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct MorphogenesisConfig {
    /// Edge of the lattice the limb grows from (its proximal end).
    pub proximal_side: Side,
    /// Growing domain available to cells and reaction–diffusion; `None`: the whole lattice.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub domain: Option<DomainConfig>,
    /// Activator–inhibitor reaction–diffusion pre-pattern.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reaction_diffusion: Option<ReactionDiffusionConfig>,
    /// Secreted substrate adhesion molecule (SAM).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sam: Option<SamConfig>,
    /// Haptotactic strength μ(τ) towards SAM: H gains −Σ_sites μ(τ)·SAM.
    #[serde(skip_serializing_if = "TypeValues::is_zero")]
    pub haptotaxis: TypeValues,
    /// Cell growth and division.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub growth: Option<GrowthConfig>,
    /// Differentiation rule driven by the activator.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub differentiation: Option<DifferentiationConfig>,
}

impl Default for MorphogenesisConfig {
    fn default() -> Self {
        Self {
            proximal_side: Side::Bottom,
            domain: None,
            reaction_diffusion: None,
            sam: None,
            haptotaxis: TypeValues::default(),
            growth: None,
            differentiation: None,
        }
    }
}

/// Prescribed growth of the domain (the paper's growth model, which "assumes that we know
/// a priori the shape as a function of time").
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DomainConfig {
    /// Domain length at t = 0, in lattice sites from the proximal edge.
    pub initial_length: u32,
    /// Growth in sites per MCS.
    #[serde(default)]
    pub growth_per_mcs: f64,
    /// Time at which growth starts (MCS).
    #[serde(default, skip_serializing_if = "is_zero_u64")]
    pub start_mcs: u64,
}

fn is_zero_u64(v: &u64) -> bool {
    *v == 0
}

/// Schnakenberg reaction–diffusion (paper eq. 5) on a grid `grid_scale` times coarser
/// than the lattice. Defaults are the published values (Table 2).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ReactionDiffusionConfig {
    /// Lattice sites per grid cell along each axis.
    pub grid_scale: u32,
    /// Grid spacing Δx = Δy.
    pub dx: f64,
    /// Euler time step Δt.
    pub dt: f64,
    /// Reaction–diffusion steps per MCS.
    pub steps_per_mcs: u32,
    /// Schnakenberg a.
    pub a: f64,
    /// Schnakenberg b.
    pub b: f64,
    /// Activator diffusion coefficient.
    pub diffusion_activator: f64,
    /// Inhibitor diffusion coefficient (the paper's d).
    pub diffusion_inhibitor: f64,
    /// γ(y) as `[from, γ]` pairs: γ applies from `from` lattice sites (distal distance)
    /// until the next pair. The first pair must start at 0.
    pub gamma: Vec<(u32, f64)>,
    /// Relative amplitude of the uniform noise added to the steady state at t = 0.
    pub initial_noise: f64,
    /// Integrate only a zone below the domain tip; `None`: the whole domain.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub active_zone: Option<ActiveZone>,
}

impl Default for ReactionDiffusionConfig {
    fn default() -> Self {
        Self {
            grid_scale: 4,
            dx: 0.01,
            dt: 2e-6,
            steps_per_mcs: 50,
            a: 0.017,
            b: 1.015,
            diffusion_activator: 1.0,
            diffusion_inhibitor: 7.1,
            gamma: vec![(0, 80.0), (400, 200.0), (800, 800.0)],
            initial_noise: 0.01,
            active_zone: None,
        }
    }
}

impl ReactionDiffusionConfig {
    /// Homogeneous steady state `(u*, v*) = (a + b, b / (a + b)²)`.
    pub fn steady_state(&self) -> (f64, f64) {
        let u = self.a + self.b;
        let v = if u > 0.0 { self.b / (u * u) } else { 0.0 };
        (u, v)
    }

    /// γ at a distal distance (lattice sites).
    pub fn gamma_at(&self, distal: f64) -> f64 {
        self.gamma
            .iter()
            .rev()
            .find(|(from, _)| distal >= *from as f64)
            .map_or(0.0, |&(_, g)| g)
    }
}

/// The active zone of the paper (Sec. 4): reaction–diffusion is integrated in a band of
/// `length` sites that ends `apical_length` sites below the domain tip. Rows behind it
/// keep their pattern (the frozen zone); rows ahead of it keep their initial values
/// (the apical zone).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ActiveZone {
    /// Extent of the active zone (lattice sites).
    pub length: u32,
    /// Extent of the apical zone between the active zone and the domain tip.
    #[serde(default)]
    pub apical_length: u32,
}

/// Secreted substrate adhesion molecule, stored per lattice site. It does not diffuse
/// (it is bound to the substrate).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SamConfig {
    /// Amount added per MCS to every site occupied by a cell of each type.
    pub secretion: TypeValues,
    /// Fraction lost per MCS.
    pub decay: f64,
}

/// Growth and division (paper Sec. 2.1 and Algorithm 3).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct GrowthConfig {
    /// MCS for the target area of a cell of each type to double (0 = does not grow).
    pub doubling_mcs: TypeValues,
    /// Growth pauses while the fraction of domain sites occupied by cells is at or above
    /// this value (Table 2: "target cell density"). `None`: never pauses.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub target_density: Option<f64>,
}

/// Differentiation (paper Algorithm 4): a cell of type `from` whose mean activator
/// exceeds `threshold` becomes `to`, irreversibly.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DifferentiationConfig {
    /// Type that responds (non-condensing).
    pub from: CellType,
    /// Type it becomes (condensing).
    pub to: CellType,
    /// Activator threshold.
    pub threshold: f64,
}

impl Default for DifferentiationConfig {
    fn default() -> Self {
        Self {
            from: CellType::Light,
            to: CellType::Dark,
            threshold: 0.75,
        }
    }
}

impl MorphogenesisConfig {
    /// Checks the block against the rest of the simulation.
    pub fn validate(&self, sim: &SimulationConfig) -> Result<()> {
        let axis = Axis::new(self.proximal_side, sim.width, sim.height);
        let f = |name: &str| format!("morphogenesis.{name}");
        if let Some(domain) = &self.domain {
            if domain.initial_length == 0 || domain.initial_length > axis.distal_len() {
                return Err(SimulationError::invalid(
                    f("domain.initial_length"),
                    format!("must lie in [1, {}]", axis.distal_len()),
                ));
            }
            if !domain.growth_per_mcs.is_finite() || domain.growth_per_mcs < 0.0 {
                return Err(SimulationError::invalid(
                    f("domain.growth_per_mcs"),
                    "must be a finite number ≥ 0",
                ));
            }
            let r = sim.aggregate_rect();
            let corners = [(r.x, r.y), (r.x + r.width - 1, r.y + r.height - 1)];
            let reach = corners.iter().map(|&(x, y)| axis.split(x, y).1).max();
            if reach.unwrap_or(0) >= domain.initial_length {
                return Err(SimulationError::invalid(
                    f("domain.initial_length"),
                    "the initial aggregate must lie inside the initial domain",
                ));
            }
        }
        if let Some(rd) = &self.reaction_diffusion {
            rd.validate(sim)?;
        }
        if let Some(sam) = &self.sam {
            sam.secretion.validate(&f("sam.secretion"), true)?;
            if !(0.0..=1.0).contains(&sam.decay) {
                return Err(SimulationError::invalid(
                    f("sam.decay"),
                    "must lie in [0, 1]",
                ));
            }
        }
        self.haptotaxis.validate(&f("haptotaxis"), false)?;
        if !self.haptotaxis.is_zero() && self.sam.is_none() {
            return Err(SimulationError::invalid(
                f("haptotaxis"),
                "needs a `sam` field to respond to",
            ));
        }
        if let Some(growth) = &self.growth {
            growth
                .doubling_mcs
                .validate(&f("growth.doubling_mcs"), true)?;
            if let Some(d) = growth.target_density
                && !(d > 0.0 && d <= 1.0)
            {
                return Err(SimulationError::invalid(
                    f("growth.target_density"),
                    "must lie in (0, 1]",
                ));
            }
        }
        if let Some(diff) = &self.differentiation {
            if diff.from == CellType::Medium || diff.to == CellType::Medium || diff.from == diff.to
            {
                return Err(SimulationError::invalid(
                    f("differentiation"),
                    "`from` and `to` must be two different cell types (dark, light)",
                ));
            }
            if !diff.threshold.is_finite() {
                return Err(SimulationError::invalid(
                    f("differentiation.threshold"),
                    "must be finite",
                ));
            }
            if self.reaction_diffusion.is_none() {
                return Err(SimulationError::invalid(
                    f("differentiation"),
                    "needs `reaction_diffusion` (it responds to the activator)",
                ));
            }
        }
        Ok(())
    }
}

impl ReactionDiffusionConfig {
    fn validate(&self, sim: &SimulationConfig) -> Result<()> {
        let f = |name: &str| format!("morphogenesis.reaction_diffusion.{name}");
        if self.grid_scale == 0 || self.grid_scale > sim.width.min(sim.height) {
            return Err(SimulationError::invalid(
                f("grid_scale"),
                "must lie between 1 and the lattice size",
            ));
        }
        for (name, v) in [("dx", self.dx), ("dt", self.dt)] {
            if !(v.is_finite() && v > 0.0) {
                return Err(SimulationError::invalid(
                    f(name),
                    "must be a finite number > 0",
                ));
            }
        }
        for (name, v) in [
            ("a", self.a),
            ("b", self.b),
            ("diffusion_activator", self.diffusion_activator),
            ("diffusion_inhibitor", self.diffusion_inhibitor),
        ] {
            if !(v.is_finite() && v >= 0.0) {
                return Err(SimulationError::invalid(
                    f(name),
                    "must be a finite number ≥ 0",
                ));
            }
        }
        if self.steps_per_mcs == 0 {
            return Err(SimulationError::invalid(
                f("steps_per_mcs"),
                "must be at least 1",
            ));
        }
        let ratio =
            self.dt * self.diffusion_activator.max(self.diffusion_inhibitor) / (self.dx * self.dx);
        if ratio > 0.25 {
            return Err(SimulationError::invalid(
                f("dt"),
                format!(
                    "explicit scheme unstable: dt·max(D)/dx² = {ratio:.4} exceeds 1/4 (paper Sec. 4.1)"
                ),
            ));
        }
        let gamma_ok = self.gamma.first().is_some_and(|&(from, _)| from == 0)
            && self.gamma.windows(2).all(|w| w[0].0 < w[1].0)
            && self.gamma.iter().all(|&(_, g)| g.is_finite() && g >= 0.0);
        if !gamma_ok {
            return Err(SimulationError::invalid(
                f("gamma"),
                "must list [from, γ] pairs with strictly increasing `from`, starting at 0, γ finite ≥ 0",
            ));
        }
        if !(0.0..1.0).contains(&self.initial_noise) {
            return Err(SimulationError::invalid(
                f("initial_noise"),
                "must lie in [0, 1)",
            ));
        }
        if let Some(zone) = &self.active_zone
            && zone.length == 0
        {
            return Err(SimulationError::invalid(
                f("active_zone.length"),
                "must be at least 1",
            ));
        }
        Ok(())
    }
}

// ---------------------------------------------------------------- geometry

/// Lateral/distal coordinates relative to the proximal side.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Axis {
    side: Side,
    width: u32,
    height: u32,
}

impl Axis {
    pub fn new(side: Side, width: u32, height: u32) -> Self {
        Self {
            side,
            width,
            height,
        }
    }

    /// Extent across the limb.
    pub fn lateral_len(&self) -> u32 {
        match self.side {
            Side::Top | Side::Bottom => self.width,
            Side::Left | Side::Right => self.height,
        }
    }

    /// Extent along the limb.
    pub fn distal_len(&self) -> u32 {
        match self.side {
            Side::Top | Side::Bottom => self.height,
            Side::Left | Side::Right => self.width,
        }
    }

    /// `(lateral, distal)` of site `(x, y)`.
    #[inline]
    pub fn split(&self, x: u32, y: u32) -> (u32, u32) {
        match self.side {
            Side::Bottom => (x, self.height - 1 - y),
            Side::Top => (x, y),
            Side::Left => (y, x),
            Side::Right => (y, self.width - 1 - x),
        }
    }
}

/// Observables of the morphogenesis extension at one instant.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MorphogenesisMeasurements {
    /// MCS since t = 0 (biology steps done).
    pub mcs: f64,
    /// Domain length (sites from the proximal edge).
    pub domain_length: f64,
    /// Distal extent of the tissue: one more than the largest distal distance of a cell site.
    pub tissue_length: f64,
    /// Fraction of domain sites occupied by cells.
    pub cell_density: f64,
    /// Divisions since t = 0.
    pub divisions: u64,
    /// Differentiations since t = 0.
    pub differentiations: u64,
    /// Mean activator over the grid rows the domain covers.
    pub activator_mean: f64,
    /// Minimum activator over those rows.
    pub activator_min: f64,
    /// Maximum activator over those rows.
    pub activator_max: f64,
    /// Total SAM.
    pub sam_total: f64,
    /// Largest SAM value of a site.
    pub sam_max: f64,
    /// Haptotaxis energy −Σ μ(τ)·SAM.
    pub energy_haptotaxis: f64,
}

impl MorphogenesisMeasurements {
    fn fields(&self) -> [(&'static str, f64); 12] {
        [
            ("mcs", self.mcs),
            ("domain_length", self.domain_length),
            ("tissue_length", self.tissue_length),
            ("cell_density", self.cell_density),
            ("divisions", self.divisions as f64),
            ("differentiations", self.differentiations as f64),
            ("activator_mean", self.activator_mean),
            ("activator_min", self.activator_min),
            ("activator_max", self.activator_max),
            ("sam_total", self.sam_total),
            ("sam_max", self.sam_max),
            ("energy_haptotaxis", self.energy_haptotaxis),
        ]
    }

    /// CSV header line (no trailing newline).
    pub fn csv_header() -> String {
        let zero: Self = serde_json::from_value(serde_json::json!({
            "mcs": 0.0, "domain_length": 0.0, "tissue_length": 0.0, "cell_density": 0.0,
            "divisions": 0, "differentiations": 0, "activator_mean": 0.0,
            "activator_min": 0.0, "activator_max": 0.0, "sam_total": 0.0, "sam_max": 0.0,
            "energy_haptotaxis": 0.0
        }))
        .expect("zero measurements");
        zero.fields()
            .iter()
            .map(|(k, _)| *k)
            .collect::<Vec<_>>()
            .join(",")
    }

    /// CSV data line (no trailing newline).
    pub fn csv_row(&self) -> String {
        self.fields()
            .iter()
            .map(|(_, v)| v.to_string())
            .collect::<Vec<_>>()
            .join(",")
    }
}
