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
//! 1. the domain grows to `initial_length + growth_per_mcs · max(0, t − start_mcs)`, plus
//!    the steps of the density trigger, which may then fire;
//! 2. `steps_per_mcs` reaction–diffusion steps on the integrated rows;
//! 3. SAM decays and is secreted by every site of a secreting cell;
//! 4. cells of type `from` whose mean activator exceeds `threshold` become `to`;
//! 5. growing cells raise their target area; cells that reached twice their type's target
//!    area divide (unless the density trigger paused division).
//!
//! # Geometry
//!
//! The limb grows away from `proximal_side`. Positions are measured as *lateral* (across
//! the limb), *transverse* (the second direction across it on a 3D lattice) and *distal*
//! (distance from the proximal edge, in lattice sites). Cells may
//! only occupy sites whose distal distance is below the current domain length; a copy
//! into any other site is refused ([`AttemptOutcome::OutsideDomain`]).
//!
//! # Random numbers
//!
//! The biology step draws from the simulation's single stream: at t = 0, two uniforms per
//! reaction–diffusion grid cell (initial noise, only if positive); at every division, one
//! integer choosing the boundary site the split starts from (`breadth_first`), nothing
//! (`long_axis`) or one uniform in 2D and two in 3D for the plane's normal
//! (`random_plane`). A project without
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

use crate::config::{Side, SimulationConfig};
use crate::error::{Result, SimulationError};

// ---------------------------------------------------------------- configuration

pub use crate::type_map::TypeValues;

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
    /// Differentiation rule driven by the activator (a one-row shorthand of
    /// `type_transitions`, applied before them).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub differentiation: Option<DifferentiationConfig>,
    /// Prescribed fields, piecewise linear along the axis (e.g. FGF, Cickovski et al.
    /// 2005, eq. 10).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gradients: Vec<GradientConfig>,
    /// Cell-type map (CompuCell3D's Cell-Type plugin): at every MCS, each cell takes the
    /// first row whose `from` is its type and whose conditions all hold.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub type_transitions: Vec<TransitionConfig>,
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
            gradients: Vec::new(),
            type_transitions: Vec::new(),
        }
    }
}

/// Where the positions of a gradient are measured from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GradientOrigin {
    /// The proximal edge: position = distal coordinate of the site.
    #[default]
    Base,
    /// The current tip of the domain: position = domain length − distal coordinate (it
    /// moves as the domain grows).
    Tip,
}

/// A prescribed field, piecewise linear in the position along the axis and constant
/// beyond its first and last points.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradientConfig {
    /// Field name, used by transition conditions (not `activator`, `inhibitor`, `sam`).
    pub name: String,
    /// Where positions are measured from.
    #[serde(default, skip_serializing_if = "is_base")]
    pub origin: GradientOrigin,
    /// `[position, value]` points, positions strictly increasing (sites).
    pub points: Vec<[f64; 2]>,
}

fn is_base(origin: &GradientOrigin) -> bool {
    *origin == GradientOrigin::Base
}

impl GradientConfig {
    /// The value at `position`.
    pub fn value(&self, position: f64) -> f64 {
        let p = &self.points;
        if position <= p[0][0] {
            return p[0][1];
        }
        for w in p.windows(2) {
            let ([x0, y0], [x1, y1]) = (w[0], w[1]);
            if position <= x1 {
                return y0 + (y1 - y0) * (position - x0) / (x1 - x0);
            }
        }
        p[p.len() - 1][1]
    }
}

/// One row of the cell-type map.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TransitionConfig {
    /// Type that changes.
    pub from: String,
    /// Type it becomes.
    pub to: String,
    /// Conditions on the cell's field means, all of which must hold.
    pub when: Vec<ConditionConfig>,
}

/// A threshold on the mean of a field over a cell's sites: exactly one of `above`
/// (mean > value) and `below` (mean < value).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ConditionConfig {
    /// `activator`, `inhibitor`, `sam` or the name of a gradient.
    pub field: String,
    /// Holds if the mean is greater than this.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub above: Option<f64>,
    /// Holds if the mean is less than this.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub below: Option<f64>,
}

/// Names of the built-in fields.
const BUILT_IN_FIELDS: [&str; 3] = ["activator", "inhibitor", "sam"];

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
    /// Growth in steps when the tip region is crowded (Cickovski et al. 2005, §6), in
    /// addition to `growth_per_mcs`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_trigger: Option<DensityTrigger>,
}

/// Density-triggered domain growth (Cickovski et al. 2005, §6 and Fig. 9): once per MCS,
/// if the fraction of sites occupied by cells in the last `window` sites below the
/// domain tip exceeds `threshold`, the domain grows by `growth` sites and cells do not
/// divide for the next `pause_mcs` MCS. The trigger is not tested during a pause.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DensityTrigger {
    /// Cell density in the tip box above which the domain grows, in (0, 1].
    pub threshold: f64,
    /// Length of the tip box along the axis (sites).
    pub window: u32,
    /// Sites added to the domain length each time the trigger fires.
    pub growth: u32,
    /// MCS without division after the trigger fires.
    #[serde(default, skip_serializing_if = "is_zero_u64")]
    pub pause_mcs: u64,
}

impl DensityTrigger {
    fn validate(&self, distal_len: u32) -> Result<()> {
        let f = |name: &str| format!("morphogenesis.domain.density_trigger.{name}");
        if !(self.threshold > 0.0 && self.threshold <= 1.0) {
            return Err(SimulationError::invalid(
                f("threshold"),
                "must lie in (0, 1]",
            ));
        }
        if self.window == 0 || self.window > distal_len {
            return Err(SimulationError::invalid(
                f("window"),
                format!("must lie in [1, {distal_len}]"),
            ));
        }
        if self.growth == 0 {
            return Err(SimulationError::invalid(f("growth"), "must be at least 1"));
        }
        Ok(())
    }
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
    /// How a dividing cell is cut in two.
    #[serde(skip_serializing_if = "is_breadth_first")]
    pub division: Division,
}

/// How a dividing cell is cut in two.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Division {
    /// Breadth-first search through the cell's face-connected sites from a random
    /// boundary site; the first half visited is the daughter (Izaguirre et al. 2004,
    /// Algorithm 3).
    #[default]
    BreadthFirst,
    /// A plane through the centroid perpendicular to the cell's longest axis of inertia
    /// (Cickovski et al. 2005, §3.1).
    LongAxis,
    /// A plane through the centroid with a uniformly random orientation.
    RandomPlane,
}

fn is_breadth_first(division: &Division) -> bool {
    *division == Division::BreadthFirst
}

/// Differentiation (paper Algorithm 4): a cell of type `from` whose mean activator
/// exceeds `threshold` becomes `to`, irreversibly.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DifferentiationConfig {
    /// Name of the type that responds (non-condensing).
    pub from: String,
    /// Name of the type it becomes (condensing).
    pub to: String,
    /// Activator threshold.
    pub threshold: f64,
}

impl Default for DifferentiationConfig {
    fn default() -> Self {
        Self {
            from: "light".to_owned(),
            to: "dark".to_owned(),
            threshold: 0.75,
        }
    }
}

impl MorphogenesisConfig {
    /// Lists every declared type in each per-type map (see [`TypeValues`]).
    pub(crate) fn normalize(&mut self, types: &crate::cell::CellTypes) {
        if let Some(sam) = &mut self.sam {
            sam.secretion.normalize(types);
        }
        if !self.haptotaxis.is_empty() {
            self.haptotaxis.normalize(types);
        }
        if let Some(growth) = &mut self.growth {
            growth.doubling_mcs.normalize(types);
        }
    }

    /// Checks the block against the rest of the simulation.
    pub fn validate(&self, sim: &SimulationConfig) -> Result<()> {
        let axis = Axis::new(self.proximal_side, sim.width, sim.height, sim.depth);
        let f = |name: &str| format!("morphogenesis.{name}");
        if self.proximal_side.is_3d_only() && !sim.is_3d() {
            return Err(SimulationError::invalid(
                f("proximal_side"),
                "`front` and `back` exist only on 3D lattices",
            ));
        }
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
            let from_file = sim.initialization.pif.is_some();
            let (z0, z1) = (r.z, r.z + r.layers() - 1);
            let corners = [(r.x, r.y, z0), (r.x + r.width - 1, r.y + r.height - 1, z1)];
            let reach = corners
                .iter()
                .map(|&(x, y, z)| axis.split3(x, y, z).2)
                .max();
            if !from_file && reach.unwrap_or(0) >= domain.initial_length {
                return Err(SimulationError::invalid(
                    f("domain.initial_length"),
                    "the initial aggregate must lie inside the initial domain",
                ));
            }
            if let Some(trigger) = &domain.density_trigger {
                trigger.validate(axis.distal_len())?;
            }
        }
        if let Some(rd) = &self.reaction_diffusion {
            rd.validate(sim)?;
        }
        let types = sim.types();
        if let Some(sam) = &self.sam {
            sam.secretion.validate(&f("sam.secretion"), true, &types)?;
            if !(0.0..=1.0).contains(&sam.decay) {
                return Err(SimulationError::invalid(
                    f("sam.decay"),
                    "must lie in [0, 1]",
                ));
            }
        }
        self.haptotaxis.validate(&f("haptotaxis"), false, &types)?;
        if !self.haptotaxis.is_zero() && self.sam.is_none() {
            return Err(SimulationError::invalid(
                f("haptotaxis"),
                "needs a `sam` field to respond to",
            ));
        }
        if let Some(growth) = &self.growth {
            growth
                .doubling_mcs
                .validate(&f("growth.doubling_mcs"), true, &types)?;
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
            let (from, to) = (types.id(&diff.from), types.id(&diff.to));
            if from.is_none() || to.is_none() || from == to {
                return Err(SimulationError::invalid(
                    f("differentiation"),
                    format!(
                        "`from` and `to` must be two different cell types ({})",
                        types.names().join(", ")
                    ),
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
        self.validate_gradients()?;
        self.validate_transitions(&types)?;
        Ok(())
    }

    fn validate_gradients(&self) -> Result<()> {
        for (i, g) in self.gradients.iter().enumerate() {
            let field = format!("morphogenesis.gradients[{i}]");
            let name_ok = !g.name.is_empty()
                && g.name.len() <= crate::config::MAX_TYPE_NAME
                && g.name
                    .chars()
                    .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_');
            if !name_ok || BUILT_IN_FIELDS.contains(&g.name.as_str()) {
                return Err(SimulationError::invalid(
                    format!("{field}.name"),
                    "names use a–z, 0–9 and _ and cannot be activator, inhibitor or sam",
                ));
            }
            if self.gradients[..i].iter().any(|o| o.name == g.name) {
                return Err(SimulationError::invalid(
                    format!("{field}.name"),
                    format!("`{}` is listed twice", g.name),
                ));
            }
            let finite = g.points.iter().flatten().all(|v| v.is_finite());
            let increasing = g.points.windows(2).all(|w| w[0][0] < w[1][0]);
            if g.points.is_empty() || !finite || !increasing {
                return Err(SimulationError::invalid(
                    format!("{field}.points"),
                    "needs at least one finite [position, value], positions strictly increasing",
                ));
            }
        }
        Ok(())
    }

    fn validate_transitions(&self, types: &crate::cell::CellTypes) -> Result<()> {
        for (i, row) in self.type_transitions.iter().enumerate() {
            let field = format!("morphogenesis.type_transitions[{i}]");
            let (from, to) = (types.id(&row.from), types.id(&row.to));
            if from.is_none() || to.is_none() || from == to {
                return Err(SimulationError::invalid(
                    field,
                    format!(
                        "`from` and `to` must be two different cell types ({})",
                        types.names().join(", ")
                    ),
                ));
            }
            if row.when.is_empty() {
                return Err(SimulationError::invalid(
                    format!("{field}.when"),
                    "needs at least one condition",
                ));
            }
            for (j, c) in row.when.iter().enumerate() {
                let cf = format!("{field}.when[{j}]");
                let known = match c.field.as_str() {
                    "activator" | "inhibitor" => self.reaction_diffusion.is_some(),
                    "sam" => self.sam.is_some(),
                    name => self.gradients.iter().any(|g| g.name == name),
                };
                if !known {
                    return Err(SimulationError::invalid(
                        format!("{cf}.field"),
                        format!(
                            "`{}` is not a field of this project (activator and inhibitor need reaction_diffusion, sam needs sam, others a gradient)",
                            c.field
                        ),
                    ));
                }
                match (c.above, c.below) {
                    (Some(v), None) | (None, Some(v)) if v.is_finite() => {}
                    _ => {
                        return Err(SimulationError::invalid(
                            cf,
                            "needs exactly one finite `above` or `below`",
                        ));
                    }
                }
            }
        }
        Ok(())
    }
}

impl ReactionDiffusionConfig {
    fn validate(&self, sim: &SimulationConfig) -> Result<()> {
        let f = |name: &str| format!("morphogenesis.reaction_diffusion.{name}");
        let smallest = if sim.is_3d() {
            sim.width.min(sim.height).min(sim.depth)
        } else {
            sim.width.min(sim.height)
        };
        if self.grid_scale == 0 || self.grid_scale > smallest {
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
        // Forward Euler with the (2·dim + 1)-point Laplacian: dt·D/dx² ≤ 1/(2·dim).
        let (limit, label) = if sim.is_3d() {
            (1.0 / 6.0, "1/6 on a 3D lattice")
        } else {
            (0.25, "1/4 (paper Sec. 4.1)")
        };
        if ratio > limit {
            return Err(SimulationError::invalid(
                f("dt"),
                format!("explicit scheme unstable: dt·max(D)/dx² = {ratio:.4} exceeds {label}"),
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

/// Coordinates relative to the proximal side: *lateral* (across the limb), *transverse*
/// (the second direction across the limb on a 3D lattice; always 0 in 2D) and *distal*
/// (distance from the proximal edge).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Axis {
    side: Side,
    width: u32,
    height: u32,
    depth: u32,
}

impl Axis {
    pub fn new(side: Side, width: u32, height: u32, depth: u32) -> Self {
        Self {
            side,
            width,
            height,
            depth,
        }
    }

    /// Extent across the limb.
    pub fn lateral_len(&self) -> u32 {
        match self.side {
            Side::Top | Side::Bottom | Side::Front | Side::Back => self.width,
            Side::Left | Side::Right => self.height,
        }
    }

    /// Second extent across the limb (1 on a 2D lattice).
    pub fn transverse_len(&self) -> u32 {
        match self.side {
            Side::Front | Side::Back => self.height,
            _ => self.depth,
        }
    }

    /// Sites in one cross-section perpendicular to the axis.
    pub fn section(&self) -> u32 {
        self.lateral_len() * self.transverse_len()
    }

    /// Extent along the limb.
    pub fn distal_len(&self) -> u32 {
        match self.side {
            Side::Top | Side::Bottom => self.height,
            Side::Left | Side::Right => self.width,
            Side::Front | Side::Back => self.depth,
        }
    }

    /// `(lateral, distal)` of site `(x, y)` of a 2D lattice.
    #[inline]
    pub fn split(&self, x: u32, y: u32) -> (u32, u32) {
        let (l, _, d) = self.split3(x, y, 0);
        (l, d)
    }

    /// `(lateral, transverse, distal)` of site `(x, y, z)`.
    #[inline]
    pub fn split3(&self, x: u32, y: u32, z: u32) -> (u32, u32, u32) {
        match self.side {
            Side::Bottom => (x, z, self.height - 1 - y),
            Side::Top => (x, z, y),
            Side::Left => (y, z, x),
            Side::Right => (y, z, self.width - 1 - x),
            Side::Front => (x, y, z),
            Side::Back => (x, y, self.depth - 1 - z),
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
