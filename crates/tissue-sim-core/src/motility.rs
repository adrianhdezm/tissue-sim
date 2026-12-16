//! Persistent motility: a target direction per cell that biases its extensions
//! (Beltman et al., *J. Exp. Med.* **204**, 771 (2007), eq. 2).
//!
//! ```yaml
//! persistence:
//!   - type: t_cell
//!     mu_max: 6.0e6          # maximum directional propensity μ_max
//!     interval_mcs: 20       # Δt: the target direction is renewed every 20 MCS
//!     rho: 3.0               # ρ: how fast μ falls when the cell turns
//! ```
//!
//! * **Energy.** A copy that extends a cell σ of a listed type into a site s adds
//!   ΔH = −μ_σ cos α, with α the angle between σ's target direction and the vector from
//!   σ's centre of mass (before the copy) to s, by the minimum image across periodic
//!   edges. Retractions add nothing, unless `retractions: true`: then a copy that takes
//!   a site from such a cell adds +μ_σ cos α, α measured to that site, so that every
//!   copy adds −μ times the cosine between the target direction and the shift of the
//!   cell's centre it causes. It is not a potential: it has no share in H.
//! * **Update.** At t = 0 each such cell takes a direction uniform on the sphere (the
//!   circle in 2D) and μ = μ_max. Every `interval_mcs` MCS its displacement over the
//!   period (centre now minus centre at the last update, minimum image) becomes the new
//!   target direction, and μ = μ_max·exp(−ρ(1 − cos β)), with β the angle between that
//!   displacement and the previous target direction. A cell whose displacement is zero
//!   has no target direction (no bias) until its next update. With
//!   `lattice_positions: true` the displacement is measured between centres rounded to
//!   the nearest site, as a program that stores positions as integers would: short
//!   periods then give coarse, often zero, displacements. (With exact centres a
//!   displacement is never exactly zero.) With `min_displacement: d`, a displacement
//!   shorter than d sites counts as zero: the cell has stopped, and `on_stop` applies.

use serde::{Deserialize, Serialize};

use crate::biology::resolve;
use crate::config::SimulationConfig;
use crate::error::{Result, SimulationError};

/// Persistent motility of one cell type (see the module documentation).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PersistenceRule {
    /// The motile cell type.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// Maximum directional propensity μ_max (energy units).
    pub mu_max: f64,
    /// Δt: MCS between updates of the target direction.
    pub interval_mcs: u32,
    /// ρ: decay of μ with the turning angle (0: μ = μ_max always).
    pub rho: f64,
    /// Whether retractions are biased too: a copy that takes a site from a motile cell
    /// adds +μ cos α (α measured to that site), i.e. −μ times the cosine between the
    /// target direction and the shift of the centre the copy causes. `false` (the
    /// default): only extensions.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub retractions: bool,
    /// Whether the displacement that renews the target direction is measured between
    /// centres rounded to the nearest site (integer positions) instead of exact centres.
    /// A cell whose rounded displacement is zero has no target direction until its next
    /// update. `false` (the default): exact centres.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub lattice_positions: bool,
    /// A displacement shorter than this (in sites) counts as zero: the cell has
    /// stopped, and `on_stop` applies. `0` (the default): only a zero displacement.
    #[serde(skip_serializing_if = "is_zero")]
    pub min_displacement: f64,
    /// What an update whose displacement is zero (or shorter than `min_displacement`)
    /// does: `clear` (the default) leaves the cell without a target
    /// direction until a later update measures a displacement, `keep` keeps direction
    /// and μ, `random` draws a new direction uniformly (as Artistoo's re-implementation
    /// of this rule does) with μ = `restart` · μ_max.
    #[serde(skip_serializing_if = "is_default_stop")]
    pub on_stop: OnStop,
    /// μ / μ_max when a cell restarts: after `clear`, at the first update that measures a
    /// displacement again; with `random`, at the stop itself. `None` (the default):
    /// e^−ρ, the penalty of a right-angle turn.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub restart: Option<f64>,
}

/// What a zero displacement does to a motile cell's heading.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OnStop {
    /// No target direction until a displacement is measured again.
    #[default]
    Clear,
    /// Direction and μ unchanged.
    Keep,
    /// A new uniformly random direction, with μ = `restart` · μ_max.
    Random,
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_default_stop(s: &OnStop) -> bool {
    *s == OnStop::Clear
}

impl Default for PersistenceRule {
    fn default() -> Self {
        Self {
            cell_type: String::new(),
            mu_max: 0.0,
            interval_mcs: 20,
            rho: 0.0,
            retractions: false,
            lattice_positions: false,
            min_displacement: 0.0,
            on_stop: OnStop::Clear,
            restart: None,
        }
    }
}

impl PersistenceRule {
    pub(crate) fn validate(&self, k: usize, sim: &SimulationConfig) -> Result<()> {
        let at = format!("persistence[{k}]");
        let types = sim.types();
        if resolve(&types, &format!("{at}.type"), &self.cell_type)? == 0 {
            return Err(SimulationError::invalid(
                format!("{at}.type"),
                "cannot be the medium",
            ));
        }
        if sim.persistence[..k]
            .iter()
            .any(|r| r.cell_type == self.cell_type)
        {
            return Err(SimulationError::invalid(
                format!("{at}.type"),
                format!("`{}` has two persistence rows", self.cell_type),
            ));
        }
        crate::biology::finite_non_negative(&format!("{at}.mu_max"), self.mu_max)?;
        crate::biology::finite_non_negative(&format!("{at}.rho"), self.rho)?;
        crate::biology::finite_non_negative(
            &format!("{at}.min_displacement"),
            self.min_displacement,
        )?;
        if let Some(r) = self.restart
            && !(r.is_finite() && (0.0..=1.0).contains(&r))
        {
            return Err(SimulationError::invalid(
                format!("{at}.restart"),
                "must lie in [0, 1]",
            ));
        }
        if self.interval_mcs == 0 {
            return Err(SimulationError::invalid(
                format!("{at}.interval_mcs"),
                "must be at least 1",
            ));
        }
        Ok(())
    }
}
