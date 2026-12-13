//! Configuration of the immune-cell blocks after J. B. Beltman, A. F. M. Marée &
//! R. J. de Boer, *Immunology and Cell Biology* **85**, 306 (2007): frozen cell types
//! (a static reticular network), a scattered initial condition of rods and small blocks,
//! persistent T-cell motility with stop signals, and dendritic cells whose dendrites are
//! driven by actin bundles. The model parts live in `model/motility.rs`; see
//! `docs/mathematical-model.md` §17 and `docs/plans/t-cell-dc-interactions.md`.

use serde::{Deserialize, Serialize};

use crate::biology::{finite_non_negative, resolve};
use crate::cell::{CellType, CellTypes};
use crate::config::SimulationConfig;
use crate::error::{Result, SimulationError};

/// Persistent motility: a copy that extends a cell of a listed type into a site adds
/// ΔH = −μ cos α, with α the angle between the cell's polarity and the vector from the
/// cell's centre of mass to the site (Beltman et al. 2007, eq. 2). Every `interval_mcs`
/// the polarity becomes the cell's displacement over the period, and the directional
/// propensity μ = μ_max·exp(−ρ(1 − cos β)), β the angle between that displacement and the
/// previous polarity. Polarities start random, with μ = μ_max.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PersistenceConfig {
    /// The persistent types.
    pub types: Vec<String>,
    /// μ_max (energy units).
    pub max_propensity: f64,
    /// ρ: how fast μ falls with the turning angle.
    pub decay: f64,
    /// Δt: MCS between polarity updates.
    pub interval_mcs: u32,
    /// Whether a copy that takes a site from a persistent cell also adds +μ cos α for
    /// that cell (retraction at its rear is favoured). Off by default: the paper
    /// describes extensions only.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub retraction: bool,
    /// Stop signals (`None`: none).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stop: Option<StopSignalConfig>,
}

impl Default for PersistenceConfig {
    /// The values of Beltman et al. (2007): μ_max = 6000, ρ = 3, Δt = 20 MCS.
    fn default() -> Self {
        Self {
            types: Vec::new(),
            max_propensity: 6000.0,
            decay: 3.0,
            interval_mcs: 20,
            retraction: false,
            stop: None,
        }
    }
}

/// Stop signals: a cell of one of `types` that shares a face with a cell of one of `by`
/// has μ = 0. When the last such contact breaks, its polarity and μ are set from its
/// displacement since the last polarity update, by the rule of [`PersistenceConfig`].
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct StopSignalConfig {
    /// The receiving types (persistent types).
    pub types: Vec<String>,
    /// The signalling types.
    pub by: Vec<String>,
    /// Whether contacts are checked only at the polarity updates (every `interval_mcs`)
    /// instead of every MCS: a cell is stopped from an update at which it touches a
    /// signalling cell to the first update at which it does not, and then moves on with
    /// the polarity and μ that update gave it.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub at_updates: bool,
    /// Whether a stopped cell is passive under [`PersistenceConfig::retraction`]: a copy
    /// that gives a site to a stopped cell adds no +μ cos α for the cell losing it, so
    /// migrating neighbours do not draw a stopped cell along behind them.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub passive: bool,
}

/// Where new actin bundles start.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DendriteAnchor {
    /// Around the cell's centre of mass at t = 0: the cell keeps its mean position.
    #[default]
    Initial,
    /// Around the cell's current centre of mass: the cell can drift. Needs cells
    /// smaller than half the lattice along every periodic axis.
    Current,
}

impl DendriteAnchor {
    fn is_initial(&self) -> bool {
        *self == DendriteAnchor::Initial
    }
}

/// Which sites of a dendritic cell its bundles protect from being taken.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DendriteProtection {
    /// The sites of the cell in the 3^d box of one of its bundle sites.
    #[default]
    Box,
    /// The bundle sites and the sites of the cell that share a face with one.
    Face,
}

impl DendriteProtection {
    fn is_box(&self) -> bool {
        *self == DendriteProtection::Box
    }
}

/// Dendrites driven by straight actin bundles. Each cell of a listed type has `bundles`
/// bundles. A bundle starts at a site of its cell drawn in the cube of half-width
/// `start_half_width` around the anchor, in a random direction. Each MCS it extends one
/// site along that direction if the site belongs to its cell. It starts retracting after
/// `max_failures` failed extensions in a row, when the next site belongs to one of
/// `stop_types`, or `max_growth_mcs` after it started; it then loses its last site with
/// probability `retraction_probability` per MCS and starts again once empty. A copy of a
/// cell into a site of the 3×3×3 box around one of its bundle sites adds
/// −`extension_energy`, and no copy may take a site of the cell in such a box (with
/// `protection: face`, a bundle site or a site of the cell sharing a face with one).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DendritesConfig {
    /// The dendritic types.
    pub types: Vec<String>,
    /// N_bundles per cell.
    pub bundles: u32,
    /// E_extend.
    pub extension_energy: f64,
    /// MCS after which a growing bundle retracts.
    pub max_growth_mcs: u32,
    /// Failed extensions in a row after which a bundle retracts.
    pub max_failures: u32,
    /// p_retr: probability per MCS that a retracting bundle loses a site.
    pub retraction_probability: f64,
    /// Types a bundle cannot grow into: it retracts when it meets one.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub stop_types: Vec<String>,
    /// Where new bundles start.
    #[serde(skip_serializing_if = "DendriteAnchor::is_initial")]
    pub anchor: DendriteAnchor,
    /// Half-width of the start cube (2: a cube of 5 sites a side).
    pub start_half_width: u32,
    /// Slower retraction of bundles that touch cells of given types (`None`: none).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub contact: Option<DendriteContactConfig>,
    /// The sites a copy may not take from the cell.
    #[serde(skip_serializing_if = "DendriteProtection::is_box")]
    pub protection: DendriteProtection,
}

impl Default for DendritesConfig {
    /// The values of Beltman et al. (2007).
    fn default() -> Self {
        Self {
            types: Vec::new(),
            bundles: 40,
            extension_energy: 20_000.0,
            max_growth_mcs: 150,
            max_failures: 20,
            retraction_probability: 0.1,
            stop_types: Vec::new(),
            anchor: DendriteAnchor::Initial,
            start_half_width: 2,
            contact: None,
            protection: DendriteProtection::Box,
        }
    }
}

/// A retracting bundle of a cell of `types` (all dendritic types when empty) uses
/// `retraction_probability` instead of the default while it senses a cell of one of
/// `with`: a site of such a cell within Chebyshev distance `reach` of one of its sites,
/// or, with `face`, a site of such a cell sharing a face with the bundle's membrane (a
/// site of the dendritic cell in the 3^d box of one of its sites).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DendriteContactConfig {
    /// The sensed types.
    pub with: Vec<String>,
    /// The sensing dendritic types (empty: all).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub types: Vec<String>,
    /// p_retr,sp.
    pub retraction_probability: f64,
    /// Chebyshev distance from a bundle site.
    pub reach: u32,
    /// Sense through face contacts with the bundle's membrane instead (`reach` unused).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub face: bool,
}

impl Default for DendriteContactConfig {
    fn default() -> Self {
        Self {
            with: Vec::new(),
            types: Vec::new(),
            retraction_probability: 0.1,
            reach: 2,
            face: false,
        }
    }
}

/// A scattered initial condition: frozen-style rods, then small cubic cells at random
/// (or grid) positions, in the medium. Built from the seed; no equilibration or typing.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ScatterConfig {
    /// Cylindrical rods, one cell each (`None`: none).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rods: Option<RodsConfig>,
    /// Groups of cubic cells, placed in list order (grid groups before the rods).
    pub cells: Vec<ScatterCellsConfig>,
}

/// Rods of random orientation and position: the sites within `radius` of the axis of a
/// segment of `length`. A site claimed by an earlier rod stays with it.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RodsConfig {
    /// Type of the rods.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// Number of rods.
    pub count: u32,
    /// Radius (sites).
    pub radius: f64,
    /// Length (sites).
    pub length: f64,
}

/// How a group of cells is placed.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Placement {
    /// Uniformly random positions in the medium (no overlap).
    #[default]
    Random,
    /// On a regular grid of k cells per axis (count = k^dimension).
    Grid,
}

impl Placement {
    fn is_random(&self) -> bool {
        *self == Placement::Random
    }
}

/// A group of cubic cells of one type.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ScatterCellsConfig {
    /// Type of the cells.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// Number of cells.
    pub count: u32,
    /// Side of each cube (sites).
    pub size: u32,
    /// Placement.
    #[serde(skip_serializing_if = "Placement::is_random")]
    pub placement: Placement,
}

impl Default for ScatterCellsConfig {
    fn default() -> Self {
        Self {
            cell_type: String::new(),
            count: 1,
            size: 3,
            placement: Placement::Random,
        }
    }
}

/// Resolves a list of cell-type names (not the medium) into a mask.
pub(crate) fn type_mask(
    types: &CellTypes,
    field: &str,
    names: &[String],
) -> Result<[bool; CellType::MAX]> {
    let mut mask = [false; CellType::MAX];
    for name in names {
        let i = resolve(types, field, name)?;
        if i == 0 {
            return Err(SimulationError::invalid(field, "cannot list the medium"));
        }
        mask[i] = true;
    }
    Ok(mask)
}

fn probability(field: &str, p: f64) -> Result<()> {
    if (0.0..=1.0).contains(&p) {
        Ok(())
    } else {
        Err(SimulationError::invalid(field, "must lie in [0, 1]"))
    }
}

/// Validates `frozen`, `persistence`, `dendrites` and `initialization.scatter`.
pub(crate) fn validate(sim: &SimulationConfig) -> Result<()> {
    let types = sim.types();
    let frozen = type_mask(&types, "frozen", &sim.frozen)?;
    let not_frozen = |field: &str, mask: &[bool; CellType::MAX]| {
        if mask.iter().zip(&frozen).any(|(a, b)| *a && *b) {
            Err(SimulationError::invalid(field, "cannot list a frozen type"))
        } else {
            Ok(())
        }
    };
    if let Some(p) = &sim.persistence {
        if p.types.is_empty() {
            return Err(SimulationError::invalid(
                "persistence.types",
                "must list at least one type",
            ));
        }
        let persistent = type_mask(&types, "persistence.types", &p.types)?;
        not_frozen("persistence.types", &persistent)?;
        finite_non_negative("persistence.max_propensity", p.max_propensity)?;
        finite_non_negative("persistence.decay", p.decay)?;
        if p.interval_mcs == 0 {
            return Err(SimulationError::invalid(
                "persistence.interval_mcs",
                "must be at least 1",
            ));
        }
        if let Some(stop) = &p.stop {
            let receivers = type_mask(&types, "persistence.stop.types", &stop.types)?;
            if stop.types.is_empty() || stop.by.is_empty() {
                return Err(SimulationError::invalid(
                    "persistence.stop",
                    "needs `types` and `by`",
                ));
            }
            if receivers.iter().zip(&persistent).any(|(r, p)| *r && !*p) {
                return Err(SimulationError::invalid(
                    "persistence.stop.types",
                    "must be persistent types",
                ));
            }
            type_mask(&types, "persistence.stop.by", &stop.by)?;
            if stop.passive && !p.retraction {
                return Err(SimulationError::invalid(
                    "persistence.stop.passive",
                    "needs `persistence.retraction`",
                ));
            }
        }
    }
    if let Some(d) = &sim.dendrites {
        if d.types.is_empty() {
            return Err(SimulationError::invalid(
                "dendrites.types",
                "must list at least one type",
            ));
        }
        let dendritic = type_mask(&types, "dendrites.types", &d.types)?;
        not_frozen("dendrites.types", &dendritic)?;
        if !(1..=1000).contains(&d.bundles) {
            return Err(SimulationError::invalid(
                "dendrites.bundles",
                "must lie in [1, 1000]",
            ));
        }
        finite_non_negative("dendrites.extension_energy", d.extension_energy)?;
        if d.max_growth_mcs == 0 || d.max_failures == 0 {
            return Err(SimulationError::invalid(
                "dendrites.max_growth_mcs/max_failures",
                "must be at least 1",
            ));
        }
        probability("dendrites.retraction_probability", d.retraction_probability)?;
        let stops = type_mask(&types, "dendrites.stop_types", &d.stop_types)?;
        if stops.iter().zip(&dendritic).any(|(a, b)| *a && *b) {
            return Err(SimulationError::invalid(
                "dendrites.stop_types",
                "cannot list a dendritic type",
            ));
        }
        let min_side = [sim.width, sim.height, sim.depth]
            .into_iter()
            .filter(|&n| n > 1)
            .min()
            .unwrap_or(1);
        if 2 * d.start_half_width + 1 > min_side {
            return Err(SimulationError::invalid(
                "dendrites.start_half_width",
                "the start cube must fit in the lattice",
            ));
        }
        if let Some(c) = &d.contact {
            if c.with.is_empty() {
                return Err(SimulationError::invalid(
                    "dendrites.contact.with",
                    "must list at least one type",
                ));
            }
            type_mask(&types, "dendrites.contact.with", &c.with)?;
            let sensing = type_mask(&types, "dendrites.contact.types", &c.types)?;
            if sensing.iter().zip(&dendritic).any(|(s, d)| *s && !*d) {
                return Err(SimulationError::invalid(
                    "dendrites.contact.types",
                    "must be dendritic types",
                ));
            }
            probability(
                "dendrites.contact.retraction_probability",
                c.retraction_probability,
            )?;
            if !(1..=5).contains(&c.reach) {
                return Err(SimulationError::invalid(
                    "dendrites.contact.reach",
                    "must lie in [1, 5]",
                ));
            }
        }
    }
    if let Some(s) = &sim.initialization.scatter {
        validate_scatter(sim, s, &types)?;
    }
    Ok(())
}

fn validate_scatter(sim: &SimulationConfig, s: &ScatterConfig, types: &CellTypes) -> Result<()> {
    if sim.initialization.pif.is_some() {
        return Err(SimulationError::invalid(
            "initialization.scatter",
            "cannot be combined with initialization.pif",
        ));
    }
    if sim.morphogenesis.is_some() {
        return Err(SimulationError::invalid(
            "initialization.scatter",
            "cannot be combined with morphogenesis",
        ));
    }
    if let Some(r) = &s.rods {
        if resolve(types, "initialization.scatter.rods.type", &r.cell_type)? == 0 {
            return Err(SimulationError::invalid(
                "initialization.scatter.rods.type",
                "cannot be the medium",
            ));
        }
        if !(r.radius.is_finite() && r.radius > 0.0 && r.length.is_finite() && r.length > 0.0) {
            return Err(SimulationError::invalid(
                "initialization.scatter.rods",
                "radius and length must be > 0",
            ));
        }
        if r.radius + r.length > 1000.0 {
            return Err(SimulationError::invalid(
                "initialization.scatter.rods",
                "radius + length must be at most 1000 sites",
            ));
        }
    }
    let dims = [sim.width, sim.height, sim.depth];
    let dim = if sim.is_3d() { 3 } else { 2 };
    for (k, c) in s.cells.iter().enumerate() {
        let at = format!("initialization.scatter.cells[{k}]");
        if resolve(types, &format!("{at}.type"), &c.cell_type)? == 0 {
            return Err(SimulationError::invalid(
                format!("{at}.type"),
                "cannot be the medium",
            ));
        }
        if c.count == 0 {
            return Err(SimulationError::invalid(
                format!("{at}.count"),
                "must be at least 1",
            ));
        }
        if c.size == 0 || dims[..dim].iter().any(|&n| c.size > n) {
            return Err(SimulationError::invalid(
                format!("{at}.size"),
                "must lie in [1, the lattice side]",
            ));
        }
        if c.placement == Placement::Grid {
            let k = grid_side(c.count, dim as u32);
            if k.is_none_or(|k| dims[..dim].iter().any(|&n| k * c.size > n)) {
                return Err(SimulationError::invalid(
                    format!("{at}.count"),
                    "grid placement needs count = k^dimension cells that fit side by side",
                ));
            }
        }
    }
    Ok(())
}

/// k with k^dim = count, if any.
pub(crate) fn grid_side(count: u32, dim: u32) -> Option<u32> {
    let power = |k: u32| (k as u64).pow(dim);
    (1..=count)
        .find(|&k| power(k) >= count as u64)
        .filter(|&k| power(k) == count as u64)
}
