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
/// previous polarity. Polarities start random, with μ = μ_max. A displacement shorter
/// than `min_displacement` sites (or zero) is a stop, handled by `on_stop`.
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
    /// A displacement over Δt shorter than this many sites counts as a stop, and
    /// `on_stop` applies. 0 (the default): only a zero displacement.
    #[serde(skip_serializing_if = "is_zero")]
    pub min_displacement: f64,
    /// What a polarity update does for a cell that has stopped: `keep` (the default)
    /// keeps its polarity and μ; `random` draws a polarity uniformly, with
    /// μ = `restart` · μ_max (the rule of the Artistoo re-implementation of the model).
    #[serde(skip_serializing_if = "OnStop::is_keep")]
    pub on_stop: OnStop,
    /// μ / μ_max after a random restart (`on_stop: random`), in [0, 1].
    #[serde(skip_serializing_if = "is_one")]
    pub restart: f64,
    /// Whether the displacement over Δt is taken between centres rounded down to whole
    /// sites (integer mean positions), as a C code that keeps the mean position in
    /// integers would; α still uses the exact centre. Off by default.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub whole_site_centres: bool,
}

/// What a polarity update does for a cell whose displacement is a stop.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OnStop {
    /// Polarity and μ unchanged.
    #[default]
    Keep,
    /// A new uniformly random polarity, with μ = `restart` · μ_max.
    Random,
    /// A new uniformly random polarity, with μ from the turning rule
    /// μ_max·exp(−ρ(1 − cos β)), β the angle between the new and the old polarity.
    Turn,
}

impl OnStop {
    fn is_keep(&self) -> bool {
        *self == OnStop::Keep
    }
}

fn is_zero(x: &f64) -> bool {
    *x == 0.0
}

fn is_one(x: &f64) -> bool {
    *x == 1.0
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
            min_displacement: 0.0,
            on_stop: OnStop::Keep,
            restart: 1.0,
            whole_site_centres: false,
        }
    }
}

/// The Act model of Niculescu, Textor & de Boer (2015) for one cell type: every site a
/// cell of `type` gains takes the activity `max`, which falls by one per MCS; a copy
/// from site u into site v adds −(λ/max)(GM(u) − GM(v)), GM the geometric mean of the
/// activities of a site and of its cell's sites among its bond neighbours.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ActRule {
    /// The Act type.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// λ_Act (energy units).
    pub lambda: f64,
    /// Max_Act (MCS), 1–65535.
    pub max: u32,
}

impl Default for ActRule {
    /// The amoeboid cell of the paper: λ_Act = 200, Max_Act = 20.
    fn default() -> Self {
        Self {
            cell_type: String::new(),
            lambda: 200.0,
            max: 20,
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

/// A scattered initial condition: slabs, grid-placed cells, frozen-style rods, then small
/// cubic cells at random positions, in the medium. Built from the seed; no equilibration
/// or typing.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ScatterConfig {
    /// Flat layers spanning the lattice, one cell each, placed first (a lymph-node
    /// capsule).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub slabs: Vec<SlabConfig>,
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
    /// Length (sites); 0 makes a disc (2D) or a ball (3D) of `radius`.
    pub length: f64,
    /// Whether a rod is placed only where all its sites are free (random positions are
    /// redrawn, up to 10 000 times per rod).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub separate: bool,
}

/// A layer of sites `from ≤ coordinate < from + thickness` along `axis`, spanning the
/// other axes: one cell of `type`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SlabConfig {
    /// Type of the slab.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// Axis normal to the slab.
    pub axis: LatticeAxis,
    /// First coordinate of the slab along `axis`.
    pub from: u32,
    /// Thickness (sites).
    pub thickness: u32,
}

/// A lattice axis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LatticeAxis {
    /// The x axis.
    X,
    /// The y axis.
    #[default]
    Y,
    /// The z axis.
    Z,
}

impl LatticeAxis {
    /// Index of the axis (x = 0).
    pub fn index(self) -> usize {
        match self {
            LatticeAxis::X => 0,
            LatticeAxis::Y => 1,
            LatticeAxis::Z => 2,
        }
    }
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
    /// Grid placement only: the grid boxes (indices 0…count−1, x fastest) that get a cell
    /// (empty: all of them).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub only: Vec<u32>,
    /// Grid placement only: grid boxes left empty.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub except: Vec<u32>,
}

impl Default for ScatterCellsConfig {
    fn default() -> Self {
        Self {
            cell_type: String::new(),
            count: 1,
            size: 3,
            placement: Placement::Random,
            only: Vec::new(),
            except: Vec::new(),
        }
    }
}

impl ScatterCellsConfig {
    /// Whether grid box `k` gets a cell.
    pub fn places(&self, k: u32) -> bool {
        (self.only.is_empty() || self.only.contains(&k)) && !self.except.contains(&k)
    }
}

/// Cell turnover through a tissue (Vroomans et al. 2012): a cell of a listed type that
/// has a site in the outermost layer of the lattice on the `exit` side gets target
/// area 0, shrinks and disappears; every cell that has disappeared that way is replaced
/// at once by a new cell of the same type, a cube of `entry.size` sites at a uniformly
/// random position of the entry region, on sites of the medium or of cells of the
/// `entry.into` types (each of which keeps at least one site). The number of cells
/// stays constant.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct TurnoverConfig {
    /// The types that leave and enter.
    pub types: Vec<String>,
    /// Where cells leave.
    pub exit: ExitConfig,
    /// Where new cells enter.
    pub entry: EntryConfig,
}

/// The side of the lattice where cells leave.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ExitConfig {
    /// Axis normal to the exit side (a non-periodic axis).
    pub axis: LatticeAxis,
    /// `true`: the last layer along the axis; `false`: the first.
    pub high: bool,
}

/// Where new cells enter: the box `min ≤ p < max` (per axis; z ignored in 2D).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct EntryConfig {
    /// Lower corner of the entry region.
    pub min: [u32; 3],
    /// Upper corner (exclusive).
    pub max: [u32; 3],
    /// Side of the new cell's cube.
    pub size: u32,
    /// Types whose sites a new cell may take (besides the medium).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub into: Vec<String>,
    /// Random positions tried per new cell and MCS before waiting for the next MCS.
    pub attempts: u32,
}

impl Default for EntryConfig {
    fn default() -> Self {
        Self {
            min: [0; 3],
            max: [0; 3],
            size: 3,
            into: Vec::new(),
            attempts: 1000,
        }
    }
}

/// How cells lose their response to a chemokine (Vroomans et al. 2012).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DesensitizationMechanism {
    /// Insensitive on contact with a cell of a `by` type, for `recovery_mcs` from then.
    #[default]
    Contact,
    /// Insensitive `desensitization_mcs` after first sensing the field above
    /// `threshold` at the centre, then for `recovery_mcs`.
    Gradient,
}

/// Which bonds make a contact.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ContactBonds {
    /// Face (first-order) neighbours.
    #[default]
    Face,
    /// Every bond of the Hamiltonian's neighbourhood.
    All,
}

/// Sensitivity of cells to the chemotaxis rows marked `sensitive_only`: each cell of a
/// listed type is sensitive or insensitive, and changes by `mechanism`, checked at the
/// end of every MCS. Every cell starts (and enters) sensitive.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DesensitizationConfig {
    /// The types that can lose sensitivity.
    pub types: Vec<String>,
    /// How they lose it.
    pub mechanism: DesensitizationMechanism,
    /// `contact`: the types whose contact desensitizes.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub by: Vec<String>,
    /// `contact`: the bonds that count as a contact.
    pub bonds: ContactBonds,
    /// MCS a cell stays insensitive.
    pub recovery_mcs: u32,
    /// `gradient`: MCS from first sensing the field above the threshold to losing
    /// sensitivity.
    pub desensitization_mcs: u32,
    /// `gradient`: the field sensed.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub field: String,
    /// `gradient`: the threshold.
    pub threshold: f64,
}

impl Default for DesensitizationConfig {
    fn default() -> Self {
        Self {
            types: Vec::new(),
            mechanism: DesensitizationMechanism::Contact,
            by: Vec::new(),
            bonds: ContactBonds::Face,
            recovery_mcs: 900,
            desensitization_mcs: 300,
            field: String::new(),
            threshold: 0.0,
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
    let mut act_types = [false; CellType::MAX];
    for (k, rule) in sim.act.iter().enumerate() {
        let field = format!("act[{k}]");
        let i = resolve(&types, &format!("{field}.type"), &rule.cell_type)?;
        if i == 0 {
            return Err(SimulationError::invalid(
                field,
                "the medium has no activity",
            ));
        }
        if frozen[i] {
            return Err(SimulationError::invalid(field, "cannot be a frozen type"));
        }
        if std::mem::replace(&mut act_types[i], true) {
            return Err(SimulationError::invalid(field, "lists a type twice"));
        }
        finite_non_negative(&format!("{field}.lambda"), rule.lambda)?;
        if !(1..=u16::MAX as u32).contains(&rule.max) {
            return Err(SimulationError::invalid(
                format!("{field}.max"),
                "must lie in [1, 65535]",
            ));
        }
    }
    finite_non_negative("connectivity_penalty", sim.connectivity_penalty)?;
    if sim.connectivity_penalty > 0.0 && sim.connectivity.is_empty() {
        return Err(SimulationError::invalid(
            "connectivity_penalty",
            "needs `connectivity` to list the types",
        ));
    }
    if sim.connectivity_exact {
        let problem = if sim.connectivity.is_empty() {
            Some("needs `connectivity` to list the types")
        } else if !sim.is_3d() {
            Some("is only available on 3D lattices")
        } else if sim.connectivity_strict {
            Some("excludes `connectivity_strict`")
        } else {
            None
        };
        if let Some(message) = problem {
            return Err(SimulationError::invalid("connectivity_exact", message));
        }
    }
    if sim.connectivity_faces {
        let problem = if sim.connectivity.is_empty() {
            Some("needs `connectivity` to list the types")
        } else if !sim.is_3d() {
            Some("is only available on 3D lattices")
        } else if sim.connectivity_strict || sim.connectivity_exact {
            Some("excludes `connectivity_strict` and `connectivity_exact`")
        } else {
            None
        };
        if let Some(message) = problem {
            return Err(SimulationError::invalid("connectivity_faces", message));
        }
    }
    if sim.connectivity_strict && sim.connectivity.is_empty() {
        return Err(SimulationError::invalid(
            "connectivity_strict",
            "needs `connectivity` to list the types",
        ));
    }
    if !sim.connectivity.is_empty() {
        type_mask(&types, "connectivity", &sim.connectivity)?;
        if !sim.is_3d() && sim.bond_order() < 2 {
            return Err(SimulationError::invalid(
                "connectivity",
                "needs `neighbor_order` ≥ 2 (the 8 Moore neighbours are bonds)",
            ));
        }
    }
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
        finite_non_negative("persistence.min_displacement", p.min_displacement)?;
        if !(p.restart.is_finite() && (0.0..=1.0).contains(&p.restart)) {
            return Err(SimulationError::invalid(
                "persistence.restart",
                "must lie in [0, 1]",
            ));
        }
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
    if let Some(t) = &sim.turnover {
        if t.types.is_empty() {
            return Err(SimulationError::invalid(
                "turnover.types",
                "must list at least one type",
            ));
        }
        let moving = type_mask(&types, "turnover.types", &t.types)?;
        not_frozen("turnover.types", &moving)?;
        let into = type_mask(&types, "turnover.entry.into", &t.entry.into)?;
        not_frozen("turnover.entry.into", &into)?;
        let a = t.exit.axis.index();
        let dims = [sim.width, sim.height, sim.depth];
        if (a == 2 && !sim.is_3d())
            || sim.boundary_condition.axis(a) == crate::neighborhood::BoundaryCondition::Periodic
        {
            return Err(SimulationError::invalid(
                "turnover.exit.axis",
                "must be a non-periodic axis of the lattice",
            ));
        }
        let e = &t.entry;
        let axes = if sim.is_3d() { 3 } else { 2 };
        if e.size == 0
            || e.attempts == 0
            || (0..axes).any(|k| e.min[k] + e.size > e.max[k] || e.max[k] > dims[k])
        {
            return Err(SimulationError::invalid(
                "turnover.entry",
                "needs size ≥ 1, attempts ≥ 1 and a region inside the lattice that holds a cube",
            ));
        }
    }
    if let Some(d) = &sim.desensitization {
        if d.types.is_empty() {
            return Err(SimulationError::invalid(
                "desensitization.types",
                "must list at least one type",
            ));
        }
        type_mask(&types, "desensitization.types", &d.types)?;
        match d.mechanism {
            DesensitizationMechanism::Contact => {
                if d.by.is_empty() {
                    return Err(SimulationError::invalid(
                        "desensitization.by",
                        "the contact mechanism needs the desensitizing types",
                    ));
                }
                type_mask(&types, "desensitization.by", &d.by)?;
            }
            DesensitizationMechanism::Gradient => {
                if !sim.fields.iter().any(|f| f.name == d.field) {
                    return Err(SimulationError::invalid(
                        "desensitization.field",
                        "the gradient mechanism needs one of the `fields`",
                    ));
                }
                finite_non_negative("desensitization.threshold", d.threshold)?;
            }
        }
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
        if !(r.radius.is_finite() && r.radius > 0.0 && r.length.is_finite() && r.length >= 0.0) {
            return Err(SimulationError::invalid(
                "initialization.scatter.rods",
                "radius must be > 0 and length ≥ 0",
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
    for (k, slab) in s.slabs.iter().enumerate() {
        let at = format!("initialization.scatter.slabs[{k}]");
        if resolve(types, &format!("{at}.type"), &slab.cell_type)? == 0 {
            return Err(SimulationError::invalid(
                format!("{at}.type"),
                "cannot be the medium",
            ));
        }
        let a = slab.axis.index();
        if a >= dim || slab.thickness == 0 || slab.from + slab.thickness > dims[a] {
            return Err(SimulationError::invalid(
                at,
                "must be at least one site thick and lie inside the lattice",
            ));
        }
    }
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
        if (!c.only.is_empty() || !c.except.is_empty())
            && (c.placement != Placement::Grid
                || c.only.iter().chain(&c.except).any(|&i| i >= c.count))
        {
            return Err(SimulationError::invalid(
                format!("{at}.only/except"),
                "select grid boxes 0…count−1 of a grid placement",
            ));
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
