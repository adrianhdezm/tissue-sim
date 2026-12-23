//! Configuration of cell biology beyond the morphogenesis extension: per-type physics
//! (volume and temperature), cell death and apoptosis, diffusing fields, behaviour read
//! from the fields (growth, type changes, division), elastic links and chemotaxis.
//!
//! These blocks follow CompuCell3D's plugins and steppables as Shirinifard et al. (2009,
//! *PLoS ONE* 4, e7190, Code S1) use them; `docs/plans/cell-death-and-tumour-growth.md`
//! §2.7 lists the CompuCell3D semantics each one reproduces. Every block is optional and
//! absent by default: a project without them runs exactly as before.

use serde::{Deserialize, Serialize};

use crate::cell::{CellType, CellTypes};
use crate::error::{Result, SimulationError};
use crate::type_map::{TypeMap, TypeValues};

/// Volume constraint with a strength per cell type and a real-valued target per cell
/// (CompuCell3D's `VolumeLocalFlex`): H gains Σ_σ λ(τ_σ)·(a_σ − A_σ)². Each cell's target
/// starts at its type's `target_cell_areas` value and then changes with growth, death and
/// division. With this block the core area term is off (λ_area acts as 0).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct VolumeConstraintConfig {
    /// λ per cell type (≥ 0); unlisted types have none.
    pub lambda: TypeValues,
}

/// How the cells of a dying type lose volume.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DeathRule {
    /// Target volume lost per step (sites, ≥ 0).
    pub shrink_per_mcs: f64,
    /// Lowest target volume; `None` (the default, as in CompuCell3D): no floor, so the
    /// target keeps falling below zero until the cell is gone.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub floor: Option<f64>,
    /// The rule applies in the MCS whose index, counted from 0, is a multiple of this
    /// (CompuCell3D's steppable frequency).
    #[serde(skip_serializing_if = "is_one")]
    pub interval_mcs: u64,
}

impl Default for DeathRule {
    fn default() -> Self {
        Self {
            shrink_per_mcs: 0.0,
            floor: None,
            interval_mcs: 1,
        }
    }
}

/// Random death: every MCS, each live cell of type `from` turns into `to` with the given
/// probability.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ApoptosisRule {
    /// Type of the cells at risk.
    pub from: String,
    /// Type they turn into (usually a dying type).
    pub to: String,
    /// Probability per cell per MCS, in [0, 1].
    pub probability: f64,
}

/// Index of a type name, the medium included (`medium` is 0).
pub(crate) fn type_index(types: &CellTypes, name: &str) -> Option<usize> {
    if name == "medium" {
        Some(0)
    } else {
        types.id(name).map(CellType::index)
    }
}

fn unknown_type(field: &str, name: &str, types: &CellTypes) -> SimulationError {
    SimulationError::invalid(
        field,
        format!(
            "`{name}` is not a cell type (declared: medium, {})",
            types.names().join(", ")
        ),
    )
}

/// Resolves a type name (the medium included) or fails with a message about `field`.
pub(crate) fn resolve(types: &CellTypes, field: &str, name: &str) -> Result<usize> {
    type_index(types, name).ok_or_else(|| unknown_type(field, name, types))
}

/// Values of the listed types only, indexed by type (`None` for unlisted types).
pub(crate) fn listed<T: Copy + Default + PartialEq>(
    map: &TypeMap<T>,
    types: &CellTypes,
) -> [Option<T>; CellType::MAX] {
    let mut out = [None; CellType::MAX];
    for (name, value) in map.entries() {
        if let Some(i) = type_index(types, name) {
            out[i] = Some(*value);
        }
    }
    out
}

pub(crate) fn finite_non_negative(field: &str, value: f64) -> Result<()> {
    if value.is_finite() && value >= 0.0 {
        Ok(())
    } else {
        Err(SimulationError::invalid(
            field,
            "must be a finite number ≥ 0",
        ))
    }
}

impl DeathRule {
    pub(crate) fn validate(&self, field: &str) -> Result<()> {
        finite_non_negative(&format!("{field}.shrink_per_mcs"), self.shrink_per_mcs)?;
        if self.interval_mcs == 0 {
            return Err(SimulationError::invalid(
                format!("{field}.interval_mcs"),
                "must be at least 1",
            ));
        }
        if self.floor.is_some_and(|f| !f.is_finite()) {
            return Err(SimulationError::invalid(
                format!("{field}.floor"),
                "must be finite",
            ));
        }
        Ok(())
    }
}

/// Observables of the biology blocks, as named values in a fixed order (one CSV column
/// each). Present only when a biology block is configured.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct BiologyMeasurements {
    /// `(name, value)` pairs:
    ///
    /// * `mcs`;
    /// * `cells_<type>` and `volume_<type>`: live cells of each type and the sites they
    ///   occupy;
    /// * `deaths` (cells that turned into a dying type), `apoptoses`, `disappeared`
    ///   (cells with no site left);
    /// * further columns of the blocks that are configured.
    pub values: Vec<(String, f64)>,
}

impl BiologyMeasurements {
    /// The value of a column, if present.
    pub fn get(&self, name: &str) -> Option<f64> {
        self.values.iter().find(|(n, _)| n == name).map(|(_, v)| *v)
    }

    /// Column names, comma-separated.
    pub fn csv_header(&self) -> String {
        let names: Vec<&str> = self.values.iter().map(|(n, _)| n.as_str()).collect();
        names.join(",")
    }

    /// Values, comma-separated (shortest round-trip form).
    pub fn csv_row(&self) -> String {
        let values: Vec<String> = self.values.iter().map(|(_, v)| format!("{v}")).collect();
        values.join(",")
    }

    pub(crate) fn push(&mut self, name: impl Into<String>, value: f64) {
        self.values.push((name.into(), value));
    }
}

/// Uptake of a field by a cell type, per site per MCS: `relative · c`, at most `max`
/// (CompuCell3D's `Uptake` with `MaxUptake` and `RelativeUptakeRate`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct UptakeConfig {
    /// Largest uptake per site per MCS (≥ 0).
    pub max: f64,
    /// Fraction of the value taken up per MCS, below `max` (in [0, 1]).
    pub relative: f64,
}

/// How a field diffuses. Written as a map with one key, `kernel` or `explicit`
/// (`{kernel: {order: 35, coarse_grain: 3}}`).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "SolverRepr", into = "SolverRepr")]
pub enum FieldSolverConfig {
    /// CompuCell3D's `KernelDiffusionSolver`: one convolution per MCS on blocks of
    /// `coarse_grain` sites per axis, over the first `order` distance shells. Every axis
    /// must be periodic and divisible by `coarse_grain`.
    Kernel {
        /// Number of distance shells of the kernel (CompuCell3D's `Kernel`).
        order: u32,
        /// Block size per axis (CompuCell3D's `CoarseGrainFactor`).
        coarse_grain: u32,
    },
    /// CompuCell3D's `FlexibleDiffusionSolverFE`: forward-Euler steps with the face
    /// neighbours, `steps_per_mcs` per MCS (each with its own secretion).
    Explicit {
        /// Steps per MCS (CompuCell3D's `ExtraTimesPerMC` + 1).
        steps_per_mcs: u32,
    },
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct KernelRepr {
    order: u32,
    coarse_grain: u32,
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ExplicitRepr {
    steps_per_mcs: u32,
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SolverRepr {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    kernel: Option<KernelRepr>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    explicit: Option<ExplicitRepr>,
}

impl TryFrom<SolverRepr> for FieldSolverConfig {
    type Error = String;
    fn try_from(r: SolverRepr) -> std::result::Result<Self, String> {
        match (r.kernel, r.explicit) {
            (Some(k), None) => Ok(Self::Kernel {
                order: k.order,
                coarse_grain: k.coarse_grain,
            }),
            (None, Some(e)) => Ok(Self::Explicit {
                steps_per_mcs: e.steps_per_mcs,
            }),
            _ => Err("a solver is either `kernel` or `explicit`".into()),
        }
    }
}

impl From<FieldSolverConfig> for SolverRepr {
    fn from(s: FieldSolverConfig) -> Self {
        match s {
            FieldSolverConfig::Kernel {
                order,
                coarse_grain,
            } => Self {
                kernel: Some(KernelRepr {
                    order,
                    coarse_grain,
                }),
                explicit: None,
            },
            FieldSolverConfig::Explicit { steps_per_mcs } => Self {
                kernel: None,
                explicit: Some(ExplicitRepr { steps_per_mcs }),
            },
        }
    }
}

impl Default for FieldSolverConfig {
    fn default() -> Self {
        Self::Explicit { steps_per_mcs: 1 }
    }
}

/// Secretion by the cells of one type at the sites that touch a cell of another type
/// (CompuCell3D's `SecretionOnContact`), added to any constant `secretion` of that type.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ContactSecretion {
    /// The secreting type.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// The neighbour types that switch the secretion on (the medium included).
    pub with: Vec<String>,
    /// Added per site per MCS (or per explicit step), as `secretion` is.
    pub rate: f64,
}

/// A term `coefficient · c_field` added to this field at every site, once per explicit
/// step (CompuCell3D's `CouplingTerm`). The other field's values are read once, at the
/// start of this field's MCS.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CouplingTerm {
    /// The field read (one of the `fields`, not this one).
    pub field: String,
    /// The coefficient (any sign).
    pub coefficient: f64,
}

/// A diffusing field (see `model/fields.rs` for the order of operations).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FieldConfig {
    /// Name, used by the behaviour rules, chemotaxis and the outputs.
    pub name: String,
    /// Solver.
    pub solver: FieldSolverConfig,
    /// Diffusion constant D (sites² per MCS).
    pub diffusion: f64,
    /// Decay per MCS (explicit: fraction lost per step; kernel: factor exp(−decay)).
    #[serde(skip_serializing_if = "is_zero")]
    pub decay: f64,
    /// Value of every site at t = 0.
    #[serde(skip_serializing_if = "is_zero")]
    pub initial: f64,
    /// Added at t = 0 to the value of the site at (x, y, z): s_x·x + s_y·y + s_z·z, a
    /// linear profile (with no diffusion, decay or source it stays fixed: the prescribed
    /// gradient of Niculescu et al. 2015).
    #[serde(skip_serializing_if = "is_zero3")]
    pub initial_slope: [f64; 3],
    /// Sites of these types (the medium included) are held at the value (CompuCell3D's
    /// `ConstantConcentration`).
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub fixed: TypeValues,
    /// Added per site per MCS (or per explicit step) by type.
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub secretion: TypeValues,
    /// Secretion switched on by contact with another type.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub secretion_on_contact: Vec<ContactSecretion>,
    /// Uptake by type.
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub uptake: TypeMap<UptakeConfig>,
    /// Whether the sources (secretion, contact secretion and uptake) are applied once
    /// per MCS instead of once per solver step. CompuCell3D's `Secretion` *plugin* runs
    /// once per MCS whatever the solver does, while the `SecretionData` of a solver's
    /// field runs in every solver call: with several calls per MCS the two differ by
    /// that factor.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub secretion_once_per_mcs: bool,
    /// Types in which the field does not decay (explicit solver).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub no_decay_in: Vec<String>,
    /// Types the field does not diffuse to or from (explicit solver, CompuCell3D's
    /// `DoNotDiffuseTo`): their sites keep their value, and a face to one of them carries
    /// no flux, like a no-flux edge.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub no_diffuse_to: Vec<String>,
    /// Terms from other fields added at every site (explicit solver).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub coupling: Vec<CouplingTerm>,
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

fn is_zero3(v: &[f64; 3]) -> bool {
    v.iter().all(|&x| x == 0.0)
}

/// Names that the morphogenesis fields use.
const RESERVED_FIELD_NAMES: [&str; 3] = ["activator", "inhibitor", "sam"];

impl FieldConfig {
    pub(crate) fn validate(&self, k: usize, sim: &crate::config::SimulationConfig) -> Result<()> {
        let field = format!("fields[{k}]");
        let types = sim.types();
        if self.name.is_empty() || RESERVED_FIELD_NAMES.contains(&self.name.as_str()) {
            return Err(SimulationError::invalid(
                format!("{field}.name"),
                "must be non-empty and not activator, inhibitor or sam",
            ));
        }
        finite_non_negative(&format!("{field}.diffusion"), self.diffusion)?;
        finite_non_negative(&format!("{field}.decay"), self.decay)?;
        if !self.initial.is_finite() || self.initial_slope.iter().any(|x| !x.is_finite()) {
            return Err(SimulationError::invalid(
                format!("{field}.initial"),
                "must be finite",
            ));
        }
        for (name, v) in self.fixed.entries().iter().chain(self.secretion.entries()) {
            resolve(&types, &field, name)?;
            if !v.is_finite() {
                return Err(SimulationError::invalid(field, "values must be finite"));
            }
        }
        for (name, u) in self.uptake.entries() {
            resolve(&types, &format!("{field}.uptake"), name)?;
            finite_non_negative(&format!("{field}.uptake.{name}.max"), u.max)?;
            if !(0.0..=1.0).contains(&u.relative) {
                return Err(SimulationError::invalid(
                    format!("{field}.uptake.{name}.relative"),
                    "must lie in [0, 1]",
                ));
            }
        }
        for name in &self.no_decay_in {
            resolve(&types, &format!("{field}.no_decay_in"), name)?;
        }
        for name in &self.no_diffuse_to {
            resolve(&types, &format!("{field}.no_diffuse_to"), name)?;
        }
        for (k, s) in self.secretion_on_contact.iter().enumerate() {
            let at = format!("{field}.secretion_on_contact[{k}]");
            if resolve(&types, &format!("{at}.type"), &s.cell_type)? == 0 {
                return Err(SimulationError::invalid(
                    format!("{at}.type"),
                    "the medium does not secrete",
                ));
            }
            if s.with.is_empty() {
                return Err(SimulationError::invalid(
                    format!("{at}.with"),
                    "must list at least one type",
                ));
            }
            for name in &s.with {
                resolve(&types, &format!("{at}.with"), name)?;
            }
            if !s.rate.is_finite() {
                return Err(SimulationError::invalid(
                    format!("{at}.rate"),
                    "must be finite",
                ));
            }
        }
        for (k, c) in self.coupling.iter().enumerate() {
            let at = format!("{field}.coupling[{k}]");
            if c.field == self.name || !sim.fields.iter().any(|f| f.name == c.field) {
                return Err(SimulationError::invalid(
                    format!("{at}.field"),
                    format!("`{}` is not one of the other `fields`", c.field),
                ));
            }
            if !c.coefficient.is_finite() {
                return Err(SimulationError::invalid(
                    format!("{at}.coefficient"),
                    "must be finite",
                ));
            }
        }
        if (!self.no_diffuse_to.is_empty() || !self.coupling.is_empty())
            && matches!(self.solver, FieldSolverConfig::Kernel { .. })
        {
            return Err(SimulationError::invalid(
                format!("{field}.solver"),
                "`no_diffuse_to` and `coupling` need the explicit solver",
            ));
        }
        let dim = if sim.is_3d() { 3.0 } else { 2.0 };
        match self.solver {
            FieldSolverConfig::Explicit { steps_per_mcs } => {
                if steps_per_mcs == 0 {
                    return Err(SimulationError::invalid(
                        format!("{field}.solver.explicit.steps_per_mcs"),
                        "must be at least 1",
                    ));
                }
                // A forward-Euler step keeps the field non-negative and stable only if
                // the weight of a site's own value, 1 − 2·dim·D − decay, is ≥ 0. (With
                // 2·dim·D = 1 and any decay, the checkerboard mode grows without bound.)
                if self.diffusion * 2.0 * dim + self.decay > 1.0 {
                    return Err(SimulationError::invalid(
                        format!("{field}.diffusion"),
                        format!(
                            "the explicit solver is unstable unless {}·D + decay ≤ 1 per step",
                            2.0 * dim
                        ),
                    ));
                }
                if self.decay >= 1.0 {
                    return Err(SimulationError::invalid(
                        format!("{field}.decay"),
                        "the explicit solver needs decay < 1 per step",
                    ));
                }
            }
            FieldSolverConfig::Kernel {
                order,
                coarse_grain,
            } => {
                if !(1..=200).contains(&order) {
                    return Err(SimulationError::invalid(
                        format!("{field}.solver.kernel.order"),
                        "must lie in [1, 200]",
                    ));
                }
                if self.diffusion <= 0.0 {
                    return Err(SimulationError::invalid(
                        format!("{field}.diffusion"),
                        "the kernel solver needs D > 0",
                    ));
                }
                let b = sim.boundary_condition;
                let dims = [
                    ("width", sim.width, b.x),
                    ("height", sim.height, b.y),
                    ("depth", sim.depth, b.z),
                ];
                for (axis, n, condition) in dims {
                    if n == 1 {
                        continue;
                    }
                    if condition != crate::neighborhood::BoundaryCondition::Periodic {
                        return Err(SimulationError::invalid(
                            format!("{field}.solver"),
                            "the kernel solver needs periodic boundaries on every axis",
                        ));
                    }
                    if coarse_grain == 0 || n % coarse_grain != 0 {
                        return Err(SimulationError::invalid(
                            format!("{field}.solver.kernel.coarse_grain"),
                            format!(
                                "must divide every lattice dimension, but the {axis} {n} is \
                                 not a multiple of {coarse_grain} (field `{}`)",
                                self.name
                            ),
                        ));
                    }
                }
            }
        }
        Ok(())
    }
}

/// A condition on the value of a field at the site nearest a cell's centre of mass: the
/// value of `field`, plus the values of the fields of `plus` at the same site, must lie
/// above `above` and below `below` (both bounds strict; either may be left out).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FieldLevel {
    /// The field read.
    pub field: String,
    /// Fields whose values are added to it (the sum of two VEGF isoforms, say).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub plus: Vec<String>,
    /// The rule applies where the sum is > `above`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub above: Option<f64>,
    /// The rule applies where the sum is < `below`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub below: Option<f64>,
}

/// A condition on a cell's common surface with the cells of the listed types, counted
/// over face neighbours (CompuCell3D's `NeighborTracker` `commonSurfaceArea`). With
/// `free`, the quantity is the cell's whole surface (the medium included) minus that
/// common surface, i.e. the surface free of those types.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ContactCondition {
    /// The neighbour types that count.
    pub with: Vec<String>,
    /// The rule applies while the quantity is > `above`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub above: Option<f64>,
    /// The rule applies while the quantity is < `below`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub below: Option<f64>,
    /// Measure the surface free of `with` instead of the common surface with it.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub free: bool,
}

impl ContactCondition {
    pub(crate) fn validate(&self, at: &str, types: &CellTypes) -> Result<()> {
        if self.with.is_empty() {
            return Err(SimulationError::invalid(
                format!("{at}.with"),
                "must list at least one type",
            ));
        }
        for name in &self.with {
            resolve(types, &format!("{at}.with"), name)?;
        }
        if self.above.is_none() && self.below.is_none() {
            return Err(SimulationError::invalid(
                at,
                "needs a bound, `above` or `below`",
            ));
        }
        for (name, v) in [("above", self.above), ("below", self.below)] {
            if v.is_some_and(|v| !v.is_finite()) {
                return Err(SimulationError::invalid(
                    format!("{at}.{name}"),
                    "must be finite",
                ));
            }
        }
        Ok(())
    }
}

impl FieldLevel {
    pub(crate) fn validate(&self, at: &str, sim: &crate::config::SimulationConfig) -> Result<()> {
        for name in std::iter::once(&self.field).chain(&self.plus) {
            if !sim.fields.iter().any(|f| f.name == *name) {
                return Err(SimulationError::invalid(
                    format!("{at}.field"),
                    format!("`{name}` is not one of the `fields`"),
                ));
            }
        }
        if self.above.is_none() && self.below.is_none() {
            return Err(SimulationError::invalid(
                at,
                "needs a bound, `above` or `below`",
            ));
        }
        for (name, v) in [("above", self.above), ("below", self.below)] {
            if v.is_some_and(|v| !v.is_finite()) {
                return Err(SimulationError::invalid(
                    format!("{at}.{name}"),
                    "must be finite",
                ));
            }
        }
        Ok(())
    }
}

/// A random type change of the cells that meet its conditions: every cell of a `from`
/// type draws one uniform and changes to `to` below `probability`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RandomChange {
    /// The types at risk.
    pub from: Vec<String>,
    /// The type they turn into.
    pub to: String,
    /// Probability per cell per step of the behaviour, in [0, 1].
    pub probability: f64,
    /// Field conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub conditions: Vec<FieldLevel>,
    /// Contact conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub contacts: Vec<ContactCondition>,
}

/// Secretion into the sites around a cell that meets its conditions (CompuCell3D's
/// `secreteOutsideCellAtBoundary`): `rate` is added to every site outside the cell that
/// shares a face with it, once per step of the behaviour.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct BoundarySecretion {
    /// The secreting types.
    pub types: Vec<String>,
    /// The field secreted.
    pub field: String,
    /// Added to each site around the cell.
    pub rate: f64,
    /// Field conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub conditions: Vec<FieldLevel>,
    /// Contact conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub contacts: Vec<ContactCondition>,
}

/// A daughter type taken instead of the rule's `daughter`, with a probability and
/// conditions read at the daughter's centre of mass.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct AlternativeDaughter {
    /// The type taken.
    pub to: String,
    /// Probability per division, in [0, 1].
    pub probability: f64,
    /// Field conditions at the daughter's centre, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub conditions: Vec<FieldLevel>,
}

/// Behaviour read from the diffusing fields, once per MCS: growth, type changes and
/// division (the steppable and mitosis plugin of Shirinifard et al., Code S1).
///
/// A cell reads a field at the site nearest its centre of mass (the centre rounded per
/// axis, CompuCell3D's `int(round(xCM/volume))`), unwrapped across periodic edges. Within
/// an MCS, after the fields: growth (by the type the cell has at the start of the step),
/// type changes (first matching rule), apoptosis, death, then division.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CellBehaviourConfig {
    /// Growth of the target volume and surface with a field.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub growth: Vec<GrowthRule>,
    /// Type changes on a field threshold; a cell takes the first matching rule.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub transitions: Vec<FieldTransition>,
    /// Division at a volume.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub division: Vec<DivisionRule>,
    /// How a dividing cell is cut. The default, a breadth-first search through the cell
    /// from a random boundary site, is the closest match to CompuCell3D's `Mitosis`
    /// (a breadth-first search from the site whose copy crossed the volume).
    pub division_method: crate::morphogenesis::Division,
    /// Random type changes under field and contact conditions, before the growth rules.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub random_changes: Vec<RandomChange>,
    /// Secretion around the cells that meet its conditions.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub secretion: Vec<BoundarySecretion>,
    /// The behaviour, its random changes and its division run in the MCS whose index,
    /// counted from 0, is a multiple of this (CompuCell3D's steppable frequency).
    #[serde(skip_serializing_if = "is_one")]
    pub interval_mcs: u64,
}

fn is_one(v: &u64) -> bool {
    *v == 1
}

impl Default for CellBehaviourConfig {
    fn default() -> Self {
        Self {
            growth: Vec::new(),
            transitions: Vec::new(),
            division: Vec::new(),
            division_method: crate::morphogenesis::Division::default(),
            random_changes: Vec::new(),
            secretion: Vec::new(),
            interval_mcs: 1,
        }
    }
}

/// Growth of the cells of `types`, per MCS, with the value c of `field` at the centre of
/// mass: the target volume grows by `volume_rate · c/(k + c)` and the target surface by
/// `surface_rate · c/(k + c)` (Michaelis–Menten; eqs. 4–5 of Shirinifard et al.).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct GrowthRule {
    /// The growing types.
    pub types: Vec<String>,
    /// The field read.
    pub field: String,
    /// Largest target-volume growth per MCS (sites).
    pub volume_rate: f64,
    /// Largest target-surface growth per MCS (bonds).
    #[serde(skip_serializing_if = "is_zero")]
    pub surface_rate: f64,
    /// Half-saturation value of the field (> 0).
    pub k: f64,
    /// Growth only where c > `above`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub above: Option<f64>,
    /// Growth only in MCS whose index, counted from 0 as in CompuCell3D, exceeds this.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub after_mcs: Option<u64>,
    /// Growth only while the cell's common surface with these types is below a limit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub contact: Option<ContactLimit>,
    /// Field conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub conditions: Vec<FieldLevel>,
    /// Contact conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub contacts: Vec<ContactCondition>,
    /// The rates are multiplied by a uniform draw from `[low, high]`, one per cell per
    /// step (CompuCell3D models often draw such a multiplier).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub jitter: Option<[f64; 2]>,
}

/// A limit on the common surface of a cell with cells of the listed types, counted over
/// face neighbours (CompuCell3D's `NeighborTracker` `commonSurfaceArea`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ContactLimit {
    /// The neighbour types that count.
    pub with: Vec<String>,
    /// The rule applies only while the common surface is below this.
    pub below: f64,
}

/// A type change on the value c of `field` at the centre of mass: `c < below`, or
/// `c > above`.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct FieldTransition {
    /// The types that can change.
    pub from: Vec<String>,
    /// The new type. Targets are kept.
    pub to: String,
    /// The field read.
    pub field: String,
    /// The rule applies where c < `below`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub below: Option<f64>,
    /// The rule applies where c > `above`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub above: Option<f64>,
    /// Only in MCS whose index, counted from 0, exceeds this.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub after_mcs: Option<u64>,
    /// Further field conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub conditions: Vec<FieldLevel>,
    /// Contact conditions, all of which must hold.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub contacts: Vec<ContactCondition>,
}

/// Division of the cells of `types` whose volume exceeds `above_volume` (CompuCell3D's
/// `cell.volume > doublingVolume`). The mother keeps its type, the daughter takes
/// `daughter`; both restart from the base targets of their types (`target_cell_areas`
/// and the surface `target`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DivisionRule {
    /// The dividing types.
    pub types: Vec<String>,
    /// Volume (sites) above which a cell divides.
    pub above_volume: u32,
    /// Type of the daughter.
    pub daughter: String,
    /// A type the daughter takes instead, with a probability and conditions.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub daughter_instead: Option<AlternativeDaughter>,
    /// Both cells keep half the mother's target volume (CompuCell3D's usual
    /// `targetVolume /= 2`) instead of restarting from their types' base targets.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub halve_targets: bool,
}

impl CellBehaviourConfig {
    pub(crate) fn validate(&self, sim: &crate::config::SimulationConfig) -> Result<()> {
        let types = sim.types();
        let field_known = |at: &str, name: &str| -> Result<()> {
            if sim.fields.iter().any(|f| f.name == name) {
                Ok(())
            } else {
                Err(SimulationError::invalid(
                    at,
                    format!("`{name}` is not one of the `fields`"),
                ))
            }
        };
        let cell_types = |at: &str, names: &[String], growing: bool| -> Result<()> {
            if names.is_empty() {
                return Err(SimulationError::invalid(at, "must list at least one type"));
            }
            for name in names {
                if resolve(&types, at, name)? == 0 {
                    return Err(SimulationError::invalid(at, "the medium has no behaviour"));
                }
                if growing && sim.is_dying(name) {
                    return Err(SimulationError::invalid(
                        at,
                        format!("`{name}` is a dying type: it never grows, divides or changes"),
                    ));
                }
            }
            Ok(())
        };
        if sim.volume_constraint.is_none() {
            return Err(SimulationError::invalid(
                "cell_behaviour",
                "needs volume_constraint: growth and division change target volumes",
            ));
        }
        if self.interval_mcs == 0 {
            return Err(SimulationError::invalid(
                "cell_behaviour.interval_mcs",
                "must be at least 1",
            ));
        }
        for (k, rule) in self.growth.iter().enumerate() {
            let at = format!("cell_behaviour.growth[{k}]");
            cell_types(&format!("{at}.types"), &rule.types, true)?;
            if !rule.field.is_empty() {
                field_known(&format!("{at}.field"), &rule.field)?;
            }
            for (j, c) in rule.conditions.iter().enumerate() {
                c.validate(&format!("{at}.conditions[{j}]"), sim)?;
            }
            for (j, c) in rule.contacts.iter().enumerate() {
                c.validate(&format!("{at}.contacts[{j}]"), &types)?;
            }
            if let Some([low, high]) = rule.jitter
                && !(low.is_finite() && high.is_finite() && 0.0 <= low && low <= high)
            {
                return Err(SimulationError::invalid(
                    format!("{at}.jitter"),
                    "must be [low, high] with 0 ≤ low ≤ high",
                ));
            }
            for (name, v) in [
                ("volume_rate", rule.volume_rate),
                ("surface_rate", rule.surface_rate),
            ] {
                if !v.is_finite() {
                    return Err(SimulationError::invalid(
                        format!("{at}.{name}"),
                        "must be finite",
                    ));
                }
            }
            if !rule.field.is_empty() && !(rule.k.is_finite() && rule.k > 0.0) {
                return Err(SimulationError::invalid(format!("{at}.k"), "must be > 0"));
            }
            if rule.field.is_empty() && rule.above.is_some() {
                return Err(SimulationError::invalid(
                    format!("{at}.above"),
                    "needs a `field`; use `conditions` instead",
                ));
            }
            if rule.above.is_some_and(|v| !v.is_finite()) {
                return Err(SimulationError::invalid(
                    format!("{at}.above"),
                    "must be finite",
                ));
            }
            if let Some(contact) = &rule.contact {
                for name in &contact.with {
                    resolve(&types, &format!("{at}.contact.with"), name)?;
                }
                finite_non_negative(&format!("{at}.contact.below"), contact.below)?;
            }
        }
        for (k, rule) in self.transitions.iter().enumerate() {
            let at = format!("cell_behaviour.transitions[{k}]");
            cell_types(&format!("{at}.from"), &rule.from, true)?;
            if resolve(&types, &format!("{at}.to"), &rule.to)? == 0 {
                return Err(SimulationError::invalid(
                    format!("{at}.to"),
                    "cannot be the medium",
                ));
            }
            for (j, c) in rule.conditions.iter().enumerate() {
                c.validate(&format!("{at}.conditions[{j}]"), sim)?;
            }
            for (j, c) in rule.contacts.iter().enumerate() {
                c.validate(&format!("{at}.contacts[{j}]"), &types)?;
            }
            if rule.field.is_empty() {
                if rule.below.is_some() || rule.above.is_some() {
                    return Err(SimulationError::invalid(
                        at,
                        "a threshold needs a `field`; use `conditions` instead",
                    ));
                }
                if rule.conditions.is_empty() && rule.contacts.is_empty() {
                    return Err(SimulationError::invalid(
                        at,
                        "needs a `field` threshold, a condition or a contact",
                    ));
                }
            } else {
                field_known(&format!("{at}.field"), &rule.field)?;
                match (rule.below, rule.above) {
                    (Some(v), None) | (None, Some(v)) if v.is_finite() => {}
                    _ => {
                        return Err(SimulationError::invalid(
                            at,
                            "needs exactly one finite threshold, `below` or `above`",
                        ));
                    }
                }
            }
        }
        for (k, rule) in self.random_changes.iter().enumerate() {
            let at = format!("cell_behaviour.random_changes[{k}]");
            cell_types(&format!("{at}.from"), &rule.from, false)?;
            if resolve(&types, &format!("{at}.to"), &rule.to)? == 0 {
                return Err(SimulationError::invalid(
                    format!("{at}.to"),
                    "cannot be the medium",
                ));
            }
            if !(0.0..=1.0).contains(&rule.probability) {
                return Err(SimulationError::invalid(
                    format!("{at}.probability"),
                    "must lie in [0, 1]",
                ));
            }
            for (j, c) in rule.conditions.iter().enumerate() {
                c.validate(&format!("{at}.conditions[{j}]"), sim)?;
            }
            for (j, c) in rule.contacts.iter().enumerate() {
                c.validate(&format!("{at}.contacts[{j}]"), &types)?;
            }
        }
        for (k, rule) in self.secretion.iter().enumerate() {
            let at = format!("cell_behaviour.secretion[{k}]");
            cell_types(&format!("{at}.types"), &rule.types, false)?;
            field_known(&format!("{at}.field"), &rule.field)?;
            if !rule.rate.is_finite() {
                return Err(SimulationError::invalid(
                    format!("{at}.rate"),
                    "must be finite",
                ));
            }
            for (j, c) in rule.conditions.iter().enumerate() {
                c.validate(&format!("{at}.conditions[{j}]"), sim)?;
            }
            for (j, c) in rule.contacts.iter().enumerate() {
                c.validate(&format!("{at}.contacts[{j}]"), &types)?;
            }
        }
        for (k, rule) in self.division.iter().enumerate() {
            let at = format!("cell_behaviour.division[{k}]");
            cell_types(&format!("{at}.types"), &rule.types, true)?;
            if resolve(&types, &format!("{at}.daughter"), &rule.daughter)? == 0 {
                return Err(SimulationError::invalid(
                    format!("{at}.daughter"),
                    "cannot be the medium",
                ));
            }
            if let Some(alt) = &rule.daughter_instead {
                if resolve(&types, &format!("{at}.daughter_instead.to"), &alt.to)? == 0 {
                    return Err(SimulationError::invalid(
                        format!("{at}.daughter_instead.to"),
                        "cannot be the medium",
                    ));
                }
                if !(0.0..=1.0).contains(&alt.probability) {
                    return Err(SimulationError::invalid(
                        format!("{at}.daughter_instead.probability"),
                        "must lie in [0, 1]",
                    ));
                }
                for (j, c) in alt.conditions.iter().enumerate() {
                    c.validate(&format!("{at}.daughter_instead.conditions[{j}]"), sim)?;
                }
            }
            if rule.above_volume < 2 {
                return Err(SimulationError::invalid(
                    format!("{at}.above_volume"),
                    "must be at least 2",
                ));
            }
            for name in &rule.types {
                if self.division[..k].iter().any(|r| r.types.contains(name)) {
                    return Err(SimulationError::invalid(
                        format!("{at}.types"),
                        format!("`{name}` has two division rules"),
                    ));
                }
            }
        }
        Ok(())
    }
}

/// Elastic links between the centres of mass of neighbouring cells (CompuCell3D's
/// `PlasticityTracker` and `PlasticityEnergy`): H gains Σ_links λ·(l − l_t)² over the
/// links shorter than `max_length`. Links form at t = 0 between every two cells of the
/// listed types that share a face. What happens next depends on [`LinkUpdate`].
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct LinksConfig {
    /// The linked types.
    pub types: Vec<String>,
    /// λ (≥ 0).
    pub lambda: f64,
    /// Target length l_t (sites).
    pub target_length: f64,
    /// Links at least this long exert no force; longer ones break (sites).
    pub max_length: f64,
    /// How links change after t = 0.
    #[serde(skip_serializing_if = "LinkUpdate::is_fixed")]
    pub update: LinkUpdate,
}

/// How elastic links change after t = 0.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LinkUpdate {
    /// Links are symmetric and never form again: a link longer than `max_length` at the
    /// end of an MCS, or to a cell with no site left, is removed for good (a rupture).
    /// Cells born later have no links.
    #[default]
    Fixed,
    /// CompuCell3D's `PlasticityTracker` and `PlasticityEnergy` (3.6.2 to 4.10, read in
    /// the source): every cell keeps its own list of linked cells. Whenever a cell loses a
    /// site, its list becomes the cells of the listed types it then shares a face with,
    /// whatever its own type, and each of them adds it to its list; no link is ever
    /// removed otherwise. A link at least `max_length` long exerts no force but stays.
    /// ΔH sums, over the lists of the two cells of a copy, λ·Δl·(2(l − l_t) + Δl), or
    /// −λ·(l − l_t)² for a cell of one site; a link from the copying cell to the cell
    /// it replaces repeats the term computed just before it, as CompuCell3D's loop does.
    Compucell3d,
}

impl LinkUpdate {
    /// Whether links are fixed at t = 0 (the default).
    pub fn is_fixed(&self) -> bool {
        *self == LinkUpdate::Fixed
    }
}

/// Chemotaxis of one cell type up a field, by CompuCell3D's `merks` rule: a copy from
/// `source` into `target` adds ΔH = λ·(f(c_source) − f(c_target)), with f(c) = c, or
/// c/(s + c) with a `saturation` coefficient s. It applies when the copying cell is of
/// `type` and the cell it replaces is of one of the `towards` types (all types when empty);
/// otherwise, with the roles swapped, when the replaced cell is of `type` and the copying
/// cell of a `towards` type. λ > 0 attracts.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ChemotaxisRule {
    /// The field followed.
    pub field: String,
    /// The chemotactic cell type.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// λ (positive: up the gradient).
    pub lambda: f64,
    /// Saturation coefficient s (`None`: linear).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub saturation: Option<f64>,
    /// Types of the cells it may replace (the medium included; empty: all).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub towards: Vec<String>,
    /// Only copies of a cell of `type` into a site count (extensions; Vroomans et al.
    /// 2012, eq. 3), not the swapped roles of CompuCell3D's rule.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub extension_only: bool,
    /// Only cells that are sensitive under `desensitization` respond.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub sensitive_only: bool,
}

impl LinksConfig {
    pub(crate) fn validate(&self, sim: &crate::config::SimulationConfig) -> Result<()> {
        let types = sim.types();
        if self.types.is_empty() {
            return Err(SimulationError::invalid(
                "links.types",
                "must list at least one type",
            ));
        }
        for name in &self.types {
            if resolve(&types, "links.types", name)? == 0 {
                return Err(SimulationError::invalid(
                    "links.types",
                    "the medium has no links",
                ));
            }
        }
        finite_non_negative("links.lambda", self.lambda)?;
        finite_non_negative("links.target_length", self.target_length)?;
        if !(self.max_length.is_finite() && self.max_length > 0.0) {
            return Err(SimulationError::invalid("links.max_length", "must be > 0"));
        }
        Ok(())
    }
}

impl ChemotaxisRule {
    pub(crate) fn validate(&self, k: usize, sim: &crate::config::SimulationConfig) -> Result<()> {
        let at = format!("chemotaxis[{k}]");
        let types = sim.types();
        if !sim.fields.iter().any(|f| f.name == self.field) {
            return Err(SimulationError::invalid(
                format!("{at}.field"),
                format!("`{}` is not one of the `fields`", self.field),
            ));
        }
        if resolve(&types, &format!("{at}.type"), &self.cell_type)? == 0 {
            return Err(SimulationError::invalid(
                format!("{at}.type"),
                "cannot be the medium",
            ));
        }
        for name in &self.towards {
            resolve(&types, &format!("{at}.towards"), name)?;
        }
        if !self.lambda.is_finite() {
            return Err(SimulationError::invalid(
                format!("{at}.lambda"),
                "must be finite",
            ));
        }
        if self.sensitive_only && sim.desensitization.is_none() {
            return Err(SimulationError::invalid(
                format!("{at}.sensitive_only"),
                "needs a `desensitization` block",
            ));
        }
        if self.saturation.is_some_and(|s| !(s.is_finite() && s > 0.0)) {
            return Err(SimulationError::invalid(
                format!("{at}.saturation"),
                "must be > 0",
            ));
        }
        Ok(())
    }
}
