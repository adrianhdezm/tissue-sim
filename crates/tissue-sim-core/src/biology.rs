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
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct DeathRule {
    /// Target volume lost per MCS (sites, ≥ 0).
    pub shrink_per_mcs: f64,
    /// Lowest target volume; `None` (the default, as in CompuCell3D): no floor, so the
    /// target keeps falling below zero until the cell is gone.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub floor: Option<f64>,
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
