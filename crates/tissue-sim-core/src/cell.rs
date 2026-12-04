//! Cell identifiers, cell types and per-cell metadata.
//!
//! A *cell* in the Cellular Potts Model is the set of lattice sites carrying the same
//! identifier (the Potts "spin" σ). Several cells may share a *type* τ(σ); the type
//! selects the contact energies and whether the area constraint applies.

use serde::{Deserialize, Serialize};

/// Identifier of a biological cell (the Potts spin σ). `CellId(0)` is reserved for the
/// extracellular medium, which is treated as a single, unconstrained "cell".
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize,
)]
#[serde(transparent)]
#[repr(transparent)]
pub struct CellId(u32);

impl CellId {
    /// The extracellular medium.
    pub const MEDIUM: CellId = CellId(0);

    /// Wraps a raw identifier.
    #[inline]
    pub const fn new(raw: u32) -> Self {
        Self(raw)
    }

    /// Raw identifier value.
    #[inline]
    pub const fn get(self) -> u32 {
        self.0
    }

    /// Identifier as an index into dense per-cell arrays.
    #[inline]
    pub const fn index(self) -> usize {
        self.0 as usize
    }

    /// Whether this identifier denotes the medium.
    #[inline]
    pub const fn is_medium(self) -> bool {
        self.0 == 0
    }
}

/// Cell type τ. The discriminant is the row/column index into the contact-energy matrix.
///
/// Adding a type later means adding a variant, bumping [`CellType::COUNT`] and extending
/// the adhesion matrix; no other structural change is required.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
#[repr(u8)]
pub enum CellType {
    /// Extracellular medium (τ = M). Exactly one "cell" (id 0) has this type.
    Medium = 0,
    /// High-cohesivity, low-surface-energy cells (τ = d).
    Dark = 1,
    /// Low-cohesivity, high-surface-energy cells (τ = l).
    Light = 2,
}

impl CellType {
    /// Number of cell types (dimension of the adhesion matrix).
    pub const COUNT: usize = 3;

    /// All types in matrix order.
    pub const ALL: [CellType; Self::COUNT] = [CellType::Medium, CellType::Dark, CellType::Light];

    /// Matrix index of this type.
    #[inline]
    pub const fn index(self) -> usize {
        self as usize
    }

    /// Inverse of [`CellType::index`].
    pub const fn from_index(index: usize) -> Option<Self> {
        match index {
            0 => Some(CellType::Medium),
            1 => Some(CellType::Dark),
            2 => Some(CellType::Light),
            _ => None,
        }
    }

    /// Lower-case name, as used in configuration files and exports.
    pub const fn name(self) -> &'static str {
        match self {
            CellType::Medium => "medium",
            CellType::Dark => "dark",
            CellType::Light => "light",
        }
    }

    /// Whether cells of this type carry the elastic area constraint. The medium does not
    /// (Graner & Glazier (1992) achieve this with a negative target area and θ(A_τ)).
    #[inline]
    pub const fn has_area_constraint(self) -> bool {
        !matches!(self, CellType::Medium)
    }
}

/// Dense per-cell metadata, indexed by [`CellId::index`]. Index 0 is the medium.
///
/// Areas are maintained incrementally by the Monte Carlo dynamics. A cell whose area
/// drops to zero has *disappeared*: its id can never reappear, because copies only
/// propagate identifiers that are present on a neighbouring site.
#[derive(Clone, Debug, PartialEq)]
pub struct Cells {
    types: Vec<CellType>,
    areas: Vec<u32>,
    target_areas: Vec<u32>,
}

impl Cells {
    /// Creates metadata for the medium plus `count` cells of type `cell_type`, all with
    /// area zero and the given target area.
    pub(crate) fn new(count: u32, cell_type: CellType, target_area: u32) -> Self {
        let total = count as usize + 1;
        let mut types = vec![cell_type; total];
        types[0] = CellType::Medium;
        let mut target_areas = vec![target_area; total];
        target_areas[0] = 0;
        Self {
            types,
            areas: vec![0; total],
            target_areas,
        }
    }

    /// Number of entries, including the medium.
    #[inline]
    pub fn len(&self) -> usize {
        self.types.len()
    }

    /// Always false: the medium entry is always present.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.types.is_empty()
    }

    /// Number of biological cells ever created (excluding the medium).
    #[inline]
    pub fn cell_count(&self) -> usize {
        self.types.len() - 1
    }

    /// Type of a cell.
    #[inline]
    pub fn cell_type(&self, id: CellId) -> CellType {
        self.types[id.index()]
    }

    /// Current area (number of lattice sites) of a cell.
    #[inline]
    pub fn area(&self, id: CellId) -> u32 {
        self.areas[id.index()]
    }

    /// Target area of a cell (0 for the medium, which is unconstrained).
    #[inline]
    pub fn target_area(&self, id: CellId) -> u32 {
        self.target_areas[id.index()]
    }

    /// Whether a biological cell still occupies at least one site.
    #[inline]
    pub fn is_active(&self, id: CellId) -> bool {
        !id.is_medium() && self.areas[id.index()] > 0
    }

    /// Types of all cells, indexed by id (index 0 = medium).
    #[inline]
    pub fn types(&self) -> &[CellType] {
        &self.types
    }

    /// Areas of all cells, indexed by id (index 0 = medium site count).
    #[inline]
    pub fn areas(&self) -> &[u32] {
        &self.areas
    }

    /// Iterator over the ids of biological cells (excluding the medium), active or not.
    pub fn ids(&self) -> impl Iterator<Item = CellId> + '_ {
        (1..self.types.len() as u32).map(CellId::new)
    }

    #[inline]
    pub(crate) fn set_type(&mut self, id: CellId, cell_type: CellType) {
        debug_assert!(!id.is_medium() && cell_type != CellType::Medium);
        self.types[id.index()] = cell_type;
    }

    /// Sets every cell's target area from its type (`areas` indexed by type).
    pub(crate) fn set_target_areas(&mut self, areas: [u32; CellType::COUNT]) {
        for (target, cell_type) in self.target_areas.iter_mut().zip(&self.types) {
            *target = areas[cell_type.index()];
        }
    }

    /// Sets the target area of one cell.
    #[inline]
    pub(crate) fn set_target_area(&mut self, id: CellId, area: u32) {
        debug_assert!(!id.is_medium());
        self.target_areas[id.index()] = area;
    }

    /// Appends a new, empty cell (used by cell division) and returns its id.
    pub(crate) fn add_cell(&mut self, cell_type: CellType, target_area: u32) -> CellId {
        debug_assert!(cell_type != CellType::Medium);
        let id = CellId::new(self.types.len() as u32);
        self.types.push(cell_type);
        self.areas.push(0);
        self.target_areas.push(target_area);
        id
    }

    #[inline]
    pub(crate) fn transfer_site(&mut self, from: CellId, to: CellId) {
        self.areas[from.index()] -= 1;
        self.areas[to.index()] += 1;
    }

    #[inline]
    pub(crate) fn add_site(&mut self, id: CellId) {
        self.areas[id.index()] += 1;
    }

    /// Recomputes every area from scratch; used to verify incremental bookkeeping.
    pub(crate) fn recount_areas(&self, sites: &[CellId]) -> Vec<u32> {
        let mut areas = vec![0u32; self.types.len()];
        for &id in sites {
            areas[id.index()] += 1;
        }
        areas
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn medium_is_reserved_id_zero() {
        assert!(CellId::MEDIUM.is_medium());
        assert!(!CellId::new(1).is_medium());
        let cells = Cells::new(3, CellType::Dark, 40);
        assert_eq!(cells.cell_type(CellId::MEDIUM), CellType::Medium);
        assert_eq!(cells.target_area(CellId::MEDIUM), 0);
        assert_eq!(cells.cell_type(CellId::new(3)), CellType::Dark);
        assert_eq!(cells.cell_count(), 3);
    }

    #[test]
    fn type_index_roundtrip() {
        for t in CellType::ALL {
            assert_eq!(CellType::from_index(t.index()), Some(t));
        }
        assert_eq!(CellType::from_index(CellType::COUNT), None);
        assert!(!CellType::Medium.has_area_constraint());
        assert!(CellType::Dark.has_area_constraint());
    }

    #[test]
    fn transfer_updates_both_areas() {
        let mut cells = Cells::new(2, CellType::Light, 10);
        cells.add_site(CellId::new(1));
        cells.add_site(CellId::new(1));
        cells.transfer_site(CellId::new(1), CellId::new(2));
        assert_eq!(cells.area(CellId::new(1)), 1);
        assert_eq!(cells.area(CellId::new(2)), 1);
        cells.transfer_site(CellId::new(1), CellId::MEDIUM);
        assert!(!cells.is_active(CellId::new(1)));
    }

    #[test]
    fn serde_names() {
        assert_eq!(serde_json::to_string(&CellType::Dark).unwrap(), "\"dark\"");
        assert_eq!(serde_json::to_string(&CellId::new(7)).unwrap(), "7");
    }
}
