//! Square lattice stored as a contiguous row-major array of cell identifiers.

use crate::cell::CellId;

/// A `width × height` square lattice. Site `(x, y)` lives at index `y * width + x`.
///
/// External code can only read the lattice; all writes go through the simulation so that
/// cell areas and other invariants stay consistent.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Lattice {
    width: u32,
    height: u32,
    sites: Vec<CellId>,
}

impl Lattice {
    /// A lattice filled with medium.
    pub(crate) fn new(width: u32, height: u32) -> Self {
        Self {
            width,
            height,
            sites: vec![CellId::MEDIUM; width as usize * height as usize],
        }
    }

    /// Number of columns.
    #[inline]
    pub fn width(&self) -> u32 {
        self.width
    }

    /// Number of rows.
    #[inline]
    pub fn height(&self) -> u32 {
        self.height
    }

    /// Number of sites.
    #[inline]
    pub fn len(&self) -> usize {
        self.sites.len()
    }

    /// Whether the lattice has no sites (never true for a validated configuration).
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }

    /// Row-major index of `(x, y)`.
    #[inline]
    pub fn index(&self, x: u32, y: u32) -> usize {
        debug_assert!(x < self.width && y < self.height);
        y as usize * self.width as usize + x as usize
    }

    /// Coordinates `(x, y)` of a row-major index.
    #[inline]
    pub fn coords(&self, index: usize) -> (u32, u32) {
        let w = self.width as usize;
        ((index % w) as u32, (index / w) as u32)
    }

    /// Cell occupying site `index`.
    #[inline]
    pub fn get(&self, index: usize) -> CellId {
        self.sites[index]
    }

    /// Cell occupying site `(x, y)`.
    #[inline]
    pub fn at(&self, x: u32, y: u32) -> CellId {
        self.sites[self.index(x, y)]
    }

    /// All sites, row-major.
    #[inline]
    pub fn sites(&self) -> &[CellId] {
        &self.sites
    }

    #[inline]
    pub(crate) fn set(&mut self, index: usize, id: CellId) {
        self.sites[index] = id;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn index_and_coords_roundtrip() {
        let lattice = Lattice::new(7, 5);
        assert_eq!(lattice.len(), 35);
        for i in 0..lattice.len() {
            let (x, y) = lattice.coords(i);
            assert!(x < 7 && y < 5);
            assert_eq!(lattice.index(x, y), i);
        }
        assert_eq!(lattice.index(3, 2), 2 * 7 + 3);
    }

    #[test]
    fn starts_as_medium() {
        let mut lattice = Lattice::new(3, 3);
        assert!(lattice.sites().iter().all(|id| id.is_medium()));
        lattice.set(4, CellId::new(9));
        assert_eq!(lattice.at(1, 1), CellId::new(9));
    }
}
