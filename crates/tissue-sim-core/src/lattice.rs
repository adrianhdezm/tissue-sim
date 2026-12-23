//! Square (2D), hexagonal (2D) or cubic (3D) lattice stored as a contiguous array of
//! cell identifiers.

use serde::{Deserialize, Serialize};

use crate::cell::CellId;
use crate::neighborhood::Boundaries;

/// How the sites of a 2D lattice are arranged.
///
/// Both kinds are stored as the same `width × height` array; only the neighbourhood
/// differs. On a hexagonal lattice site `(x, y)` sits at `(x + ½·[y even], y·√3/2)`, as
/// in CompuCell3D's `<LatticeType>Hexagonal</LatticeType>`, so every site has six
/// nearest neighbours at distance 1 and the offsets to them depend on the parity of `y`.
///
/// The arrangement changes how much boundary a cell of a given area has: the smallest
/// surface of a compact cell of `V` sites is `4√V` square bonds but `4√3·√V` hexagonal
/// ones, so a surface target or a shared-surface threshold taken from a model on one
/// lattice does not carry over to the other.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LatticeKind {
    /// Square in 2D, cubic in 3D: four (six) nearest neighbours.
    #[default]
    Square,
    /// Hexagonal, 2D only: six nearest neighbours, all at distance 1.
    Hexagonal,
}

/// Dimensions and boundary conditions of a lattice, shared by every module that needs
/// coordinates. Site `(x, y, z)` lives at index `(z · height + y) · width + x`; with
/// `depth = 1` this is the row-major 2D index.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Geometry {
    /// Columns (x).
    pub width: u32,
    /// Rows (y).
    pub height: u32,
    /// Layers (z); 1 in 2D.
    pub depth: u32,
    /// Boundary condition per axis.
    pub boundaries: Boundaries,
    /// How the sites are arranged (2D only).
    pub lattice: LatticeKind,
}

impl Geometry {
    /// A square (cubic) geometry (callers keep every dimension ≥ 1).
    pub const fn new(width: u32, height: u32, depth: u32, boundaries: Boundaries) -> Self {
        Self {
            width,
            height,
            depth,
            boundaries,
            lattice: LatticeKind::Square,
        }
    }

    /// The same geometry on `lattice`.
    pub const fn on(self, lattice: LatticeKind) -> Self {
        Self { lattice, ..self }
    }

    /// Whether the sites are arranged hexagonally.
    #[inline]
    pub const fn is_hex(&self) -> bool {
        matches!(self.lattice, LatticeKind::Hexagonal)
    }

    /// How much surface one bond between nearest-neighbour sites is worth.
    ///
    /// A site of a square lattice is a unit square, so a bond is one unit of surface. A
    /// site of a 2D hexagonal lattice is a hexagon of unit width, whose area is `√3/2`
    /// and whose six edges are each `1/√3` long, so a bond is worth `√(2/(3√3)) = 0.620`
    /// once the site area is normalised to 1 — CompuCell3D's `surfaceMF`. With it a
    /// compact cell of `V` sites has about `4.30√V` surface on either lattice, so a
    /// surface target or a shared-surface threshold means the same thing on both.
    pub fn surface_factor(&self) -> f64 {
        if self.is_hex() {
            (2.0 / (3.0 * (3.0f64).sqrt())).sqrt()
        } else {
            1.0
        }
    }

    /// Position of site `(x, y, z)` in units of the site spacing. On a hexagonal lattice
    /// the even rows are shifted by half a site and the rows are `√3/2` apart, so that
    /// every nearest neighbour is at distance 1 (CompuCell3D's `HexCoord`).
    pub fn position(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        if self.is_hex() {
            let shift = if (y as i64).rem_euclid(2) == 0 {
                0.5
            } else {
                0.0
            };
            [x + shift, y * (3.0f64).sqrt() / 2.0, z]
        } else {
            [x, y, z]
        }
    }

    /// 3 if `depth > 1`, else 2.
    #[inline]
    pub const fn dim(&self) -> u32 {
        if self.depth > 1 { 3 } else { 2 }
    }

    /// `[width, height, depth]`.
    #[inline]
    pub const fn dims(&self) -> [u32; 3] {
        [self.width, self.height, self.depth]
    }

    /// Number of sites.
    #[inline]
    pub const fn len(&self) -> usize {
        self.width as usize * self.height as usize * self.depth as usize
    }

    /// Whether the lattice has no site (never for a validated configuration).
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Index of `(x, y, z)`.
    #[inline]
    pub const fn index(&self, x: u32, y: u32, z: u32) -> usize {
        (z as usize * self.height as usize + y as usize) * self.width as usize + x as usize
    }

    /// Coordinates `(x, y, z)` of an index.
    #[inline]
    pub const fn coords3(&self, index: usize) -> (u32, u32, u32) {
        let w = self.width as usize;
        let plane = w * self.height as usize;
        let z = index / plane;
        let r = index - z * plane;
        ((r % w) as u32, (r / w) as u32, z as u32)
    }
}

/// A `width × height × depth` lattice (`depth = 1` in 2D). Site `(x, y)` of a 2D lattice
/// lives at index `y * width + x`.
///
/// External code can only read the lattice; all writes go through the simulation so that
/// cell areas and other invariants stay consistent.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Lattice {
    width: u32,
    height: u32,
    depth: u32,
    sites: Vec<CellId>,
}

impl Lattice {
    /// A 2D lattice filled with medium.
    #[cfg(test)]
    pub(crate) fn new(width: u32, height: u32) -> Self {
        Self::new3(width, height, 1)
    }

    /// A lattice filled with medium.
    pub(crate) fn new3(width: u32, height: u32, depth: u32) -> Self {
        Self {
            width,
            height,
            depth,
            sites: vec![CellId::MEDIUM; width as usize * height as usize * depth as usize],
        }
    }

    /// Number of layers (1 in 2D).
    #[inline]
    pub fn depth(&self) -> u32 {
        self.depth
    }

    /// 3 if `depth > 1`, else 2.
    #[inline]
    pub fn dim(&self) -> u32 {
        if self.depth > 1 { 3 } else { 2 }
    }

    /// Index of `(x, y, z)`.
    #[inline]
    pub fn index3(&self, x: u32, y: u32, z: u32) -> usize {
        debug_assert!(x < self.width && y < self.height && z < self.depth);
        (z as usize * self.height as usize + y as usize) * self.width as usize + x as usize
    }

    /// Coordinates `(x, y, z)` of an index.
    #[inline]
    pub fn coords3(&self, index: usize) -> (u32, u32, u32) {
        let w = self.width as usize;
        let plane = w * self.height as usize;
        let z = index / plane;
        let r = index - z * plane;
        ((r % w) as u32, (r / w) as u32, z as u32)
    }

    /// Site indices of the slice perpendicular to `axis` (0 = x, 1 = y, 2 = z) at `at`
    /// (clamped to the lattice), in the row order of [`SimulationSnapshot::slice`]: rows
    /// (y, x) for z, (z, x) for y and (z, y) for x.
    ///
    /// [`SimulationSnapshot::slice`]: crate::snapshot::SimulationSnapshot::slice
    pub fn slice_indices(&self, axis: usize, at: u32) -> Vec<usize> {
        let (w, h, d) = (self.width, self.height, self.depth);
        match axis {
            2 => {
                let z = at.min(d - 1) as usize;
                let plane = w as usize * h as usize;
                (z * plane..(z + 1) * plane).collect()
            }
            1 => {
                let y = at.min(h - 1);
                (0..d)
                    .flat_map(|z| (0..w).map(move |x| (z, x)))
                    .map(|(z, x)| self.index3(x, y, z))
                    .collect()
            }
            _ => {
                let x = at.min(w - 1);
                (0..d)
                    .flat_map(|z| (0..h).map(move |y| (z, y)))
                    .map(|(z, y)| self.index3(x, y, z))
                    .collect()
            }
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

    /// Index of `(x, y)` in the first layer (the row-major index in 2D).
    #[inline]
    pub fn index(&self, x: u32, y: u32) -> usize {
        debug_assert!(x < self.width && y < self.height);
        y as usize * self.width as usize + x as usize
    }

    /// Coordinates `(x, y)` of a 2D row-major index (in 3D, `y` runs on across layers;
    /// use [`Lattice::coords3`]).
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
    fn slice_indices_follow_the_snapshot_row_order() {
        let lattice = Lattice::new3(4, 3, 2);
        let coords = |axis, at| -> Vec<(u32, u32, u32)> {
            lattice
                .slice_indices(axis, at)
                .into_iter()
                .map(|s| lattice.coords3(s))
                .collect()
        };
        assert_eq!(coords(2, 1)[..2], [(0, 0, 1), (1, 0, 1)]);
        assert_eq!(coords(2, 1).len(), 12);
        assert_eq!(
            coords(1, 2)[..5],
            [(0, 2, 0), (1, 2, 0), (2, 2, 0), (3, 2, 0), (0, 2, 1)]
        );
        assert_eq!(
            coords(0, 9)[..4],
            [(3, 0, 0), (3, 1, 0), (3, 2, 0), (3, 0, 1)]
        );
    }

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
    fn three_d_index_and_coords_roundtrip() {
        let lattice = Lattice::new3(5, 4, 3);
        let g = Geometry::new(5, 4, 3, Boundaries::default());
        assert_eq!(lattice.len(), 60);
        for i in 0..lattice.len() {
            let (x, y, z) = lattice.coords3(i);
            assert_eq!(lattice.index3(x, y, z), i);
            assert_eq!(g.coords3(i), (x, y, z));
            assert_eq!(g.index(x, y, z), i);
        }
        assert_eq!(lattice.index3(2, 1, 2), (2 * 4 + 1) * 5 + 2);
        // The first layer keeps the 2D indices.
        assert_eq!(lattice.index3(3, 2, 0), lattice.index(3, 2));
    }

    #[test]
    fn starts_as_medium() {
        let mut lattice = Lattice::new(3, 3);
        assert!(lattice.sites().iter().all(|id| id.is_medium()));
        lattice.set(4, CellId::new(9));
        assert_eq!(lattice.at(1, 1), CellId::new(9));
    }
}
