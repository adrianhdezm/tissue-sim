//! Interaction neighbourhoods and boundary conditions.
//!
//! The neighbourhood serves two purposes in the dynamics, and the same offsets are used
//! for both:
//!
//! 1. the bonds summed in the adhesion Hamiltonian, and
//! 2. the candidate *source* sites of a copy attempt (a site may only take the spin of
//!    one of its neighbours).
//!
//! Every bond has weight 1 regardless of its length (axial or diagonal). The paper uses a
//! "next-nearest-neighbor square lattice", i.e. the 8-site Moore neighbourhood, and does
//! not mention distance weights, so unit weights are an implementation assumption.

use serde::{Deserialize, Serialize};
use std::sync::Arc;

/// Neighbourhood used for the Hamiltonian and for copy proposals.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Neighborhood {
    /// First + second nearest neighbours (8 sites). Used by Graner & Glazier (1992).
    #[default]
    Moore,
    /// First nearest neighbours only (4 sites). Optional extension.
    VonNeumann,
}

/// Offsets `(dx, dy)` of the Moore neighbourhood, in the order used by the neighbour
/// table (row-major around the centre; y grows downwards).
pub const MOORE_OFFSETS: [(i32, i32); 8] = [
    (-1, -1),
    (0, -1),
    (1, -1),
    (-1, 0),
    (1, 0),
    (-1, 1),
    (0, 1),
    (1, 1),
];

/// Offsets `(dx, dy)` of the von Neumann neighbourhood.
pub const VON_NEUMANN_OFFSETS: [(i32, i32); 4] = [(0, -1), (-1, 0), (1, 0), (0, 1)];

impl Neighborhood {
    /// Site offsets of this neighbourhood. The set is symmetric under (dx, dy) → (−dx, −dy),
    /// which the bond-counting argument in `hamiltonian.rs` relies on.
    pub const fn offsets(self) -> &'static [(i32, i32)] {
        match self {
            Neighborhood::Moore => &MOORE_OFFSETS,
            Neighborhood::VonNeumann => &VON_NEUMANN_OFFSETS,
        }
    }

    /// Number of neighbours per site.
    pub const fn size(self) -> usize {
        self.offsets().len()
    }
}

/// Treatment of the lattice edges.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryCondition {
    /// Torus topology. With enough medium around the aggregate the aggregate never
    /// interacts with its periodic images. Implementation default (not stated in the paper).
    #[default]
    Periodic,
    /// Sites outside the lattice do not exist: edge sites simply have fewer bonds, and a
    /// proposal that points outside the lattice is a rejected (null) move.
    NonPeriodic,
}

/// Marker for "no neighbour in this direction" (non-periodic edges).
pub const NO_NEIGHBOR: u32 = u32::MAX;

/// Precomputed neighbour indices, `size` entries per site, laid out contiguously.
///
/// The table is immutable and shared (`Arc`) so that cloning a simulation — e.g. for
/// snapshot annealing — does not copy it.
#[derive(Clone, Debug, PartialEq)]
pub struct NeighborTable {
    size: usize,
    indices: Arc<[u32]>,
}

impl NeighborTable {
    /// Builds the table for a `width × height` row-major lattice.
    pub fn new(
        width: u32,
        height: u32,
        neighborhood: Neighborhood,
        boundary: BoundaryCondition,
    ) -> Self {
        let offsets = neighborhood.offsets();
        let (w, h) = (width as i64, height as i64);
        let mut indices = Vec::with_capacity((w * h) as usize * offsets.len());
        for y in 0..h {
            for x in 0..w {
                for &(dx, dy) in offsets {
                    let (nx, ny) = (x + dx as i64, y + dy as i64);
                    let index = match boundary {
                        BoundaryCondition::Periodic => {
                            (ny.rem_euclid(h) * w + nx.rem_euclid(w)) as u32
                        }
                        BoundaryCondition::NonPeriodic => {
                            if (0..w).contains(&nx) && (0..h).contains(&ny) {
                                (ny * w + nx) as u32
                            } else {
                                NO_NEIGHBOR
                            }
                        }
                    };
                    indices.push(index);
                }
            }
        }
        Self {
            size: offsets.len(),
            indices: indices.into(),
        }
    }

    /// Neighbours per site.
    #[inline]
    pub fn size(&self) -> usize {
        self.size
    }

    /// Neighbour indices of `site` ([`NO_NEIGHBOR`] marks a missing neighbour).
    #[inline]
    pub fn of(&self, site: usize) -> &[u32] {
        let start = site * self.size;
        &self.indices[start..start + self.size]
    }

    /// Neighbour of `site` in direction `direction` (`0..size`).
    #[inline]
    pub fn get(&self, site: usize, direction: usize) -> u32 {
        self.indices[site * self.size + direction]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offsets_are_symmetric_and_exclude_origin() {
        for n in [Neighborhood::Moore, Neighborhood::VonNeumann] {
            for &(dx, dy) in n.offsets() {
                assert_ne!((dx, dy), (0, 0));
                assert!(n.offsets().contains(&(-dx, -dy)));
            }
        }
        assert_eq!(Neighborhood::Moore.size(), 8);
        assert_eq!(Neighborhood::VonNeumann.size(), 4);
    }

    #[test]
    fn periodic_wraps_corners() {
        let t = NeighborTable::new(4, 3, Neighborhood::Moore, BoundaryCondition::Periodic);
        // site (0,0): (-1,-1) wraps to (3,2) = 2*4+3 = 11
        assert_eq!(t.get(0, 0), 11);
        // (1,1) offset from (0,0) is (1,1) = 5
        assert_eq!(t.get(0, 7), 5);
        // site (3,2) = 11, offset (1,1) wraps to (0,0)
        assert_eq!(t.get(11, 7), 0);
        assert!(t.of(5).iter().all(|&n| n != NO_NEIGHBOR));
    }

    #[test]
    fn non_periodic_marks_missing_neighbours() {
        let t = NeighborTable::new(4, 3, Neighborhood::Moore, BoundaryCondition::NonPeriodic);
        let corner = t.of(0);
        assert_eq!(corner.iter().filter(|&&n| n != NO_NEIGHBOR).count(), 3);
        let interior = t.of(5); // (1,1)
        assert_eq!(interior.iter().filter(|&&n| n != NO_NEIGHBOR).count(), 8);
        let edge = t.of(1); // (1,0)
        assert_eq!(edge.iter().filter(|&&n| n != NO_NEIGHBOR).count(), 5);
    }

    #[test]
    fn neighbour_relation_is_symmetric() {
        for b in [BoundaryCondition::Periodic, BoundaryCondition::NonPeriodic] {
            for n in [Neighborhood::Moore, Neighborhood::VonNeumann] {
                let (w, h) = (5u32, 4u32);
                let t = NeighborTable::new(w, h, n, b);
                for s in 0..(w * h) as usize {
                    for &m in t.of(s) {
                        if m != NO_NEIGHBOR {
                            assert!(t.of(m as usize).contains(&(s as u32)));
                        }
                    }
                }
            }
        }
    }
}
