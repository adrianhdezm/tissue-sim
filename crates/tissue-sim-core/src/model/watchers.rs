//! Cell-change watchers: per-cell quantities kept up to date incrementally, after every
//! accepted copy (CompuCell3D's `CellChangeWatcher`).
//!
//! The area of every cell is the one watcher built into [`Cells`]: it is updated in
//! the same step as the lattice write. Every other watcher lives in [`Trackers`], which
//! [`State`](crate::monte_carlo::State) carries next to the lattice. A watcher
//!
//! * is told about a copy **before** the lattice is written (`on_copy`), with the
//!   target's bond neighbours, whose spins the copy does not change;
//! * grows with the cell list (`on_add_cell`);
//! * can rebuild its state from scratch (`rebuild`), which the invariant check compares
//!   with the incremental state.

use crate::cell::{CellId, Cells};
use crate::lattice::Lattice;
use crate::neighborhood::{MAX_NEIGHBORS, NO_NEIGHBOR, Neighbors};

/// A per-cell quantity maintained incrementally.
pub(crate) trait CellWatcher {
    /// `site` (currently `old`) is about to become `new`. `around` are the bond neighbours
    /// of `site`.
    fn on_copy(&mut self, lattice: &Lattice, around: &[u32], old: CellId, new: CellId);
    /// A new, empty cell was appended to the cell list.
    fn on_add_cell(&mut self);
    /// Recomputes the state from the lattice.
    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors);
}

/// Surface of every cell: the number of bonds (site pairs of the bond neighbourhood)
/// joining one of its sites to a site of another cell. Index 0 (the medium) is tracked as
/// well, so the bookkeeping has no special case; no energy term uses it.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct SurfaceTracker {
    surface: Vec<u32>,
}

impl SurfaceTracker {
    /// Surface of a cell.
    #[inline]
    pub fn get(&self, id: CellId) -> u32 {
        self.surface[id.index()]
    }

    /// Changes `(Δs_old, Δs_new)` of copying `new` into a site (currently `old`) whose bond
    /// neighbours are `around`.
    #[inline]
    pub fn deltas(lattice: &Lattice, around: &[u32], old: CellId, new: CellId) -> (i64, i64) {
        let sites = lattice.sites();
        let (mut valid, mut same_old, mut same_new) = (0i64, 0i64, 0i64);
        for &n in around {
            if n == NO_NEIGHBOR {
                continue;
            }
            valid += 1;
            let id = sites[n as usize];
            same_old += (id == old) as i64;
            same_new += (id == new) as i64;
        }
        // Old loses the bonds to every other cell and gains those to its own sites; new
        // the reverse. Bonds between the site and third cells keep counting for them.
        (2 * same_old - valid, valid - 2 * same_new)
    }

    /// Recomputed surfaces, indexed by cell id.
    pub fn recount(lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) -> Vec<u32> {
        let sites = lattice.sites();
        let mut surface = vec![0u32; cells.len()];
        let mut buf = [0; MAX_NEIGHBORS];
        for (s, &id) in sites.iter().enumerate() {
            for &n in neighbors.of(s, &mut buf) {
                if n != NO_NEIGHBOR && sites[n as usize] != id {
                    surface[id.index()] += 1;
                }
            }
        }
        surface
    }
}

impl CellWatcher for SurfaceTracker {
    #[inline]
    fn on_copy(&mut self, lattice: &Lattice, around: &[u32], old: CellId, new: CellId) {
        let (d_old, d_new) = Self::deltas(lattice, around, old, new);
        let s_old = &mut self.surface[old.index()];
        *s_old = (*s_old as i64 + d_old) as u32;
        let s_new = &mut self.surface[new.index()];
        *s_new = (*s_new as i64 + d_new) as u32;
    }

    fn on_add_cell(&mut self) {
        self.surface.push(0);
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        self.surface = Self::recount(lattice, cells, neighbors);
    }
}

/// Every watcher a configuration needs. Each one is optional and absent unless an energy
/// term, a constraint or a steppable reads it.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct Trackers {
    /// Cell surfaces (bond counts).
    pub surface: Option<SurfaceTracker>,
}

impl Trackers {
    /// Whether no watcher is active.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.surface.is_none()
    }

    /// Recomputes every watcher (used whenever a state is built or verified).
    pub fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        if let Some(t) = &mut self.surface {
            t.rebuild(lattice, cells, neighbors);
        }
    }

    /// Compares every watcher with a fresh recomputation.
    pub fn verify(
        &self,
        lattice: &Lattice,
        cells: &Cells,
        neighbors: &Neighbors,
    ) -> Result<(), String> {
        let mut fresh = self.clone();
        fresh.rebuild(lattice, cells, neighbors);
        if fresh != *self {
            return Err("a cell watcher is out of step with the lattice".into());
        }
        Ok(())
    }
}

impl CellWatcher for Trackers {
    #[inline]
    fn on_copy(&mut self, lattice: &Lattice, around: &[u32], old: CellId, new: CellId) {
        if let Some(t) = &mut self.surface {
            t.on_copy(lattice, around, old, new);
        }
    }

    fn on_add_cell(&mut self) {
        if let Some(t) = &mut self.surface {
            t.on_add_cell();
        }
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        Trackers::rebuild(self, lattice, cells, neighbors);
    }
}
