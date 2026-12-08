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

use std::sync::Arc;

use crate::cell::{CellId, Cells};
use crate::lattice::Lattice;
use crate::neighborhood::{MAX_NEIGHBORS, NO_NEIGHBOR, Neighbors};

/// A per-cell quantity maintained incrementally.
pub(crate) trait CellWatcher {
    /// `site` (currently `old`) is about to become `new`. `around` are the bond neighbours
    /// of `site`.
    fn on_copy(&mut self, lattice: &Lattice, site: usize, around: &[u32], old: CellId, new: CellId);
    /// A new, empty cell was appended to the cell list.
    fn on_add_cell(&mut self);
    /// Recomputes the state from the lattice.
    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors);
}

/// Surface of every cell: the number of bonds (site pairs of the bond neighbourhood, or
/// of a lower order selected from it) joining one of its sites to a site of another cell.
/// Index 0 (the medium) is tracked as well, so the bookkeeping has no special case; no
/// energy term uses it.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct SurfaceTracker {
    surface: Vec<u32>,
    /// Indices into the bond list of the neighbours that count (empty: all of them).
    select: Arc<[u8]>,
}

impl SurfaceTracker {
    /// Surface of a cell.
    #[inline]
    pub fn get(&self, id: CellId) -> u32 {
        self.surface[id.index()]
    }

    /// A tracker that counts only the bond neighbours at `select` (empty: all).
    pub fn selecting(select: Vec<u8>) -> Self {
        Self {
            surface: Vec::new(),
            select: select.into(),
        }
    }

    /// Changes `(Δs_old, Δs_new)` of copying `new` into a site (currently `old`) whose bond
    /// neighbours are `around`.
    #[inline]
    pub fn deltas(
        &self,
        lattice: &Lattice,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) -> (i64, i64) {
        let sites = lattice.sites();
        let (mut valid, mut same_old, mut same_new) = (0i64, 0i64, 0i64);
        let mut count = |n: u32| {
            if n == NO_NEIGHBOR {
                return;
            }
            valid += 1;
            let id = sites[n as usize];
            same_old += (id == old) as i64;
            same_new += (id == new) as i64;
        };
        if self.select.is_empty() {
            for &n in around {
                count(n);
            }
        } else {
            for &k in self.select.iter() {
                count(around[k as usize]);
            }
        }
        // Old loses the bonds to every other cell and gains those to its own sites; new
        // the reverse. Bonds between the site and third cells keep counting for them.
        (2 * same_old - valid, valid - 2 * same_new)
    }

    /// Recomputed surfaces, indexed by cell id.
    pub fn recount(&self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) -> Vec<u32> {
        let sites = lattice.sites();
        let mut surface = vec![0u32; cells.len()];
        let mut buf = [0; MAX_NEIGHBORS];
        for (s, &id) in sites.iter().enumerate() {
            let around = neighbors.of(s, &mut buf);
            let mut count = |n: u32| {
                if n != NO_NEIGHBOR && sites[n as usize] != id {
                    surface[id.index()] += 1;
                }
            };
            if self.select.is_empty() {
                around.iter().for_each(|&n| count(n));
            } else {
                self.select.iter().for_each(|&k| count(around[k as usize]));
            }
        }
        surface
    }
}

impl CellWatcher for SurfaceTracker {
    #[inline]
    fn on_copy(&mut self, lattice: &Lattice, _: usize, around: &[u32], old: CellId, new: CellId) {
        let (d_old, d_new) = self.deltas(lattice, around, old, new);
        let s_old = &mut self.surface[old.index()];
        *s_old = (*s_old as i64 + d_old) as u32;
        let s_new = &mut self.surface[new.index()];
        *s_new = (*s_new as i64 + d_new) as u32;
    }

    fn on_add_cell(&mut self) {
        self.surface.push(0);
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        self.surface = self.recount(lattice, cells, neighbors);
    }
}

/// Centre of mass of every cell, unwrapped across periodic edges.
///
/// Each cell keeps a reference point and the sum of its sites' minimum-image offsets from
/// it, in integers, so the state is exact. [`CentreTracker::centre`] reduces the sum to a
/// position in the lattice before dividing, so a centre depends only on the cell's sites,
/// never on its reference. A cell must stay smaller than half the lattice along every
/// periodic axis; [`CentreTracker::recentre`] (once per MCS) moves each reference to the
/// cell so that drifting cells keep their offsets small.
#[derive(Clone, Debug, Default)]
pub(crate) struct CentreTracker {
    dims: [i64; 3],
    periodic: [bool; 3],
    reference: Vec<[i64; 3]>,
    sum: Vec<[i64; 3]>,
    count: Vec<i64>,
}

impl CentreTracker {
    pub fn new(dims: [u32; 3], periodic: [bool; 3]) -> Self {
        Self {
            dims: dims.map(i64::from),
            periodic,
            ..Self::default()
        }
    }

    #[inline]
    fn coords(&self, site: usize) -> [i64; 3] {
        let s = site as i64;
        let [w, h, _] = self.dims;
        [s % w, (s / w) % h, s / (w * h)]
    }

    #[inline]
    fn offset(&self, id: usize, site: usize) -> [i64; 3] {
        let p = self.coords(site);
        let r = self.reference[id];
        std::array::from_fn(|a| {
            let mut d = p[a] - r[a];
            if self.periodic[a] {
                let n = self.dims[a];
                if 2 * d > n {
                    d -= n;
                } else if 2 * d <= -n {
                    d += n;
                }
            }
            d
        })
    }

    #[inline]
    fn add(&mut self, id: CellId, site: usize) {
        let i = id.index();
        if self.count[i] == 0 {
            self.reference[i] = self.coords(site);
            self.sum[i] = [0; 3];
        }
        let o = self.offset(i, site);
        for (s, d) in self.sum[i].iter_mut().zip(o) {
            *s += d;
        }
        self.count[i] += 1;
    }

    #[inline]
    fn remove(&mut self, id: CellId, site: usize) {
        let i = id.index();
        let o = self.offset(i, site);
        for (s, d) in self.sum[i].iter_mut().zip(o) {
            *s -= d;
        }
        self.count[i] -= 1;
    }

    /// Σ of the site positions (unreduced).
    #[inline]
    fn total_unreduced(&self, i: usize) -> [i64; 3] {
        let c = self.count[i];
        std::array::from_fn(|a| self.reference[i][a] * c + self.sum[i][a])
    }

    /// Σ of the site positions, reduced into [0, n·count) along periodic axes.
    fn total(&self, i: usize) -> [i64; 3] {
        let c = self.count[i];
        let t = self.total_unreduced(i);
        std::array::from_fn(|a| {
            if self.periodic[a] {
                t[a].rem_euclid(self.dims[a] * c)
            } else {
                t[a]
            }
        })
    }

    /// Centre of mass of a cell, inside the lattice (`None` for a cell with no site).
    pub fn centre(&self, id: CellId) -> Option<[f64; 3]> {
        let i = id.index();
        let c = self.count.get(i).copied().unwrap_or(0);
        (c > 0).then(|| self.reduce(self.total_unreduced(i), c))
    }

    /// Reduces an unreduced position sum over `c` sites into the lattice and divides.
    #[inline]
    fn reduce(&self, t: [i64; 3], c: i64) -> [f64; 3] {
        std::array::from_fn(|a| {
            let t = if self.periodic[a] {
                t[a].rem_euclid(self.dims[a] * c)
            } else {
                t[a]
            };
            t as f64 / c as f64
        })
    }

    /// Centre of a cell after `site` is added to it (`sign` = 1) or taken from it
    /// (`sign` = −1); `None` if the cell would have no site.
    #[inline]
    pub fn centre_after(&self, id: CellId, site: usize, sign: i64) -> Option<[f64; 3]> {
        let i = id.index();
        let c = self.count[i];
        let after = c + sign;
        if after <= 0 {
            return None;
        }
        if c == 0 {
            return Some(self.coords(site).map(|v| v as f64));
        }
        let r = self.reference[i];
        let o = self.offset(i, site);
        let t: [i64; 3] = std::array::from_fn(|a| r[a] * c + self.sum[i][a] + sign * (r[a] + o[a]));
        Some(self.reduce(t, after))
    }

    /// Distance between two positions, by the minimum image along periodic axes.
    #[inline]
    pub fn distance(&self, p: [f64; 3], q: [f64; 3]) -> f64 {
        let mut d2 = 0.0;
        for a in 0..3 {
            let mut d = p[a] - q[a];
            if self.periodic[a] {
                let n = self.dims[a] as f64;
                if 2.0 * d > n {
                    d -= n;
                } else if 2.0 * d < -n {
                    d += n;
                }
            }
            d2 += d * d;
        }
        d2.sqrt()
    }

    /// The site nearest a cell's centre: each coordinate rounded half away from zero,
    /// then wrapped (`None` for a cell with no site).
    pub fn nearest_site(&self, id: CellId) -> Option<usize> {
        let p = self.centre(id)?;
        let [w, h, d] = self.dims;
        let q: [i64; 3] = std::array::from_fn(|a| {
            let v = libm::round(p[a]) as i64;
            let n = [w, h, d][a];
            if self.periodic[a] {
                v.rem_euclid(n)
            } else {
                v.clamp(0, n - 1)
            }
        });
        Some(((q[2] * h + q[1]) * w + q[0]) as usize)
    }

    /// Moves every reference to the site below its cell's centre (no centre changes).
    pub fn recentre(&mut self) {
        for i in 1..self.count.len() {
            let c = self.count[i];
            if c == 0 {
                continue;
            }
            for a in 0..3 {
                let shift = self.sum[i][a].div_euclid(c);
                self.sum[i][a] -= shift * c;
                let r = self.reference[i][a] + shift;
                self.reference[i][a] = if self.periodic[a] {
                    r.rem_euclid(self.dims[a])
                } else {
                    r
                };
            }
        }
    }
}

impl PartialEq for CentreTracker {
    /// Equal when every cell has the same sites count and centre (references may differ).
    fn eq(&self, other: &Self) -> bool {
        self.count == other.count
            && (0..self.count.len()).all(|i| self.count[i] == 0 || self.total(i) == other.total(i))
    }
}

impl Eq for CentreTracker {}

impl CellWatcher for CentreTracker {
    #[inline]
    fn on_copy(&mut self, _: &Lattice, site: usize, _: &[u32], old: CellId, new: CellId) {
        if !old.is_medium() {
            self.remove(old, site);
        }
        if !new.is_medium() {
            self.add(new, site);
        }
    }

    fn on_add_cell(&mut self) {
        self.reference.push([0; 3]);
        self.sum.push([0; 3]);
        self.count.push(0);
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, _: &Neighbors) {
        let n = cells.len();
        self.reference = vec![[0; 3]; n];
        self.sum = vec![[0; 3]; n];
        self.count = vec![0; n];
        for (s, &id) in lattice.sites().iter().enumerate() {
            if !id.is_medium() {
                self.add(id, s);
            }
        }
    }
}

/// Every watcher a configuration needs. Each one is optional and absent unless an energy
/// term, a constraint or a steppable reads it.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct Trackers {
    /// Cell surfaces (bond counts).
    pub surface: Option<SurfaceTracker>,
    /// Centres of mass.
    pub centre: Option<CentreTracker>,
}

impl Trackers {
    /// Whether no watcher is active.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.surface.is_none() && self.centre.is_none()
    }

    /// Recomputes every watcher (used whenever a state is built or verified).
    pub fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        if let Some(t) = &mut self.surface {
            t.rebuild(lattice, cells, neighbors);
        }
        if let Some(t) = &mut self.centre {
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
    fn on_copy(
        &mut self,
        lattice: &Lattice,
        site: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) {
        if let Some(t) = &mut self.surface {
            t.on_copy(lattice, site, around, old, new);
        }
        if let Some(t) = &mut self.centre {
            t.on_copy(lattice, site, around, old, new);
        }
    }

    fn on_add_cell(&mut self) {
        if let Some(t) = &mut self.surface {
            t.on_add_cell();
        }
        if let Some(t) = &mut self.centre {
            t.on_add_cell();
        }
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        Trackers::rebuild(self, lattice, cells, neighbors);
    }
}
