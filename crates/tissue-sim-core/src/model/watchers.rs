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
    fn on_copy(
        &mut self,
        lattice: &Lattice,
        cells: &Cells,
        site: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    );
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
    fn on_copy(
        &mut self,
        lattice: &Lattice,
        _: &Cells,
        _: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) {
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
/// periodic axis for its centre to be defined: a cell with a fragment more than half the
/// lattice away has a centre that depends on where its sites were first seen
/// ([`CentreTracker::disagreement`]). [`CentreTracker::recentre`] (once per MCS) moves
/// each reference to the cell so that drifting cells keep their offsets small; with
/// persistence the tracker is rebuilt from the lattice every MCS instead.
#[derive(Clone, Debug, Default)]
pub(crate) struct CentreTracker {
    dims: [i64; 3],
    periodic: [bool; 3],
    /// Types whose cells are tracked (`None`: every type). Cells of other types keep no
    /// sites here and have no centre.
    only: Option<[bool; crate::cell::CellType::MAX]>,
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

    /// A tracker of the cells of the listed types only (their types must never change).
    pub fn of_types(
        dims: [u32; 3],
        periodic: [bool; 3],
        only: [bool; crate::cell::CellType::MAX],
    ) -> Self {
        Self {
            only: Some(only),
            ..Self::new(dims, periodic)
        }
    }

    #[inline]
    fn tracks(&self, cells: &Cells, id: CellId) -> bool {
        !id.is_medium() && self.only.is_none_or(|m| m[cells.cell_type(id).index()])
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
    fn on_copy(
        &mut self,
        _: &Lattice,
        cells: &Cells,
        site: usize,
        _: &[u32],
        old: CellId,
        new: CellId,
    ) {
        if self.tracks(cells, old) {
            self.remove(old, site);
        }
        if self.tracks(cells, new) {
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
            if self.tracks(cells, id) {
                self.add(id, s);
            }
        }
    }
}

impl CentreTracker {
    /// The first cell whose centre disagrees with `fresh`, a rebuild from `lattice`, with
    /// a description; `None` when they agree. Centres must be equal, except for a cell
    /// that spans more than half the lattice along a periodic axis (a cell with a far
    /// fragment): its centre along that axis depends on where its sites were first seen,
    /// so the two may differ by whole periods of the lattice, and only that is accepted.
    pub fn disagreement(&self, fresh: &Self, lattice: &Lattice) -> Option<String> {
        if self.count != fresh.count {
            return Some("site counts differ".into());
        }
        for i in 0..self.count.len() {
            if self.count[i] == 0 {
                continue;
            }
            let (a, b) = (self.total(i), fresh.total(i));
            for axis in 0..3 {
                if a[axis] == b[axis] {
                    continue;
                }
                let n = self.dims[axis];
                let span = self.span(i, axis, lattice);
                if !self.periodic[axis] || (a[axis] - b[axis]).rem_euclid(n) != 0 || 2 * span <= n {
                    return Some(format!(
                        "cell {i}: position sum {} instead of {} along axis {axis} \
                         (span {span} of {n}, {} sites)",
                        a[axis], b[axis], self.count[i]
                    ));
                }
            }
        }
        None
    }

    /// The extent of cell `i` along `axis` on the ring of the lattice: its length minus
    /// the longest run of coordinates holding none of its sites.
    fn span(&self, i: usize, axis: usize, lattice: &Lattice) -> i64 {
        let n = self.dims[axis] as usize;
        let mut occupied = vec![false; n];
        for (s, id) in lattice.sites().iter().enumerate() {
            if id.index() == i {
                occupied[self.coords(s)[axis] as usize] = true;
            }
        }
        let mut gap = 0;
        for start in 0..n {
            let mut len = 0;
            while len < n && !occupied[(start + len) % n] {
                len += 1;
            }
            gap = gap.max(len);
        }
        (n - gap) as i64
    }

    /// Rebuilds every centre from the lattice.
    pub fn rebuild_from(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        CellWatcher::rebuild(self, lattice, cells, neighbors);
    }
}

/// Face contacts with signalling cells: for every cell of a receiving type, the number of
/// face bonds (site pairs one lattice step apart along an axis) joining it to cells of a
/// signalling type (stop signals, `persistence.stop`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct ContactTracker {
    count: Vec<u32>,
    /// Indices into the bond list of the face neighbours (empty: all of them).
    faces: Arc<[u8]>,
    receivers: [bool; crate::cell::CellType::MAX],
    senders: [bool; crate::cell::CellType::MAX],
}

impl ContactTracker {
    pub fn new(
        faces: Vec<u8>,
        receivers: [bool; crate::cell::CellType::MAX],
        senders: [bool; crate::cell::CellType::MAX],
    ) -> Self {
        Self {
            count: Vec::new(),
            faces: faces.into(),
            receivers,
            senders,
        }
    }

    /// Face bonds of a receiving cell with signalling cells (0 for other cells).
    #[inline]
    pub fn get(&self, id: CellId) -> u32 {
        self.count.get(id.index()).copied().unwrap_or(0)
    }

    fn for_each_face(&self, around: &[u32], mut f: impl FnMut(u32)) {
        if self.faces.is_empty() {
            around.iter().for_each(|&n| f(n));
        } else {
            self.faces.iter().for_each(|&k| f(around[k as usize]));
        }
    }
}

impl CellWatcher for ContactTracker {
    #[inline]
    fn on_copy(
        &mut self,
        lattice: &Lattice,
        cells: &Cells,
        _: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) {
        let ty = |id: CellId| cells.cell_type(id).index();
        let (r_old, s_old) = (self.receivers[ty(old)], self.senders[ty(old)]);
        let (r_new, s_new) = (self.receivers[ty(new)], self.senders[ty(new)]);
        if !(r_old || s_old || r_new || s_new) {
            return;
        }
        let sites = lattice.sites();
        let (receivers, senders) = (self.receivers, self.senders);
        let mut changes = [(0u32, 0i32); 2 * MAX_NEIGHBORS];
        let mut k = 0;
        self.for_each_face(around, |n| {
            if n == NO_NEIGHBOR {
                return;
            }
            let c = sites[n as usize];
            let (r_c, s_c) = (receivers[ty(c)], senders[ty(c)]);
            if c != old {
                if r_old && s_c {
                    changes[k] = (old.get(), -1);
                    k += 1;
                }
                if r_c && s_old {
                    changes[k] = (c.get(), -1);
                    k += 1;
                }
            }
            if c != new {
                if r_new && s_c {
                    changes[k] = (new.get(), 1);
                    k += 1;
                }
                if r_c && s_new {
                    changes[k] = (c.get(), 1);
                    k += 1;
                }
            }
        });
        for &(id, d) in &changes[..k] {
            let c = &mut self.count[id as usize];
            *c = (*c as i32 + d) as u32;
        }
    }

    fn on_add_cell(&mut self) {
        self.count.push(0);
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        let sites = lattice.sites();
        let mut count = vec![0u32; cells.len()];
        let mut buf = [0; MAX_NEIGHBORS];
        for (s, &id) in sites.iter().enumerate() {
            if !self.receivers[cells.cell_type(id).index()] {
                continue;
            }
            let around = neighbors.of(s, &mut buf);
            self.for_each_face(around, |n| {
                if n != NO_NEIGHBOR && self.senders[cells.cell_type(sites[n as usize]).index()] {
                    count[id.index()] += 1;
                }
            });
        }
        self.count = count;
    }
}

/// Elastic links as CompuCell3D's `PlasticityTracker` keeps them (3.6.2 to 4.10): each
/// cell has its own list of linked cells, not necessarily returned. At t = 0 every two
/// face neighbours of the linked types link both ways. After that, whenever a cell loses
/// a site, its list becomes the cells of the linked types it then shares a face with
/// (whatever its own type), and each of them adds it to its list; nothing else ever
/// removes a link. The face contacts (CompuCell3D's `NeighborTracker`) are kept here,
/// per cell, as `(neighbour, shared faces)` in ascending neighbour order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct LinkTracker {
    contacts: Vec<Vec<(u32, u32)>>,
    /// Linked cells of every cell, in ascending order.
    pub links: Vec<Vec<u32>>,
    /// Indices into the bond list of the face neighbours (empty: all of them).
    faces: Arc<[u8]>,
    linked: [bool; crate::cell::CellType::MAX],
}

impl LinkTracker {
    pub fn new(
        faces: Vec<u8>,
        linked: [bool; crate::cell::CellType::MAX],
        links: Vec<Vec<u32>>,
    ) -> Self {
        Self {
            contacts: Vec::new(),
            links,
            faces: faces.into(),
            linked,
        }
    }

    #[inline]
    fn bump(&mut self, a: CellId, b: CellId, up: bool) {
        let list = &mut self.contacts[a.index()];
        match list.binary_search_by_key(&b.get(), |e| e.0) {
            Ok(k) => {
                if up {
                    list[k].1 += 1;
                } else {
                    list[k].1 -= 1;
                    if list[k].1 == 0 {
                        list.remove(k);
                    }
                }
            }
            Err(k) => {
                debug_assert!(up, "face count below zero");
                list.insert(k, (b.get(), 1));
            }
        }
    }

    /// `a` lost a site: it links to the cells of the linked types it touches, and they
    /// to it.
    fn relink(&mut self, a: CellId, cells: &Cells) {
        let mut list = std::mem::take(&mut self.links[a.index()]);
        list.clear();
        for &(b, _) in &self.contacts[a.index()] {
            if self.linked[cells.cell_type(CellId::new(b)).index()] {
                list.push(b);
            }
        }
        for &b in &list {
            let back = &mut self.links[b as usize];
            if let Err(k) = back.binary_search(&a.get()) {
                back.insert(k, a.get());
            }
        }
        self.links[a.index()] = list;
    }

    fn for_each_face(&self, around: &[u32], mut f: impl FnMut(u32)) {
        if self.faces.is_empty() {
            around.iter().for_each(|&n| f(n));
        } else {
            self.faces.iter().for_each(|&k| f(around[k as usize]));
        }
    }
}

impl CellWatcher for LinkTracker {
    fn on_copy(
        &mut self,
        lattice: &Lattice,
        cells: &Cells,
        _: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) {
        let sites = lattice.sites();
        let mut touched = [CellId::MEDIUM; MAX_NEIGHBORS];
        let mut n = 0;
        self.for_each_face(around, |s| {
            if s != NO_NEIGHBOR {
                touched[n] = sites[s as usize];
                n += 1;
            }
        });
        for &c in &touched[..n] {
            if c.is_medium() {
                continue;
            }
            if c != old && !old.is_medium() {
                self.bump(old, c, false);
                self.bump(c, old, false);
            }
            if c != new && !new.is_medium() {
                self.bump(new, c, true);
                self.bump(c, new, true);
            }
        }
        if !old.is_medium() {
            self.relink(old, cells);
        }
    }

    fn on_add_cell(&mut self) {
        self.contacts.push(Vec::new());
        self.links.push(Vec::new());
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        let sites = lattice.sites();
        let mut contacts: Vec<Vec<(u32, u32)>> = vec![Vec::new(); cells.len()];
        let mut buf = [0; MAX_NEIGHBORS];
        for (s, &id) in sites.iter().enumerate() {
            if id.is_medium() {
                continue;
            }
            let around = neighbors.of(s, &mut buf);
            let list = &mut contacts[id.index()];
            self.for_each_face(around, |t| {
                if t == NO_NEIGHBOR {
                    return;
                }
                let c = sites[t as usize];
                if c.is_medium() || c == id {
                    return;
                }
                match list.binary_search_by_key(&c.get(), |e| e.0) {
                    Ok(k) => list[k].1 += 1,
                    Err(k) => list.insert(k, (c.get(), 1)),
                }
            });
        }
        self.contacts = contacts;
        // The links are history, not a function of the lattice: kept as they are.
        self.links.resize(cells.len(), Vec::new());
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
    /// Face contacts and CompuCell3D's elastic links.
    pub links: Option<LinkTracker>,
    /// Face contacts of receiving cells with signalling cells.
    pub contacts: Option<ContactTracker>,
    /// Contacts that desensitize cells to a chemokine.
    pub sensing: Option<ContactTracker>,
    /// Site activities of the Act model.
    pub activity: Option<super::act::ActivityTracker>,
}

impl Trackers {
    /// Whether no watcher is active.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.surface.is_none()
            && self.centre.is_none()
            && self.links.is_none()
            && self.contacts.is_none()
            && self.sensing.is_none()
            && self.activity.is_none()
    }

    /// Recomputes every watcher (used whenever a state is built or verified).
    pub fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        if let Some(t) = &mut self.surface {
            t.rebuild(lattice, cells, neighbors);
        }
        if let Some(t) = &mut self.centre {
            t.rebuild(lattice, cells, neighbors);
        }
        if let Some(t) = &mut self.links {
            t.rebuild(lattice, cells, neighbors);
        }
        if let Some(t) = &mut self.contacts {
            t.rebuild(lattice, cells, neighbors);
        }
        if let Some(t) = &mut self.sensing {
            t.rebuild(lattice, cells, neighbors);
        }
        if let Some(t) = &mut self.activity {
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
        if fresh == *self {
            return Ok(());
        }
        // Centres of cells wider than half the lattice may differ by whole periods.
        let mut others = self.clone();
        others.centre = fresh.centre.clone();
        if others != fresh {
            return Err("a cell watcher is out of step with the lattice".into());
        }
        match (&self.centre, &fresh.centre) {
            (Some(a), Some(b)) => match a.disagreement(b, lattice) {
                Some(e) => Err(format!(
                    "the centre watcher is out of step with the lattice: {e}"
                )),
                None => Ok(()),
            },
            _ => Err("the centre watcher is missing".into()),
        }
    }
}

impl CellWatcher for Trackers {
    #[inline]
    fn on_copy(
        &mut self,
        lattice: &Lattice,
        cells: &Cells,
        site: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) {
        if let Some(t) = &mut self.surface {
            t.on_copy(lattice, cells, site, around, old, new);
        }
        if let Some(t) = &mut self.centre {
            t.on_copy(lattice, cells, site, around, old, new);
        }
        if let Some(t) = &mut self.links {
            t.on_copy(lattice, cells, site, around, old, new);
        }
        if let Some(t) = &mut self.contacts {
            t.on_copy(lattice, cells, site, around, old, new);
        }
        if let Some(t) = &mut self.sensing {
            t.on_copy(lattice, cells, site, around, old, new);
        }
        if let Some(t) = &mut self.activity {
            t.on_copy(lattice, cells, site, around, old, new);
        }
    }

    fn on_add_cell(&mut self) {
        if let Some(t) = &mut self.surface {
            t.on_add_cell();
        }
        if let Some(t) = &mut self.centre {
            t.on_add_cell();
        }
        if let Some(t) = &mut self.links {
            t.on_add_cell();
        }
        if let Some(t) = &mut self.contacts {
            t.on_add_cell();
        }
        if let Some(t) = &mut self.sensing {
            t.on_add_cell();
        }
    }

    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, neighbors: &Neighbors) {
        Trackers::rebuild(self, lattice, cells, neighbors);
    }
}
