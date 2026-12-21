//! The immune-cell parts after Beltman, Marée & de Boer (2007): persistent motility with
//! stop signals, and dendrites driven by actin bundles. The configuration is in
//! [`crate::motility`]; the rules are listed in `docs/mathematical-model.md` §17.
//!
//! Both parts keep their state in the [`World`](super::World): per-cell polarities and
//! propensities, and per dendritic cell its bundles, with two per-site counts that make
//! the tests of the hot loop cheap:
//!
//! * `count[s]`: bundle entries at site `s` (a bundle may pass a site twice after
//!   rounding, and bundles of one cell overlap near its centre);
//! * `near[s]`: bundle entries in the 3×3×3 box around `s`.
//!
//! A site with a bundle entry always belongs to the bundle's cell: the constraint keeps
//! every site of a dendritic cell within the box of one of its bundle sites, and the
//! bundle sites with it.

use crate::cell::{CellId, CellType, Cells};
use crate::lattice::Lattice;
use crate::monte_carlo::{SimRng, State, uniform_below, uniform_unit};
use crate::neighborhood::{Boundaries, BoundaryCondition};

use super::steppables::{CellEditor, random_direction};

/// Lattice coordinates with wrapping, for the box scans.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Grid {
    dims: [i64; 3],
    periodic: [bool; 3],
    three_d: bool,
}

impl Grid {
    pub fn new(dims: [u32; 3], boundary: Boundaries) -> Self {
        Self {
            dims: dims.map(i64::from),
            periodic: [0, 1, 2].map(|a| boundary.axis(a) == BoundaryCondition::Periodic),
            three_d: dims[2] > 1,
        }
    }

    #[inline]
    pub fn coords(&self, site: usize) -> [i64; 3] {
        let s = site as i64;
        let [w, h, _] = self.dims;
        [s % w, (s / w) % h, s / (w * h)]
    }

    /// The site at `p`, wrapped along periodic axes (`None` outside the lattice).
    #[inline]
    pub fn site(&self, p: [i64; 3]) -> Option<usize> {
        let mut q = [0i64; 3];
        for a in 0..3 {
            let n = self.dims[a];
            let v = if self.periodic[a] {
                p[a].rem_euclid(n)
            } else {
                p[a]
            };
            if !(0..n).contains(&v) {
                return None;
            }
            q[a] = v;
        }
        Some(((q[2] * self.dims[1] + q[1]) * self.dims[0] + q[0]) as usize)
    }

    /// Calls `f` for every site of the box of half-width `r` around `site` (the site
    /// included), in z, y, x order.
    #[inline]
    pub fn for_box(&self, site: usize, r: i64, mut f: impl FnMut(usize)) {
        let c = self.coords(site);
        let rz = if self.three_d { r } else { 0 };
        for dz in -rz..=rz {
            for dy in -r..=r {
                for dx in -r..=r {
                    if let Some(s) = self.site([c[0] + dx, c[1] + dy, c[2] + dz]) {
                        f(s);
                    }
                }
            }
        }
    }

    /// Whether `f` holds for a site of the box of half-width `r` around `site` (visited
    /// in z, y, x order).
    #[inline]
    pub fn any_in_box(&self, site: usize, r: i64, mut f: impl FnMut(usize) -> bool) -> bool {
        let c = self.coords(site);
        let rz = if self.three_d { r } else { 0 };
        let inside = (0..2).all(|a| c[a] >= r && c[a] + r < self.dims[a])
            && c[2] >= rz
            && c[2] + rz < self.dims[2];
        if inside {
            // No wrapping: plain index offsets.
            let (w, wh) = (self.dims[0], self.dims[0] * self.dims[1]);
            let s = site as i64;
            for dz in -rz..=rz {
                for dy in -r..=r {
                    let row = s + dz * wh + dy * w;
                    for dx in -r..=r {
                        if f((row + dx) as usize) {
                            return true;
                        }
                    }
                }
            }
            return false;
        }
        let rz = if self.three_d { r } else { 0 };
        for dz in -rz..=rz {
            for dy in -r..=r {
                for dx in -r..=r {
                    if let Some(s) = self.site([c[0] + dx, c[1] + dy, c[2] + dz])
                        && f(s)
                    {
                        return true;
                    }
                }
            }
        }
        false
    }

    /// Whether `f` holds for one of the face neighbours of `site` (2·d of them).
    #[inline]
    pub fn any_face_neighbour(&self, site: usize, mut f: impl FnMut(usize) -> bool) -> bool {
        let c = self.coords(site);
        let axes = if self.three_d { 3 } else { 2 };
        (0..axes).any(|a| {
            [-1i64, 1].into_iter().any(|step| {
                let mut p = c;
                p[a] += step;
                self.site(p).is_some_and(&mut f)
            })
        })
    }

    /// `p − q` by the minimum image along periodic axes.
    #[inline]
    pub fn difference(&self, p: [f64; 3], q: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|a| {
            let mut d = p[a] - q[a];
            if self.periodic[a] {
                let n = self.dims[a] as f64;
                if 2.0 * d > n {
                    d -= n;
                } else if 2.0 * d <= -n {
                    d += n;
                }
            }
            d
        })
    }

    /// Centres of mass of the given cells, from the lattice (minimum image from each
    /// cell's first site); `None` for a cell with no site.
    pub fn centres(&self, lattice: &Lattice, ids: &[u32]) -> Vec<Option<[f64; 3]>> {
        let max = ids.iter().copied().max().unwrap_or(0) as usize;
        let mut slot = vec![usize::MAX; max + 1];
        for (k, &id) in ids.iter().enumerate() {
            slot[id as usize] = k;
        }
        let mut first: Vec<Option<[f64; 3]>> = vec![None; ids.len()];
        let mut sum = vec![[0.0f64; 3]; ids.len()];
        let mut n = vec![0u64; ids.len()];
        for (s, id) in lattice.sites().iter().enumerate() {
            let i = id.index();
            if i > max || slot[i] == usize::MAX {
                continue;
            }
            let k = slot[i];
            let p = self.coords(s).map(|v| v as f64);
            let origin = *first[k].get_or_insert(p);
            let d = self.difference(p, origin);
            for a in 0..3 {
                sum[k][a] += d[a];
            }
            n[k] += 1;
        }
        (0..ids.len())
            .map(|k| {
                first[k].map(|o| {
                    std::array::from_fn(|a| {
                        let v = o[a] + sum[k][a] / n[k] as f64;
                        if self.periodic[a] {
                            v.rem_euclid(self.dims[a] as f64)
                        } else {
                            v
                        }
                    })
                })
            })
            .collect()
    }
}

#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn norm(a: [f64; 3]) -> f64 {
    libm::sqrt(dot(a, a))
}

// ------------------------------------------------------------------ persistence

/// Persistent motility and stop signals: configuration and per-cell state (by cell id).
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Polarity {
    pub grid: Grid,
    pub persistent: [bool; CellType::MAX],
    pub max: f64,
    pub decay: f64,
    pub interval: u64,
    /// Whether retractions count as well (+μ cos α for the cell losing the site).
    pub retraction: bool,
    /// Types that receive stop signals (all false without stop signals).
    pub receivers: [bool; CellType::MAX],
    /// Whether the stop signals are checked only at the polarity updates.
    pub at_updates: bool,
    /// Whether a copy into a stopped cell skips the retraction term of the losing cell.
    pub passive: bool,
    /// Displacements over Δt shorter than this (sites) are stops.
    pub min_displacement: f64,
    /// Whether a stop draws a random polarity (else polarity and μ are kept).
    pub random_restart: bool,
    /// Whether a stop's random polarity takes μ from the turning rule (else `restart`).
    pub turn_on_stop: bool,
    /// μ / μ_max after a random restart.
    pub restart: f64,
    /// Whether displacements are taken between centres rounded down to whole sites.
    pub whole_sites: bool,
    /// Unit polarity of each cell (zero until set).
    pub direction: Vec<[f64; 3]>,
    /// μ from the turning rule.
    pub mu: Vec<f64>,
    /// μ in effect (0 while stopped).
    pub propensity: Vec<f64>,
    pub stopped: Vec<bool>,
    /// Centre at the last polarity update.
    pub reference: Vec<[f64; 3]>,
}

impl Polarity {
    fn fit(&mut self, n: usize) {
        if self.direction.len() < n {
            self.direction.resize(n, [0.0; 3]);
            self.mu.resize(n, 0.0);
            self.propensity.resize(n, 0.0);
            self.stopped.resize(n, false);
            self.reference.resize(n, [0.0; 3]);
        }
    }

    /// Random polarities, μ = μ_max, references at the current centres (t = 0).
    pub fn begin(&mut self, state: &State, rng: &mut SimRng) {
        let cells = &state.cells;
        self.fit(cells.len());
        let centre = state.trackers.centre.as_ref().expect("centre watcher");
        for id in cells.ids() {
            if !self.persistent[cells.cell_type(id).index()] {
                continue;
            }
            let i = id.index();
            self.direction[i] = random_direction(rng, self.grid.three_d);
            self.mu[i] = self.max;
            self.propensity[i] = self.max;
            self.stopped[i] = false;
            self.reference[i] = self.at(centre.centre(id).unwrap_or([0.0; 3]));
        }
    }

    /// Starts a cell that has just entered: a random polarity, μ = μ_max and its
    /// reference at its current centre.
    pub fn start(&mut self, id: CellId, editor: &CellEditor<'_>, rng: &mut SimRng) {
        self.fit(editor.cells().len());
        if !self.persistent[editor.cells().cell_type(id).index()] {
            return;
        }
        let i = id.index();
        self.direction[i] = random_direction(rng, self.grid.three_d);
        self.mu[i] = self.max;
        self.propensity[i] = self.max;
        self.stopped[i] = false;
        self.reference[i] = self.at(editor.centre().centre(id).unwrap_or([0.0; 3]));
    }

    /// The position a displacement is measured from: the centre, or with `whole_sites`
    /// the centre rounded down to whole sites.
    #[inline]
    fn at(&self, c: [f64; 3]) -> [f64; 3] {
        if self.whole_sites {
            c.map(f64::floor)
        } else {
            c
        }
    }

    /// New polarity along `d` and μ from the angle between `d` and the old polarity; no
    /// change for a zero displacement.
    fn turn(&mut self, i: usize, d: [f64; 3]) {
        let n = norm(d);
        if n > 0.0 {
            let u = d.map(|x| x / n);
            let cos_beta = dot(u, self.direction[i]);
            self.direction[i] = u;
            self.mu[i] = self.max * libm::exp(-self.decay * (1.0 - cos_beta));
        }
    }

    /// The polarity update of cell `i` from its displacement `d` over Δt: a turn, or a
    /// stop (shorter than `min_displacement`, or zero) handled by `on_stop`.
    fn update(&mut self, i: usize, d: [f64; 3], rng: &mut SimRng) {
        let n = norm(d);
        if n > 0.0 && n >= self.min_displacement {
            self.turn(i, d);
        } else if self.random_restart {
            let r = random_direction(rng, self.grid.three_d);
            if self.turn_on_stop {
                self.turn(i, r);
            } else {
                self.direction[i] = r;
                self.mu[i] = self.max * self.restart;
            }
        }
    }

    /// One MCS: the polarity update every `interval` steps, then the stop signals.
    pub fn step(&mut self, steps: u64, editor: &CellEditor<'_>, rng: &mut SimRng) {
        let cells = editor.cells();
        self.fit(cells.len());
        let centre = editor.centre();
        let update = steps % self.interval == 0;
        let contacts = editor.contacts();
        for id in cells.ids() {
            let t = cells.cell_type(id).index();
            if !self.persistent[t] {
                continue;
            }
            let i = id.index();
            let Some(c) = centre.centre(id) else {
                continue;
            };
            let c = self.at(c);
            if update {
                let d = self.grid.difference(c, self.reference[i]);
                self.update(i, d, rng);
                self.reference[i] = c;
            }
            if self.receivers[t] && self.at_updates {
                // Stopped from an update with a contact to the first without one; the
                // update above has already set the polarity and μ it moves on with.
                if update {
                    self.stopped[i] = contacts.is_some_and(|k| k.get(id) > 0);
                }
            } else if self.receivers[t] {
                let touching = contacts.is_some_and(|k| k.get(id) > 0);
                if touching {
                    self.stopped[i] = true;
                } else if self.stopped[i] {
                    self.stopped[i] = false;
                    let d = self.grid.difference(c, self.reference[i]);
                    self.turn(i, d);
                }
            }
            self.propensity[i] = if self.stopped[i] { 0.0 } else { self.mu[i] };
        }
    }

    /// ΔH = −μ cos α of extending `new` into `site` (currently `old`), plus μ cos α of
    /// `old` with `retraction` (unless `new` is a stopped cell and stopped cells are
    /// passive).
    #[inline]
    pub fn delta(&self, state: &State, site: usize, old: CellId, new: CellId) -> f64 {
        let e = -self.cos_term(state, site, new);
        if !self.retraction
            || (self.passive
                && !new.is_medium()
                && self.stopped.get(new.index()).copied().unwrap_or(false))
        {
            e
        } else {
            e + self.cos_term(state, site, old)
        }
    }

    /// μ cos α of cell `id` and `site` (0 for other cells).
    #[inline]
    fn cos_term(&self, state: &State, site: usize, id: CellId) -> f64 {
        let new = id;
        if new.is_medium() || !self.persistent[state.cells.cell_type(new).index()] {
            return 0.0;
        }
        let i = new.index();
        let mu = self.propensity.get(i).copied().unwrap_or(0.0);
        if mu == 0.0 {
            return 0.0;
        }
        let centre = state.trackers.centre.as_ref().expect("centre watcher");
        let Some(c) = centre.centre(new) else {
            return 0.0;
        };
        let p = self.grid.coords(site).map(|v| v as f64);
        let v = self.grid.difference(p, c);
        let n = norm(v);
        if n == 0.0 {
            return 0.0;
        }
        mu * dot(self.direction[i], v) / n
    }

    pub fn write(&self, w: &mut crate::checkpoint::Writer) {
        w.u64(self.direction.len() as u64);
        for i in 0..self.direction.len() {
            for a in 0..3 {
                w.f64(self.direction[i][a]);
                w.f64(self.reference[i][a]);
            }
            w.f64(self.mu[i]);
            w.f64(self.propensity[i]);
            w.u8(self.stopped[i] as u8);
        }
    }

    pub fn read(&mut self, r: &mut crate::checkpoint::Reader<'_>) -> crate::error::Result<()> {
        let n = r.len(u32::MAX as usize)?;
        self.direction = vec![[0.0; 3]; n];
        self.reference = vec![[0.0; 3]; n];
        self.mu = vec![0.0; n];
        self.propensity = vec![0.0; n];
        self.stopped = vec![false; n];
        for i in 0..n {
            for a in 0..3 {
                self.direction[i][a] = r.f64()?;
                self.reference[i][a] = r.f64()?;
            }
            self.mu[i] = r.f64()?;
            self.propensity[i] = r.f64()?;
            self.stopped[i] = r.u8()? == 1;
        }
        Ok(())
    }

    pub fn hash_into(&self, write: &mut impl FnMut(&[u8])) {
        for i in 0..self.direction.len() {
            for x in self.direction[i].iter().chain(&self.reference[i]) {
                write(&x.to_le_bytes());
            }
            write(&self.propensity[i].to_le_bytes());
        }
    }

    pub fn verify(&self) -> Result<(), String> {
        let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
        if !finite(&self.mu)
            || !finite(&self.propensity)
            || self.direction.iter().any(|d| !finite(d))
        {
            return Err("non-finite polarity".into());
        }
        Ok(())
    }
}

// ------------------------------------------------------------------ dendrites

/// One straight actin bundle.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Bundle {
    /// Coordinates of its first site.
    pub origin: [i64; 3],
    /// Unit direction.
    pub direction: [f64; 3],
    /// Its sites, from the first (empty: waiting to start).
    pub sites: Vec<u32>,
    /// MCS since it started.
    pub age: u32,
    /// Failed extensions in a row.
    pub failures: u32,
    pub retracting: bool,
}

/// Slow retraction on contact: (sensed types, sensing types, p_retr,sp, reach; `None`:
/// face contacts with the bundle's membrane).
pub(crate) type Sensing = (
    [bool; CellType::MAX],
    [bool; CellType::MAX],
    f64,
    Option<u32>,
);

/// Dendrites: configuration and state.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Dendrites {
    pub grid: Grid,
    pub dendritic: [bool; CellType::MAX],
    pub bundles: u32,
    pub energy: f64,
    pub max_growth: u32,
    pub max_failures: u32,
    pub retraction: f64,
    pub stops: [bool; CellType::MAX],
    pub anchored: bool,
    pub half_width: u32,
    /// Slow retraction on contact.
    pub contact: Option<Sensing>,
    /// Protect only bundle sites and their face neighbours (else the 3^d box).
    pub protect_face: bool,
    /// The dendritic cells (ids at t = 0).
    pub cells: Vec<u32>,
    /// Anchor of each (its centre at t = 0).
    pub anchors: Vec<[f64; 3]>,
    /// Bundles of each.
    pub state: Vec<Vec<Bundle>>,
    pub count: Vec<u32>,
    pub near: Vec<u32>,
}

impl Dendrites {
    /// Finds the dendritic cells and their anchors; every bundle waits to start (t = 0).
    pub fn begin(&mut self, state: &State) {
        let cells = &state.cells;
        self.cells = cells
            .ids()
            .filter(|&id| self.dendritic[cells.cell_type(id).index()])
            .map(|id| id.get())
            .collect();
        self.anchors = self
            .grid
            .centres(&state.lattice, &self.cells)
            .into_iter()
            .map(|c| c.unwrap_or([0.0; 3]))
            .collect();
        self.state = vec![vec![Bundle::default(); self.bundles as usize]; self.cells.len()];
        let n = state.lattice.len();
        self.count = vec![0; n];
        self.near = vec![0; n];
    }

    fn add(&mut self, s: usize) {
        self.count[s] += 1;
        let near = &mut self.near;
        self.grid.for_box(s, 1, |n| near[n] += 1);
    }

    fn remove(&mut self, s: usize) {
        self.count[s] -= 1;
        let near = &mut self.near;
        self.grid.for_box(s, 1, |n| near[n] -= 1);
    }

    /// Whether a site of `id` in the box around `site` carries a bundle of `id`.
    #[inline]
    fn next_to_bundle(&self, lattice: &Lattice, site: usize, id: CellId) -> bool {
        if self.near[site] == 0 {
            return false;
        }
        let sites = lattice.sites();
        self.grid
            .any_in_box(site, 1, |n| self.count[n] > 0 && sites[n] == id)
    }

    /// Whether `site` is a bundle site of `id` or shares a face with one.
    #[inline]
    fn on_or_beside_bundle(&self, lattice: &Lattice, site: usize, id: CellId) -> bool {
        if self.near[site] == 0 {
            return false;
        }
        let sites = lattice.sites();
        (self.count[site] > 0 && sites[site] == id)
            || self
                .grid
                .any_face_neighbour(site, |n| self.count[n] > 0 && sites[n] == id)
    }

    /// Whether a copy may take `site` from `old`.
    #[inline]
    pub fn allows(&self, state: &State, site: usize, old: CellId) -> bool {
        if old.is_medium() || !self.dendritic[state.cells.cell_type(old).index()] {
            return true;
        }
        if self.protect_face {
            !self.on_or_beside_bundle(&state.lattice, site, old)
        } else {
            !self.next_to_bundle(&state.lattice, site, old)
        }
    }

    /// −E_extend for a copy of a dendritic cell into the box of one of its bundle sites.
    #[inline]
    pub fn delta(&self, state: &State, site: usize, new: CellId) -> f64 {
        if new.is_medium()
            || !self.dendritic[state.cells.cell_type(new).index()]
            || !self.next_to_bundle(&state.lattice, site, new)
        {
            return 0.0;
        }
        -self.energy
    }

    /// Starts bundle `b` of cell `k` at a site of the cell drawn in the start cube.
    fn start(&mut self, k: usize, b: usize, centre: [f64; 3], lattice: &Lattice, rng: &mut SimRng) {
        let id = CellId::new(self.cells[k]);
        let h = self.half_width as i64;
        let side = 2 * self.half_width + 1;
        let c = centre.map(|v| libm::round(v) as i64);
        let draws = side.pow(if self.grid.three_d { 3 } else { 2 });
        for _ in 0..draws {
            let mut p = c;
            p[0] += uniform_below(rng, side) as i64 - h;
            p[1] += uniform_below(rng, side) as i64 - h;
            if self.grid.three_d {
                p[2] += uniform_below(rng, side) as i64 - h;
            }
            if let Some(s) = self.grid.site(p)
                && lattice.get(s) == id
            {
                let direction = random_direction(rng, self.grid.three_d);
                self.state[k][b] = Bundle {
                    origin: self.grid.coords(s),
                    direction,
                    sites: vec![s as u32],
                    age: 0,
                    failures: 0,
                    retracting: false,
                };
                self.add(s);
                return;
            }
        }
    }

    /// Whether the bundle senses a cell of a sensed type: a site of one within `reach`
    /// of a site of the bundle or, without `reach`, sharing a face with a site of the
    /// dendritic cell in the box of a bundle site (the bundle's membrane).
    fn senses(&self, k: usize, b: usize, cells: &Cells, lattice: &Lattice) -> bool {
        let Some((with, _, _, reach)) = &self.contact else {
            return false;
        };
        let sites = lattice.sites();
        let sensed = |n: usize| with[cells.cell_type(sites[n]).index()];
        let bundle = &self.state[k][b].sites;
        match reach {
            Some(r) => bundle
                .iter()
                .any(|&s| self.grid.any_in_box(s as usize, *r as i64, sensed)),
            None => {
                let id = CellId::new(self.cells[k]);
                bundle.iter().any(|&s| {
                    self.grid.any_in_box(s as usize, 1, |q| {
                        sites[q] == id && self.grid.any_face_neighbour(q, sensed)
                    })
                })
            }
        }
    }

    /// One MCS of every bundle of every dendritic cell, in order.
    pub fn step(&mut self, editor: &CellEditor<'_>, rng: &mut SimRng) {
        let (lattice, cells) = (editor.lattice(), editor.cells());
        for k in 0..self.cells.len() {
            let id = CellId::new(self.cells[k]);
            if cells.area(id) == 0 {
                continue;
            }
            let centre = if self.anchored {
                self.anchors[k]
            } else {
                match editor.centre().centre(id) {
                    Some(c) => c,
                    None => continue,
                }
            };
            let sensing = self
                .contact
                .as_ref()
                .is_some_and(|c| c.1[cells.cell_type(id).index()]);
            for b in 0..self.state[k].len() {
                if self.state[k][b].sites.is_empty() {
                    self.start(k, b, centre, lattice, rng);
                    continue;
                }
                if !self.state[k][b].retracting {
                    self.extend(k, b, id, lattice, cells);
                    continue;
                }
                let p = self.retraction;
                let u = uniform_unit(rng);
                let retract = match (&self.contact, sensing) {
                    (Some((_, _, p_sp, _)), true) => {
                        let (lo, hi) = (p.min(*p_sp), p.max(*p_sp));
                        if u < lo {
                            true
                        } else if u >= hi {
                            false
                        } else if self.senses(k, b, cells, lattice) {
                            u < *p_sp
                        } else {
                            u < p
                        }
                    }
                    _ => u < p,
                };
                if retract {
                    let s = self.state[k][b].sites.pop().expect("a bundle site") as usize;
                    self.remove(s);
                    if self.state[k][b].sites.is_empty() {
                        self.start(k, b, centre, lattice, rng);
                    }
                }
            }
        }
    }

    /// One extension attempt of a growing bundle.
    fn extend(&mut self, k: usize, b: usize, id: CellId, lattice: &Lattice, cells: &Cells) {
        let bundle = &self.state[k][b];
        let step = bundle.sites.len() as f64;
        let p: [i64; 3] = std::array::from_fn(|a| {
            bundle.origin[a] + libm::round(step * bundle.direction[a]) as i64
        });
        let mut grew = None;
        let mut retract = false;
        let mut failures = bundle.failures;
        match self.grid.site(p) {
            None => retract = true,
            Some(s) => {
                let other = lattice.get(s);
                if other == id {
                    grew = Some(s);
                    failures = 0;
                } else if self.stops[cells.cell_type(other).index()] {
                    retract = true;
                } else {
                    failures += 1;
                    retract = failures >= self.max_failures;
                }
            }
        }
        if let Some(s) = grew {
            self.add(s);
        }
        let bundle = &mut self.state[k][b];
        if let Some(s) = grew {
            bundle.sites.push(s as u32);
        }
        bundle.age += 1;
        bundle.failures = failures;
        bundle.retracting = retract || bundle.age >= self.max_growth;
    }

    /// Recounts `count` and `near` from the bundles.
    pub fn recount(&self) -> (Vec<u32>, Vec<u32>) {
        let mut count = vec![0u32; self.count.len()];
        let mut near = vec![0u32; self.near.len()];
        for bundles in &self.state {
            for bundle in bundles {
                for &s in &bundle.sites {
                    count[s as usize] += 1;
                    self.grid.for_box(s as usize, 1, |n| near[n] += 1);
                }
            }
        }
        (count, near)
    }

    pub fn verify(&self, lattice: &Lattice) -> Result<(), String> {
        if (self.count.clone(), self.near.clone()) != self.recount() {
            return Err("bundle counts out of step with the bundles".into());
        }
        for (k, bundles) in self.state.iter().enumerate() {
            let id = self.cells[k];
            if bundles
                .iter()
                .flat_map(|b| &b.sites)
                .any(|&s| lattice.get(s as usize).get() != id)
            {
                return Err(format!(
                    "a bundle site of cell {id} belongs to another cell"
                ));
            }
        }
        Ok(())
    }

    /// Bundle sites in total and growing bundles.
    pub fn totals(&self) -> (u64, u64) {
        let mut sites = 0u64;
        let mut growing = 0u64;
        for b in self.state.iter().flatten() {
            sites += b.sites.len() as u64;
            growing += (!b.sites.is_empty() && !b.retracting) as u64;
        }
        (sites, growing)
    }

    pub fn write(&self, w: &mut crate::checkpoint::Writer) {
        w.u64(self.cells.len() as u64);
        for k in 0..self.cells.len() {
            w.u32(self.cells[k]);
            for &x in &self.anchors[k] {
                w.f64(x);
            }
            w.u64(self.state[k].len() as u64);
            for b in &self.state[k] {
                for a in 0..3 {
                    w.u64(b.origin[a] as u64);
                    w.f64(b.direction[a]);
                }
                w.u32(b.age);
                w.u32(b.failures);
                w.u8(b.retracting as u8);
                w.u64(b.sites.len() as u64);
                for &s in &b.sites {
                    w.u32(s);
                }
            }
        }
    }

    pub fn read(
        &mut self,
        r: &mut crate::checkpoint::Reader<'_>,
        sites: usize,
    ) -> crate::error::Result<()> {
        let bad =
            || crate::error::SimulationError::invalid("checkpoint", "does not fit the project");
        let limit = u32::MAX as usize;
        let n = r.len(limit)?;
        self.cells = Vec::with_capacity(n);
        self.anchors = Vec::with_capacity(n);
        self.state = Vec::with_capacity(n);
        for _ in 0..n {
            self.cells.push(r.u32()?);
            let mut a = [0.0; 3];
            for v in &mut a {
                *v = r.f64()?;
            }
            self.anchors.push(a);
            let m = r.len(limit)?;
            let mut bundles = Vec::with_capacity(m);
            for _ in 0..m {
                let mut b = Bundle::default();
                for a in 0..3 {
                    b.origin[a] = r.u64()? as i64;
                    b.direction[a] = r.f64()?;
                }
                b.age = r.u32()?;
                b.failures = r.u32()?;
                b.retracting = r.u8()? == 1;
                let len = r.len(limit)?;
                for _ in 0..len {
                    let s = r.u32()?;
                    if s as usize >= sites {
                        return Err(bad());
                    }
                    b.sites.push(s);
                }
                bundles.push(b);
            }
            self.state.push(bundles);
        }
        self.count = vec![0; sites];
        self.near = vec![0; sites];
        let (count, near) = self.recount();
        self.count = count;
        self.near = near;
        Ok(())
    }

    pub fn hash_into(&self, write: &mut impl FnMut(&[u8])) {
        for b in self.state.iter().flatten() {
            write(&(b.sites.len() as u64).to_le_bytes());
            for &s in &b.sites {
                write(&s.to_le_bytes());
            }
            for x in b.direction {
                write(&x.to_le_bytes());
            }
            write(&[b.retracting as u8]);
        }
    }
}
