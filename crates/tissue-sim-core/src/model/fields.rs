//! Diffusing fields on the cell lattice (CompuCell3D's `KernelDiffusionSolver` and
//! `FlexibleDiffusionSolverFE`).
//!
//! A field holds one value per lattice site. Each MCS a field runs, in order:
//!
//! 1. **Fixed values**: sites of a `fixed` type take its value.
//! 2. **Secretion and uptake**, per site, by the type of the cell there:
//!    c ← c + secretion(τ); then, with c₀ the value before secretion, c ← c − max(τ) if
//!    relative(τ)·c₀ > max(τ), else c ← c − relative(τ)·c₀.
//! 3. **Diffusion**, by one of two solvers:
//!    * `kernel` (one convolution per MCS): the lattice is cut into blocks of
//!      `coarse_grain`³ sites; each block reads the value at its corner site, the corner
//!      values are convolved with the kernel, and the result is written to every site
//!      of the block. The kernel holds the block offsets of the first `order` distance
//!      shells and the block itself, with weights exp(−(g·d)²/(4D)) (g the coarse-grain
//!      factor, d the offset length in blocks) normalised to sum 1, then multiplied by
//!      exp(−decay). Periodic axes only.
//!    * `explicit` (`steps_per_mcs` forward-Euler steps, each preceded by steps 1–2):
//!      c ← c + D(Σ_faces c_n − n·c) − decay·c, with n the face neighbours that exist
//!      (a missing neighbour is a no-flux edge) and no decay in `no_decay_in` types.
//!
//! The arithmetic is plain IEEE in a fixed order and the weights use `libm::exp`, so the
//! native and WebAssembly builds give the same values.

use crate::biology::{FieldConfig, FieldSolverConfig, listed, type_index};
use crate::cell::{CellTypes, Cells};
use crate::config::SimulationConfig;
use crate::lattice::Lattice;
use crate::neighborhood::BoundaryCondition;

const MAX: usize = crate::cell::CellType::MAX;

/// A field and its solver.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Field {
    pub name: String,
    /// Value per lattice site.
    pub values: Vec<f64>,
    fixed: [Option<f64>; MAX],
    secretion: [f64; MAX],
    /// `(max, relative)` per type.
    uptake: [Option<(f64, f64)>; MAX],
    /// Whether the sources run only in the first sub-step of an MCS.
    once_per_mcs: bool,
    /// `(secreting type, neighbour types, rate)` of `secretion_on_contact`.
    contact_secretion: Vec<(usize, [bool; MAX], f64)>,
    /// `(index of the other field, coefficient)` of `coupling`.
    pub coupling: Vec<(usize, f64)>,
    sources: bool,
    solver: Solver,
    /// Second buffer of the explicit solver (not part of the state).
    scratch: Vec<f64>,
    /// Scratch: the sites of `secretion_on_contact`, rebuilt every MCS.
    contact_sites: Vec<(usize, f64)>,
}

#[derive(Clone, Debug, PartialEq)]
enum Solver {
    Kernel(Kernel),
    Explicit {
        steps: u32,
        diffusion: f64,
        decay: f64,
        no_decay: [bool; MAX],
        no_diffuse: [bool; MAX],
        dims: [usize; 3],
        periodic: [bool; 3],
        hex: bool,
    },
}

/// The convolution of the kernel solver, on a grid padded with periodic images.
#[derive(Clone, Debug, PartialEq)]
struct Kernel {
    /// Coarse-grain factor per axis (1 along an axis of length 1).
    grain: [usize; 3],
    /// Fine lattice dimensions.
    dims: [usize; 3],
    /// Coarse grid dimensions.
    coarse: [usize; 3],
    /// Halo width per axis (blocks).
    halo: [usize; 3],
    /// Padded grid dimensions.
    padded: [usize; 3],
    /// Linear offsets into the padded grid, grouped by weight (self first).
    offsets: Vec<isize>,
    /// For each group, its weight and the end of its run in `offsets`.
    groups: Vec<(f64, usize)>,
    /// Scratch: corner values with halo.
    pad: Vec<f64>,
}

impl Field {
    pub fn new(config: &FieldConfig, sim: &SimulationConfig, types: &CellTypes) -> Self {
        let n = sim.geometry().len();
        let dims = [sim.width, sim.height, sim.depth].map(|v| v as usize);
        let fixed = listed(&config.fixed, types);
        let secretion = listed(&config.secretion, types).map(|v| v.unwrap_or(0.0));
        let uptake = listed(&config.uptake, types).map(|u| u.map(|u| (u.max, u.relative)));
        let mut no_decay = [false; MAX];
        for name in &config.no_decay_in {
            no_decay[type_index(types, name).expect("validated type")] = true;
        }
        let mut no_diffuse = [false; MAX];
        for name in &config.no_diffuse_to {
            no_diffuse[type_index(types, name).expect("validated type")] = true;
        }
        let contact_secretion: Vec<(usize, [bool; MAX], f64)> = config
            .secretion_on_contact
            .iter()
            .map(|s| {
                let mut with = [false; MAX];
                for name in &s.with {
                    with[type_index(types, name).expect("validated type")] = true;
                }
                (
                    type_index(types, &s.cell_type).expect("validated type"),
                    with,
                    s.rate,
                )
            })
            .collect();
        let coupling = config
            .coupling
            .iter()
            .map(|c| {
                (
                    sim.fields
                        .iter()
                        .position(|f| f.name == c.field)
                        .expect("validated field"),
                    c.coefficient,
                )
            })
            .collect();
        let b = sim.boundary_condition;
        let periodic = [b.x, b.y, b.z].map(|c| c == BoundaryCondition::Periodic);
        let solver = match config.solver {
            FieldSolverConfig::Kernel {
                order,
                coarse_grain,
            } => Solver::Kernel(Kernel::new(
                dims,
                order,
                coarse_grain as usize,
                config.diffusion,
                config.decay,
            )),
            FieldSolverConfig::Explicit { steps_per_mcs } => Solver::Explicit {
                steps: steps_per_mcs,
                diffusion: config.diffusion,
                decay: config.decay,
                no_decay,
                no_diffuse,
                dims,
                periodic,
                hex: sim.geometry().is_hex(),
            },
        };
        let mut values = vec![config.initial; n];
        if config.initial_slope != [0.0; 3] {
            let [sx, sy, sz] = config.initial_slope;
            let (w, h) = (dims[0], dims[1]);
            for (s, v) in values.iter_mut().enumerate() {
                let (x, y, z) = (s % w, (s / w) % h, s / (w * h));
                *v += sx * x as f64 + sy * y as f64 + sz * z as f64;
            }
        }
        Self {
            name: config.name.clone(),
            values,
            sources: fixed.iter().any(Option::is_some)
                || secretion.iter().any(|&s| s != 0.0)
                || uptake.iter().any(Option::is_some),
            fixed,
            secretion,
            uptake,
            once_per_mcs: config.secretion_once_per_mcs,
            contact_secretion,
            coupling,
            solver,
            scratch: Vec::new(),
            contact_sites: Vec::new(),
        }
    }

    /// Sub-steps of one MCS: the explicit solver's steps, 1 for the kernel solver.
    pub fn sub_steps(&self) -> u32 {
        match &self.solver {
            Solver::Explicit { steps, .. } => *steps,
            Solver::Kernel(_) => 1,
        }
    }

    /// One sub-step of this field (the whole MCS for the kernel solver). `coupling`
    /// holds, per site, Σ coefficient·c_other read from the other fields at the start of
    /// this sub-step (empty without `coupling`); it multiplies the site's own value, as
    /// CompuCell3D's bilinear `CouplingTerm` does. `first` marks the first sub-step of
    /// the MCS, where the contact secretion is rebuilt.
    pub fn step_once(&mut self, lattice: &Lattice, cells: &Cells, coupling: &[f64], first: bool) {
        let sources_now = first || !self.once_per_mcs;
        let mut contacts = std::mem::take(&mut self.contact_sites);
        if first {
            contacts.clear();
        }
        if !self.contact_secretion.is_empty() && first {
            let (dims, periodic, hex) = match &self.solver {
                Solver::Explicit {
                    dims,
                    periodic,
                    hex,
                    ..
                } => (*dims, *periodic, *hex),
                Solver::Kernel(k) => (k.dims, [true; 3], false),
            };
            contact_sites(
                &mut contacts,
                &self.contact_secretion,
                lattice,
                cells,
                dims,
                periodic,
                hex,
            );
        }
        match &mut self.solver {
            Solver::Kernel(kernel) => {
                if self.sources && sources_now {
                    sources(
                        &mut self.values,
                        &self.fixed,
                        &self.secretion,
                        &self.uptake,
                        lattice,
                        cells,
                    );
                }
                if sources_now {
                    for &(site, rate) in &contacts {
                        self.values[site] += rate;
                    }
                }
                let _ = coupling;
                kernel.diffuse(&mut self.values);
            }
            Solver::Explicit {
                steps: _,
                diffusion,
                decay,
                no_decay,
                no_diffuse,
                dims,
                periodic,
                hex,
            } => {
                let mut next = std::mem::take(&mut self.scratch);
                next.resize(self.values.len(), 0.0);
                // The sites with a source and their types: the lattice does not change
                // during the steps of one MCS, and a site without one is left unchanged.
                let active: Vec<(usize, usize)> = if self.sources && sources_now {
                    let types = cells.types();
                    lattice
                        .sites()
                        .iter()
                        .enumerate()
                        .map(|(s, id)| (s, types[id.index()].index()))
                        .filter(|&(_, t)| {
                            self.fixed[t].is_some()
                                || self.secretion[t] != 0.0
                                || self.uptake[t].is_some()
                        })
                        .collect()
                } else {
                    Vec::new()
                };
                if sources_now {
                    for &(site, t) in &active {
                        source(
                            &mut self.values[site],
                            t,
                            &self.fixed,
                            &self.secretion,
                            &self.uptake,
                        );
                    }
                    for &(site, rate) in &contacts {
                        self.values[site] += rate;
                    }
                }
                explicit_step(
                    &self.values,
                    &mut next,
                    ExplicitStep {
                        diffusion: *diffusion,
                        decay: *decay,
                        no_decay,
                        no_diffuse,
                        dims: *dims,
                        periodic: *periodic,
                        hex: *hex,
                    },
                    coupling,
                    lattice,
                    cells,
                );
                std::mem::swap(&mut self.values, &mut next);
                self.scratch = next;
            }
        }
        self.contact_sites = contacts;
    }
}

/// The sites where a `secretion_on_contact` row applies, with the rate to add. A site of
/// a cell of the row's type qualifies when one of its face neighbours holds a *different*
/// cell (or the medium) of one of the row's `with` types. Rows add up.
fn contact_sites(
    out: &mut Vec<(usize, f64)>,
    rows: &[(usize, [bool; MAX], f64)],
    lattice: &Lattice,
    cells: &Cells,
    dims: [usize; 3],
    periodic: [bool; 3],
    hex: bool,
) {
    let types = cells.types();
    let sites = lattice.sites();
    let type_of = |s: usize| types[sites[s].index()].index();
    for (s, &id) in sites.iter().enumerate() {
        let t = type_of(s);
        let mut rate = 0.0;
        for &(secreting, with, r) in rows {
            if secreting != t {
                continue;
            }
            let mut touching = false;
            for_each_face(dims, periodic, hex, s, |n| {
                if sites[n] != id && with[type_of(n)] {
                    touching = true;
                }
            });
            if touching {
                rate += r;
            }
        }
        if rate != 0.0 {
            out.push((s, rate));
        }
    }
}

/// Calls `f` with each face neighbour of `site` that exists.
#[inline]
fn for_each_face(
    dims: [usize; 3],
    periodic: [bool; 3],
    hex: bool,
    site: usize,
    mut f: impl FnMut(usize),
) {
    let [w, h, d] = dims;
    let (x, y, z) = (site % w, (site / w) % h, site / (w * h));
    if hex {
        hex_faces(w, h, periodic, x, y, &mut f);
        return;
    }
    let plane = w * h;
    let mut axis = |c: usize, n: usize, stride: usize, k: usize| {
        if n == 1 {
            return;
        }
        if c + 1 < n {
            f(site + stride);
        } else if periodic[k] {
            f(site - (n - 1) * stride);
        }
        if c > 0 {
            f(site - stride);
        } else if periodic[k] {
            f(site + (n - 1) * stride);
        }
    };
    axis(x, w, 1, 0);
    axis(y, h, w, 1);
    axis(z, d, plane, 2);
}

/// Calls `f` with each of the six nearest neighbours of `(x, y)` on a 2D hexagonal
/// lattice that exists. The even rows sit half a site to the right of the odd ones, so
/// the two neighbours in an adjacent row are at `x` and `x + 1` from an even row and at
/// `x - 1` and `x` from an odd one.
#[inline]
fn hex_faces(
    w: usize,
    h: usize,
    periodic: [bool; 3],
    x: usize,
    y: usize,
    f: &mut impl FnMut(usize),
) {
    let along = |c: usize, n: usize, up: bool, axis: usize| -> Option<usize> {
        if up {
            if c + 1 < n {
                Some(c + 1)
            } else if periodic[axis] {
                Some(0)
            } else {
                None
            }
        } else if c > 0 {
            Some(c - 1)
        } else if periodic[axis] {
            Some(n - 1)
        } else {
            None
        }
    };
    if let Some(v) = along(x, w, false, 0) {
        f(y * w + v);
    }
    if let Some(v) = along(x, w, true, 0) {
        f(y * w + v);
    }
    let shifted = |c: isize| -> Option<usize> {
        if (0..w as isize).contains(&c) {
            Some(c as usize)
        } else if periodic[0] {
            Some(c.rem_euclid(w as isize) as usize)
        } else {
            None
        }
    };
    let (dl, dr) = hex_row_shift(y);
    let columns = [shifted(x as isize + dl), shifted(x as isize + dr)];
    for row in [along(y, h, false, 1), along(y, h, true, 1)]
        .into_iter()
        .flatten()
    {
        for c in columns.into_iter().flatten() {
            f(row * w + c);
        }
    }
}

/// The two column offsets that reach the neighbours of row `y` in an adjacent row of a
/// hexagonal lattice: `(0, +1)` from an even row, `(-1, 0)` from an odd one.
#[inline]
pub(crate) const fn hex_row_shift(y: usize) -> (isize, isize) {
    if y % 2 == 0 { (0, 1) } else { (-1, 0) }
}

/// The parameters of one forward-Euler step.
#[derive(Clone, Copy)]
struct ExplicitStep<'a> {
    diffusion: f64,
    decay: f64,
    no_decay: &'a [bool; MAX],
    no_diffuse: &'a [bool; MAX],
    dims: [usize; 3],
    periodic: [bool; 3],
    /// Whether the lattice is hexagonal (2D, six nearest neighbours).
    hex: bool,
}

/// Fixed values, then secretion and uptake, per site.
fn sources(
    values: &mut [f64],
    fixed: &[Option<f64>; MAX],
    secretion: &[f64; MAX],
    uptake: &[Option<(f64, f64)>; MAX],
    lattice: &Lattice,
    cells: &Cells,
) {
    let types = cells.types();
    for (c, id) in values.iter_mut().zip(lattice.sites()) {
        source(c, types[id.index()].index(), fixed, secretion, uptake);
    }
}

/// The sources of one site of type `t`.
#[inline]
fn source(
    c: &mut f64,
    t: usize,
    fixed: &[Option<f64>; MAX],
    secretion: &[f64; MAX],
    uptake: &[Option<(f64, f64)>; MAX],
) {
    if let Some(v) = fixed[t] {
        *c = v;
    }
    let before = *c;
    let s = secretion[t];
    if s != 0.0 {
        *c += s;
    }
    if let Some((max, relative)) = uptake[t] {
        let u = relative * before;
        *c -= if u > max { max } else { u };
    }
}

fn explicit_step(
    values: &[f64],
    next: &mut [f64],
    p: ExplicitStep<'_>,
    coupling: &[f64],
    lattice: &Lattice,
    cells: &Cells,
) {
    let ExplicitStep {
        diffusion,
        decay,
        no_decay,
        no_diffuse,
        dims,
        periodic,
        hex,
    } = p;
    if hex {
        hex_explicit_step(values, next, p, coupling, lattice, cells);
        return;
    }
    let [w, h, d] = dims;
    let types = cells.types();
    let sites = lattice.sites();
    // Neighbour index along an axis, or `None` beyond a no-flux edge.
    let wrap = |c: usize, n: usize, up: bool, axis: usize| -> Option<usize> {
        if up {
            if c + 1 < n {
                Some(c + 1)
            } else if periodic[axis] {
                Some(0)
            } else {
                None
            }
        } else if c > 0 {
            Some(c - 1)
        } else if periodic[axis] {
            Some(n - 1)
        } else {
            None
        }
    };
    let three_d = d > 1;
    let decays = decay != 0.0;
    let exempt = no_decay.iter().any(|&b| b);
    let blocked = no_diffuse.iter().any(|&b| b);
    let couples = !coupling.is_empty();
    let blocks = |i: usize| blocked && no_diffuse[types[sites[i].index()].index()];
    for z in 0..d {
        // Rows of the planes below and above (or `None`).
        let (zm, zp) = if three_d {
            (wrap(z, d, false, 2), wrap(z, d, true, 2))
        } else {
            (None, None)
        };
        for y in 0..h {
            let (ym, yp) = (wrap(y, h, false, 1), wrap(y, h, true, 1));
            let row = (z * h + y) * w;
            let rows = [
                ym.map(|v| (z * h + v) * w),
                yp.map(|v| (z * h + v) * w),
                zm.map(|v| (v * h + y) * w),
                zp.map(|v| (v * h + y) * w),
            ];
            // The inner sites of a row with all its neighbour rows: the arithmetic of the
            // general loop below, in the same order, without its branches.
            let mut inner = 0..0;
            if let [Some(a), Some(b), Some(e), Some(f)] = rows
                && w > 2
                && !exempt
                && !blocked
            {
                inner = 1..w - 1;
                let n = w - 2;
                let at = |start: usize| &values[start..start + n];
                let (left, mid, right) = (at(row), at(row + 1), at(row + 2));
                let (a, b, e, f) = (at(a + 1), at(b + 1), at(e + 1), at(f + 1));
                let add = if couples {
                    &coupling[row + 1..row + 1 + n]
                } else {
                    &[][..]
                };
                let out = &mut next[row + 1..row + 1 + n];
                for x in 0..n {
                    let c = mid[x];
                    let sum = left[x] + right[x] + a[x] + b[x] + e[x] + f[x];
                    let v = c + diffusion * (sum - 6.0 * c);
                    let v = if decays { v - decay * c } else { v };
                    out[x] = if couples { v + add[x] * c } else { v };
                }
            }
            for x in (0..w).filter(|x| !inner.contains(x)) {
                let i = row + x;
                let c = values[i];
                // A site the field does not diffuse to does not diffuse, but still
                // decays unless its type is exempt, as CompuCell3D's `DoNotDiffuseTo`
                // does (it writes the value, decayed, and skips the rest).
                if blocks(i) {
                    next[i] = if decays && (!exempt || !no_decay[types[sites[i].index()].index()]) {
                        c - decay * c
                    } else {
                        c
                    };
                    continue;
                }
                // Faces in a fixed order: −x, +x, −y, +y, −z, +z.
                let (xm, xp) = (wrap(x, w, false, 0), wrap(x, w, true, 0));
                let mut sum = 0.0;
                let mut count = 0.0;
                let mut face = |n: usize| {
                    if !blocks(n) {
                        sum += values[n];
                        count += 1.0;
                    }
                };
                if let Some(v) = xm {
                    face(row + v);
                }
                if let Some(v) = xp {
                    face(row + v);
                }
                for r in rows.iter().flatten() {
                    face(r + x);
                }
                let mut v = c + diffusion * (sum - count * c);
                if decays && (!exempt || !no_decay[types[sites[i].index()].index()]) {
                    v -= decay * c;
                }
                if couples {
                    v += coupling[i] * c;
                }
                next[i] = v;
            }
        }
    }
}

/// One forward-Euler step on a 2D hexagonal lattice: every site has six nearest
/// neighbours, all at distance 1, so the stencil is `c + D·(Σ6 − 6c)`, the same form the
/// square lattice uses with four. A site the field does not diffuse to keeps its value
/// (decayed, unless its type is exempt) and offers no flux to its neighbours, as
/// CompuCell3D's `DoNotDiffuseTo` does.
fn hex_explicit_step(
    values: &[f64],
    next: &mut [f64],
    p: ExplicitStep<'_>,
    coupling: &[f64],
    lattice: &Lattice,
    cells: &Cells,
) {
    let ExplicitStep {
        diffusion,
        decay,
        no_decay,
        no_diffuse,
        dims,
        periodic,
        ..
    } = p;
    let [w, h, _] = dims;
    let types = cells.types();
    let sites = lattice.sites();
    let decays = decay != 0.0;
    let exempt = no_decay.iter().any(|&b| b);
    let blocked = no_diffuse.iter().any(|&b| b);
    let couples = !coupling.is_empty();
    let blocks = |i: usize| blocked && no_diffuse[types[sites[i].index()].index()];
    let wrap = |c: isize, n: usize, axis: usize| -> Option<usize> {
        if (0..n as isize).contains(&c) {
            Some(c as usize)
        } else if periodic[axis] {
            Some(c.rem_euclid(n as isize) as usize)
        } else {
            None
        }
    };
    for y in 0..h {
        let (dl, dr) = hex_row_shift(y);
        let rows: [Option<usize>; 2] = [
            wrap(y as isize - 1, h, 1).map(|v| v * w),
            wrap(y as isize + 1, h, 1).map(|v| v * w),
        ];
        let row = y * w;
        // The inner columns of a row with both neighbour rows: the arithmetic of the
        // general loop below, in the same order, without its branches.
        let mut inner = 0..0;
        if let [Some(above), Some(below)] = rows
            && w > 2
            && !exempt
            && !blocked
        {
            // `dl` is 0 or −1 and `dr` is +1 or 0, so columns 1 … w−2 reach all six
            // neighbours without wrapping, whichever parity the row has.
            let (lo, hi) = (1usize, w - 1);
            if lo < hi {
                inner = lo..hi;
                let n = hi - lo;
                let at = |start: usize, shift: isize| {
                    let s = (start as isize + lo as isize + shift) as usize;
                    &values[s..s + n]
                };
                let (left, mid, right) = (at(row, -1), at(row, 0), at(row, 1));
                let (al, ar) = (at(above, dl), at(above, dr));
                let (bl, br) = (at(below, dl), at(below, dr));
                let add = if couples {
                    &coupling[row + lo..row + lo + n]
                } else {
                    &[][..]
                };
                let out = &mut next[row + lo..row + lo + n];
                for x in 0..n {
                    let c = mid[x];
                    let sum = left[x] + right[x] + al[x] + ar[x] + bl[x] + br[x];
                    let v = c + diffusion * (sum - 6.0 * c);
                    let v = if decays { v - decay * c } else { v };
                    out[x] = if couples { v + add[x] * c } else { v };
                }
            }
        }
        for x in (0..w).filter(|x| !inner.contains(x)) {
            let i = row + x;
            let c = values[i];
            if blocks(i) {
                next[i] = if decays && (!exempt || !no_decay[types[sites[i].index()].index()]) {
                    c - decay * c
                } else {
                    c
                };
                continue;
            }
            let mut sum = 0.0;
            let mut count = 0.0;
            let mut face = |n: usize| {
                if !blocks(n) {
                    sum += values[n];
                    count += 1.0;
                }
            };
            for d in [-1isize, 1] {
                if let Some(v) = wrap(x as isize + d, w, 0) {
                    face(row + v);
                }
            }
            for r in rows.into_iter().flatten() {
                for d in [dl, dr] {
                    if let Some(v) = wrap(x as isize + d, w, 0) {
                        face(r + v);
                    }
                }
            }
            let mut v = c + diffusion * (sum - count * c);
            if decays && (!exempt || !no_decay[types[sites[i].index()].index()]) {
                v -= decay * c;
            }
            if couples {
                v += coupling[i] * c;
            }
            next[i] = v;
        }
    }
}

/// The squared lengths of the first `order` distance shells of integer offsets in
/// `dim` dimensions, in increasing order.
fn shells(dim: usize, order: u32) -> Vec<i64> {
    let mut reach = 1i64;
    loop {
        let mut d2: Vec<i64> = Vec::new();
        let zs = if dim == 3 { -reach..=reach } else { 0..=0 };
        for z in zs {
            for y in -reach..=reach {
                for x in -reach..=reach {
                    let s = x * x + y * y + z * z;
                    // Every length up to `reach` is complete within the cube.
                    if s > 0 && s <= reach * reach {
                        d2.push(s);
                    }
                }
            }
        }
        d2.sort_unstable();
        d2.dedup();
        if d2.len() >= order as usize {
            d2.truncate(order as usize);
            return d2;
        }
        reach += 1;
    }
}

impl Kernel {
    fn new(dims: [usize; 3], order: u32, grain: usize, diffusion: f64, decay: f64) -> Self {
        let dim = if dims[2] > 1 { 3 } else { 2 };
        let grain = dims.map(|n| if n > 1 { grain } else { 1 });
        let coarse: [usize; 3] = std::array::from_fn(|k| dims[k] / grain[k]);
        let shells = shells(dim, order);
        let limit = *shells.last().expect("order ≥ 1");
        let r = (limit as f64).sqrt().floor() as i64;
        let reach = [r, r, if dim == 3 { r } else { 0 }];
        let halo = reach.map(|v| v as usize);
        let padded: [usize; 3] = std::array::from_fn(|k| coarse[k] + 2 * halo[k]);
        let g = grain[0] as f64;
        let weight = |d2: i64| libm::exp(-(g * g * d2 as f64) / (4.0 * diffusion));
        // Weights per shell, the block itself first, normalised to sum 1.
        let mut groups_d2: Vec<(i64, Vec<[i64; 3]>)> = vec![(0, vec![[0, 0, 0]])];
        for &d2 in &shells {
            let mut members = Vec::new();
            for z in -reach[2]..=reach[2] {
                for y in -reach[1]..=reach[1] {
                    for x in -reach[0]..=reach[0] {
                        if x * x + y * y + z * z == d2 {
                            members.push([x, y, z]);
                        }
                    }
                }
            }
            groups_d2.push((d2, members));
        }
        let total: f64 = groups_d2
            .iter()
            .map(|(d2, m)| weight(*d2) * m.len() as f64)
            .sum();
        let scale = if decay > 0.0 { libm::exp(-decay) } else { 1.0 };
        let (pw, ph) = (padded[0] as i64, padded[1] as i64);
        let mut offsets = Vec::new();
        let mut groups = Vec::new();
        for (d2, members) in &groups_d2 {
            for o in members {
                offsets.push((o[0] + o[1] * pw + o[2] * pw * ph) as isize);
            }
            groups.push((weight(*d2) / total * scale, offsets.len()));
        }
        Self {
            grain,
            dims,
            coarse,
            halo,
            padded,
            offsets,
            groups,
            pad: vec![0.0; padded.iter().product()],
        }
    }

    fn diffuse(&mut self, values: &mut [f64]) {
        let [w, h, _] = self.dims;
        let [cx, cy, cz] = self.coarse;
        let [hx, hy, hz] = self.halo;
        let [pw, ph, pd] = self.padded;
        // Corner values, with periodic images in the halo.
        for pz in 0..pd {
            let z = (pz as isize - hz as isize).rem_euclid(cz as isize) as usize;
            for py in 0..ph {
                let y = (py as isize - hy as isize).rem_euclid(cy as isize) as usize;
                let row = (pz * ph + py) * pw;
                let fine_row = (z * self.grain[2] * h + y * self.grain[1]) * w;
                for px in 0..pw {
                    let x = (px as isize - hx as isize).rem_euclid(cx as isize) as usize;
                    self.pad[row + px] = values[fine_row + x * self.grain[0]];
                }
            }
        }
        // A row of blocks at a time: per block the arithmetic is, in order, the sum over
        // each shell, times its weight, added to the value; across the row it vectorises.
        let mut value = vec![0.0; cx];
        let mut sum = vec![0.0; cx];
        for z in 0..cz {
            for y in 0..cy {
                let row = (((z + hz) * ph + y + hy) * pw + hx) as isize;
                value.fill(0.0);
                let mut start = 0;
                for &(weight, end) in &self.groups {
                    sum.fill(0.0);
                    for &o in &self.offsets[start..end] {
                        let from = (row + o) as usize;
                        for (acc, &v) in sum.iter_mut().zip(&self.pad[from..from + cx]) {
                            *acc += v;
                        }
                    }
                    for (v, &s) in value.iter_mut().zip(&sum) {
                        *v += weight * s;
                    }
                    start = end;
                }
                for (x, &value) in value.iter().enumerate() {
                    for fz in 0..self.grain[2] {
                        for fy in 0..self.grain[1] {
                            let base = ((z * self.grain[2] + fz) * h + y * self.grain[1] + fy) * w
                                + x * self.grain[0];
                            values[base..base + self.grain[0]].fill(value);
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shells_follow_distinct_distances() {
        assert_eq!(shells(3, 8), vec![1, 2, 3, 4, 5, 6, 8, 9]);
        assert_eq!(shells(2, 6), vec![1, 2, 4, 5, 8, 9]);
        // Order 35 in 3D reaches d² = 41 (7, 15, 23, 28, 31 and 39 are not sums of
        // three squares).
        assert_eq!(*shells(3, 35).last().unwrap(), 41);
    }

    #[test]
    fn kernel_weights_sum_to_one_and_conserve_mass() {
        let mut k = Kernel::new([24, 24, 24], 10, 3, 38.0, 0.0);
        let total: f64 = {
            let mut start = 0;
            k.groups
                .iter()
                .map(|&(w, end)| {
                    let n = end - start;
                    start = end;
                    w * n as f64
                })
                .sum()
        };
        assert!((total - 1.0).abs() < 1e-12);
        // A field uniform within each block keeps its mass (corners stand for blocks).
        let mut values = vec![0.0; 24 * 24 * 24];
        for z in 0..3 {
            for y in 0..3 {
                for x in 0..3 {
                    values[(z * 24 + y) * 24 + x] = 1.0;
                }
            }
        }
        k.diffuse(&mut values);
        let sum: f64 = values.iter().sum();
        assert!((sum - 27.0).abs() < 1e-9, "{sum}");
    }

    /// Per-axis variance of a field about a site, on a periodic grid.
    fn variance(values: &[f64], dims: [usize; 3], centre: [usize; 3], axis: usize) -> f64 {
        let (mut m, mut v) = (0.0, 0.0);
        let mut i = 0;
        for z in 0..dims[2] {
            for y in 0..dims[1] {
                for x in 0..dims[0] {
                    let p = [x, y, z][axis] as f64 - centre[axis] as f64;
                    m += values[i];
                    v += values[i] * p * p;
                    i += 1;
                }
            }
        }
        v / m
    }

    #[test]
    fn kernel_spreads_like_the_green_function() {
        // Without coarse graining and with enough shells, each step convolves with the
        // sampled Gaussian of variance 2D per axis.
        let (n, d) = (41, 1.5);
        let mut k = Kernel::new([n, n, n], 60, 1, d, 0.0);
        let mut values = vec![0.0; n * n * n];
        let c = n / 2;
        values[(c * n + c) * n + c] = 1.0;
        let steps = 4;
        for _ in 0..steps {
            k.diffuse(&mut values);
        }
        let sum: f64 = values.iter().sum();
        assert!((sum - 1.0).abs() < 1e-12);
        for axis in 0..3 {
            let var = variance(&values, [n, n, n], [c, c, c], axis);
            let expected = 2.0 * d * steps as f64;
            assert!((var / expected - 1.0).abs() < 0.01, "{var} vs {expected}");
        }
        // Decay multiplies the mass by exp(−decay) per step.
        let mut k = Kernel::new([n, n, n], 60, 1, d, 0.1);
        let mut values = vec![1.0; n * n * n];
        k.diffuse(&mut values);
        assert!((values[0] - libm::exp(-0.1)).abs() < 1e-12);
    }

    #[test]
    fn explicit_steps_spread_with_variance_two_d_per_step() {
        let (n, d) = (31, 0.15);
        let lattice = Lattice::new3(n as u32, n as u32, n as u32);
        let cells = Cells::new(0, crate::cell::CellType::new(1), 1);
        let mut values = vec![0.0; n * n * n];
        let c = n / 2;
        values[(c * n + c) * n + c] = 1.0;
        let mut next = vec![0.0; values.len()];
        let steps = 20;
        for _ in 0..steps {
            let no_decay = [false; MAX];
            explicit_step(
                &values,
                &mut next,
                ExplicitStep {
                    diffusion: d,
                    decay: 0.0,
                    no_decay: &no_decay,
                    no_diffuse: &[false; MAX],
                    dims: [n, n, n],
                    periodic: [true; 3],
                    hex: false,
                },
                &[],
                &lattice,
                &cells,
            );
            std::mem::swap(&mut values, &mut next);
        }
        let sum: f64 = values.iter().sum();
        assert!((sum - 1.0).abs() < 1e-12, "mass is conserved");
        for axis in 0..3 {
            let var = variance(&values, [n, n, n], [c, c, c], axis);
            let expected = 2.0 * d * steps as f64;
            assert!((var - expected).abs() < 1e-6, "{var} vs {expected}");
        }
        // No-flux edges conserve mass too.
        let mut values = vec![0.0; n * n * n];
        values[0] = 1.0;
        for _ in 0..steps {
            explicit_step(
                &values,
                &mut next,
                ExplicitStep {
                    diffusion: d,
                    decay: 0.0,
                    no_decay: &[false; MAX],
                    no_diffuse: &[false; MAX],
                    dims: [n, n, n],
                    periodic: [false; 3],
                    hex: false,
                },
                &[],
                &lattice,
                &cells,
            );
            std::mem::swap(&mut values, &mut next);
        }
        assert!((values.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(values.iter().all(|&v| v >= 0.0));
    }

    #[test]
    fn uptake_takes_the_smaller_of_relative_and_max() {
        let lattice = Lattice::new(4, 1);
        let cells = Cells::new(0, crate::cell::CellType::new(1), 1);
        let mut values = vec![100.0, 10.0, 1.0, 0.0];
        let mut uptake = [None; MAX];
        uptake[0] = Some((24.0, 0.99));
        let mut secretion = [0.0; MAX];
        secretion[0] = 0.5;
        sources(
            &mut values,
            &[None; MAX],
            &secretion,
            &uptake,
            &lattice,
            &cells,
        );
        // 100: 0.99·100 > 24 → −24; 10: −9.9; 1: −0.99; 0: nothing. Secretion +0.5.
        let expected = [76.5, 10.5 - 9.9, 1.5 - 0.99, 0.5];
        for (v, e) in values.iter().zip(expected) {
            assert!((v - e).abs() < 1e-12, "{values:?}");
        }
        let mut fixed = [None; MAX];
        fixed[0] = Some(90.0);
        sources(
            &mut values,
            &fixed,
            &[0.0; MAX],
            &[None; MAX],
            &lattice,
            &cells,
        );
        assert_eq!(values, vec![90.0; 4]);
    }
}
