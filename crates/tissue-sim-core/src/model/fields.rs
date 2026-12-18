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
    sources: bool,
    solver: Solver,
    /// Second buffer of the explicit solver (not part of the state).
    scratch: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq)]
enum Solver {
    Kernel(Kernel),
    Explicit {
        steps: u32,
        diffusion: f64,
        decay: f64,
        no_decay: [bool; MAX],
        dims: [usize; 3],
        periodic: [bool; 3],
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
                dims,
                periodic,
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
            solver,
            scratch: Vec::new(),
        }
    }

    /// One MCS of this field.
    pub fn step(&mut self, lattice: &Lattice, cells: &Cells) {
        match &mut self.solver {
            Solver::Kernel(kernel) => {
                if self.sources {
                    sources(
                        &mut self.values,
                        &self.fixed,
                        &self.secretion,
                        &self.uptake,
                        lattice,
                        cells,
                    );
                }
                kernel.diffuse(&mut self.values);
            }
            Solver::Explicit {
                steps,
                diffusion,
                decay,
                no_decay,
                dims,
                periodic,
            } => {
                let mut next = std::mem::take(&mut self.scratch);
                next.resize(self.values.len(), 0.0);
                // The sites with a source and their types: the lattice does not change
                // during the steps of one MCS, and a site without one is left unchanged.
                let active: Vec<(usize, usize)> = if self.sources {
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
                for _ in 0..*steps {
                    for &(site, t) in &active {
                        source(
                            &mut self.values[site],
                            t,
                            &self.fixed,
                            &self.secretion,
                            &self.uptake,
                        );
                    }
                    explicit_step(
                        &self.values,
                        &mut next,
                        *diffusion,
                        *decay,
                        no_decay,
                        *dims,
                        *periodic,
                        lattice,
                        cells,
                    );
                    std::mem::swap(&mut self.values, &mut next);
                }
                self.scratch = next;
            }
        }
    }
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

#[allow(clippy::too_many_arguments)]
fn explicit_step(
    values: &[f64],
    next: &mut [f64],
    diffusion: f64,
    decay: f64,
    no_decay: &[bool; MAX],
    dims: [usize; 3],
    periodic: [bool; 3],
    lattice: &Lattice,
    cells: &Cells,
) {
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
            let others = rows.iter().filter(|r| r.is_some()).count() as f64;
            // The inner sites of a row with all its neighbour rows: the arithmetic of the
            // general loop below, in the same order, without its branches.
            let mut inner = 0..0;
            if let [Some(a), Some(b), Some(e), Some(f)] = rows
                && w > 2
                && !exempt
            {
                inner = 1..w - 1;
                let n = w - 2;
                let at = |start: usize| &values[start..start + n];
                let (left, mid, right) = (at(row), at(row + 1), at(row + 2));
                let (a, b, e, f) = (at(a + 1), at(b + 1), at(e + 1), at(f + 1));
                let out = &mut next[row + 1..row + 1 + n];
                for x in 0..n {
                    let c = mid[x];
                    let sum = left[x] + right[x] + a[x] + b[x] + e[x] + f[x];
                    let v = c + diffusion * (sum - 6.0 * c);
                    out[x] = if decays { v - decay * c } else { v };
                }
            }
            for x in (0..w).filter(|x| !inner.contains(x)) {
                let i = row + x;
                let c = values[i];
                // Faces in a fixed order: −x, +x, −y, +y, −z, +z.
                let (xm, xp) = (wrap(x, w, false, 0), wrap(x, w, true, 0));
                let mut sum = 0.0;
                if let Some(v) = xm {
                    sum += values[row + v];
                }
                if let Some(v) = xp {
                    sum += values[row + v];
                }
                for r in rows.iter().flatten() {
                    sum += values[r + x];
                }
                let count = others + xm.is_some() as u8 as f64 + xp.is_some() as u8 as f64;
                let mut v = c + diffusion * (sum - count * c);
                if decays && (!exempt || !no_decay[types[sites[i].index()].index()]) {
                    v -= decay * c;
                }
                next[i] = v;
            }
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
                d,
                0.0,
                &no_decay,
                [n, n, n],
                [true; 3],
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
                d,
                0.0,
                &[false; MAX],
                [n, n, n],
                [false; 3],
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
