//! Schnakenberg reaction–diffusion on a grid coarser than the Potts lattice
//! (Izaguirre et al., *Bioinformatics* **20**, 1129 (2004), eq. 5; Murray 1993):
//!
//! ```text
//! ∂u/∂t = γ(y)(a − u + u²v) + D_u ∇²u        u: activator
//! ∂v/∂t = γ(y)(b − u²v)     + D_v ∇²v        v: inhibitor
//! ```
//!
//! # Discretisation
//!
//! * Grid cell `(l, d)` covers `grid_scale × grid_scale` lattice sites; `l` runs across the
//!   limb (lateral) and `d` away from its proximal edge (distal). Values are stored
//!   distal-major: index `d · n_lateral + l`.
//! * On a 3D lattice a grid cell `(l, t, d)` covers `grid_scale³` sites, `t` being the
//!   second direction across the limb (transverse); index `(d · n_transverse + t) ·
//!   n_lateral + l`, so a distal row is still one contiguous slab.
//! * Five-point (2D) or seven-point (3D) Laplacian with spacing `dx`, forward Euler in
//!   time with step `dt` (the paper's scheme). Stability requires
//!   `dt · max(D_u, D_v) / dx² ≤ 1/(2·dim)` (1/4 in 2D, 1/6 in 3D), which the
//!   configuration validator enforces. The 2D code path is kept separate, so 2D fields are
//!   bit-identical to earlier versions.
//! * No-flux boundaries on every edge of the integrated region (a neighbour outside it is
//!   replaced by the cell itself).
//! * Only the rows `lo..hi` returned by the caller are integrated; every other row keeps
//!   its values (frozen). This is how the domain growth and the apical/active/frozen zones
//!   of the paper enter the solver.
//! * The lattice samples the grid by bilinear (2D) or trilinear (3D) interpolation at site
//!   centres, clamped to the grid ("we match the spatial grid … by interpolating the coarser spatial grid",
//!   Sec. 4.1 (4.1)).
//!
//! All arithmetic is plain IEEE-754 `f64` (no fused operations, no transcendental
//! functions), so native and WebAssembly builds produce identical fields.

use crate::monte_carlo::{SimRng, uniform_unit};
use crate::morphogenesis::ReactionDiffusionConfig;

/// Activator and inhibitor fields with their solver.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ReactionDiffusion {
    config: ReactionDiffusionConfig,
    n_lateral: usize,
    /// 1 on a 2D lattice.
    n_transverse: usize,
    n_distal: usize,
    /// γ of every distal row.
    gamma: Vec<f64>,
    u: Vec<f64>,
    v: Vec<f64>,
    next_u: Vec<f64>,
    next_v: Vec<f64>,
}

impl ReactionDiffusion {
    /// Homogeneous steady state `u* = a + b`, `v* = b / (a + b)²` on a grid covering a
    /// `lateral_sites × transverse_sites × distal_sites` lattice (`transverse_sites` = 1
    /// in 2D).
    pub fn new(
        config: &ReactionDiffusionConfig,
        lateral_sites: u32,
        transverse_sites: u32,
        distal_sites: u32,
    ) -> Self {
        let scale = config.grid_scale;
        let n_lateral = lateral_sites.div_ceil(scale) as usize;
        let n_transverse = if transverse_sites <= 1 {
            1
        } else {
            transverse_sites.div_ceil(scale) as usize
        };
        let n_distal = distal_sites.div_ceil(scale) as usize;
        let gamma = (0..n_distal)
            .map(|d| config.gamma_at((d as f64 + 0.5) * scale as f64))
            .collect();
        let (us, vs) = config.steady_state();
        let n = n_lateral * n_transverse * n_distal;
        Self {
            config: config.clone(),
            n_lateral,
            n_transverse,
            n_distal,
            gamma,
            u: vec![us; n],
            v: vec![vs; n],
            next_u: vec![0.0; n],
            next_v: vec![0.0; n],
        }
    }

    /// Multiplies every value by `1 + noise · U(−1, 1)`: two uniforms per grid cell in
    /// index order (u then v). Draws nothing when the noise is 0.
    pub fn perturb(&mut self, rng: &mut SimRng) {
        let noise = self.config.initial_noise;
        if noise == 0.0 {
            return;
        }
        for i in 0..self.u.len() {
            self.u[i] *= 1.0 + noise * (2.0 * uniform_unit(rng) - 1.0);
            self.v[i] *= 1.0 + noise * (2.0 * uniform_unit(rng) - 1.0);
        }
    }

    /// Grid size `(lateral, distal)`.
    #[cfg(test)]
    pub fn dims(&self) -> (usize, usize) {
        (self.n_lateral, self.n_distal)
    }

    /// Grid cells in one distal row (`n_lateral · n_transverse`), and the number of rows.
    pub fn rows(&self) -> (usize, usize) {
        (self.n_lateral * self.n_transverse, self.n_distal)
    }

    /// Activator values (distal-major).
    pub fn activator(&self) -> &[f64] {
        &self.u
    }

    /// Inhibitor values (distal-major).
    pub fn inhibitor(&self) -> &[f64] {
        &self.v
    }

    /// The rows to integrate when the domain reaches `domain_length` sites from the
    /// proximal edge: the rows the domain covers, restricted to the active zone if one is
    /// configured. Empty when `lo >= hi`.
    pub fn integration_rows(&self, domain_length: f64) -> (usize, usize) {
        let scale = self.config.grid_scale as f64;
        let (start, end) = match &self.config.active_zone {
            None => (0.0, domain_length),
            Some(zone) => {
                let end = domain_length - zone.apical_length as f64;
                (end - zone.length as f64, end)
            }
        };
        let hi = ((end.max(0.0) / scale).ceil() as usize).min(self.n_distal);
        let lo = ((start.max(0.0) / scale).floor() as usize).min(hi);
        (lo, hi)
    }

    /// `steps_per_mcs` forward-Euler steps on rows `lo..hi`.
    pub fn advance(&mut self, lo: usize, hi: usize) {
        if lo >= hi {
            return;
        }
        for _ in 0..self.config.steps_per_mcs {
            self.step(lo, hi);
        }
    }

    fn step(&mut self, lo: usize, hi: usize) {
        if self.n_transverse > 1 {
            return self.step_3d(lo, hi);
        }
        let c = &self.config;
        let (dt, a, b) = (c.dt, c.a, c.b);
        let inv_dx2 = 1.0 / (c.dx * c.dx);
        let (du, dv) = (c.diffusion_activator, c.diffusion_inhibitor);
        let nl = self.n_lateral;
        for d in lo..hi {
            let g = self.gamma[d];
            let up = if d + 1 < hi { d + 1 } else { d };
            let down = if d > lo { d - 1 } else { d };
            for l in 0..nl {
                let left = if l > 0 { l - 1 } else { l };
                let right = if l + 1 < nl { l + 1 } else { l };
                let i = d * nl + l;
                let (u, v) = (self.u[i], self.v[i]);
                let lap = |f: &[f64]| {
                    (f[up * nl + l] + f[down * nl + l] + f[d * nl + left] + f[d * nl + right]
                        - 4.0 * f[i])
                        * inv_dx2
                };
                let uuv = u * u * v;
                self.next_u[i] = u + dt * (g * (a - u + uuv) + du * lap(&self.u));
                self.next_v[i] = v + dt * (g * (b - uuv) + dv * lap(&self.v));
            }
        }
        let range = lo * nl..hi * nl;
        self.u[range.clone()].copy_from_slice(&self.next_u[range.clone()]);
        self.v[range.clone()].copy_from_slice(&self.next_v[range]);
    }

    /// One step on a 3D grid: seven-point Laplacian, no flux on every face.
    fn step_3d(&mut self, lo: usize, hi: usize) {
        let c = &self.config;
        let (dt, a, b) = (c.dt, c.a, c.b);
        let inv_dx2 = 1.0 / (c.dx * c.dx);
        let (du, dv) = (c.diffusion_activator, c.diffusion_inhibitor);
        let (nl, nt) = (self.n_lateral, self.n_transverse);
        let row = nl * nt;
        for d in lo..hi {
            let g = self.gamma[d];
            let up = if d + 1 < hi { d + 1 } else { d };
            let down = if d > lo { d - 1 } else { d };
            for t in 0..nt {
                let front = if t > 0 { t - 1 } else { t };
                let back = if t + 1 < nt { t + 1 } else { t };
                for l in 0..nl {
                    let left = if l > 0 { l - 1 } else { l };
                    let right = if l + 1 < nl { l + 1 } else { l };
                    let at = |d: usize, t: usize, l: usize| d * row + t * nl + l;
                    let i = at(d, t, l);
                    let (u, v) = (self.u[i], self.v[i]);
                    let lap = |f: &[f64]| {
                        (f[at(up, t, l)]
                            + f[at(down, t, l)]
                            + f[at(d, t, left)]
                            + f[at(d, t, right)]
                            + f[at(d, front, l)]
                            + f[at(d, back, l)]
                            - 6.0 * f[i])
                            * inv_dx2
                    };
                    let uuv = u * u * v;
                    self.next_u[i] = u + dt * (g * (a - u + uuv) + du * lap(&self.u));
                    self.next_v[i] = v + dt * (g * (b - uuv) + dv * lap(&self.v));
                }
            }
        }
        let range = lo * row..hi * row;
        self.u[range.clone()].copy_from_slice(&self.next_u[range.clone()]);
        self.v[range.clone()].copy_from_slice(&self.next_v[range]);
    }

    /// Bilinear (2D) or trilinear (3D) interpolation of `field` at the centre of lattice
    /// site `(lateral, transverse, distal)`, clamped to the grid. `transverse` is 0 in 2D.
    #[inline]
    pub fn sample(&self, field: &[f64], lateral: u32, transverse: u32, distal: u32) -> f64 {
        let scale = self.config.grid_scale as f64;
        let coord = |site: u32, n: usize| {
            let g = ((site as f64 + 0.5) / scale - 0.5).clamp(0.0, (n - 1) as f64);
            let i0 = g.floor() as usize;
            let i1 = (i0 + 1).min(n - 1);
            (i0, i1, g - i0 as f64)
        };
        let (l0, l1, fl) = coord(lateral, self.n_lateral);
        let (d0, d1, fd) = coord(distal, self.n_distal);
        let nl = self.n_lateral;
        if self.n_transverse == 1 {
            let at = |d: usize, l: usize| field[d * nl + l];
            let near = at(d0, l0) * (1.0 - fl) + at(d0, l1) * fl;
            let far = at(d1, l0) * (1.0 - fl) + at(d1, l1) * fl;
            return near * (1.0 - fd) + far * fd;
        }
        let nt = self.n_transverse;
        let (t0, t1, ft) = coord(transverse, nt);
        let at = |d: usize, t: usize, l: usize| field[(d * nt + t) * nl + l];
        let plane = |d: usize| {
            let near = at(d, t0, l0) * (1.0 - fl) + at(d, t0, l1) * fl;
            let far = at(d, t1, l0) * (1.0 - fl) + at(d, t1, l1) * fl;
            near * (1.0 - ft) + far * ft
        };
        plane(d0) * (1.0 - fd) + plane(d1) * fd
    }

    /// Whether every value is finite.
    pub fn is_finite(&self) -> bool {
        self.u.iter().chain(&self.v).all(|x| x.is_finite())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::morphogenesis::ActiveZone;
    use rand_chacha::rand_core::SeedableRng;

    fn config() -> ReactionDiffusionConfig {
        ReactionDiffusionConfig {
            grid_scale: 2,
            dx: 0.02,
            dt: 1e-5,
            steps_per_mcs: 10,
            ..ReactionDiffusionConfig::default()
        }
    }

    #[test]
    fn steady_state_is_a_fixed_point() {
        let mut rd = ReactionDiffusion::new(&config(), 40, 1, 60);
        assert_eq!(rd.dims(), (20, 30));
        let before = rd.u.clone();
        rd.advance(0, 30);
        for (x, y) in before.iter().zip(&rd.u) {
            assert!((x - y).abs() < 1e-12);
        }
    }

    #[test]
    fn frozen_rows_are_untouched_and_no_flux_conserves_pure_diffusion() {
        let mut c = config();
        (c.a, c.b, c.gamma) = (0.0, 0.0, vec![(0, 0.0)]);
        let mut rd = ReactionDiffusion::new(&c, 40, 1, 60);
        let mut rng = SimRng::seed_from_u64(3);
        c.initial_noise = 0.5;
        rd.config.initial_noise = 0.5;
        rd.u.iter_mut().for_each(|x| *x = 1.0);
        rd.perturb(&mut rng);
        let frozen = rd.u[..5 * 20].to_vec();
        let mass = |rd: &ReactionDiffusion| rd.u[5 * 20..25 * 20].iter().sum::<f64>();
        let m0 = mass(&rd);
        rd.advance(5, 25);
        assert_eq!(&rd.u[..5 * 20], frozen.as_slice());
        assert!((mass(&rd) - m0).abs() < 1e-9 * m0);
    }

    #[test]
    fn integration_rows_follow_domain_and_zone() {
        let mut c = config();
        let rd = ReactionDiffusion::new(&c, 40, 1, 60);
        assert_eq!(rd.integration_rows(60.0), (0, 30));
        assert_eq!(rd.integration_rows(11.0), (0, 6));
        c.active_zone = Some(ActiveZone {
            length: 12,
            apical_length: 10,
        });
        let rd = ReactionDiffusion::new(&c, 40, 1, 60);
        assert_eq!(rd.integration_rows(50.0), (14, 20));
        assert_eq!(rd.integration_rows(5.0), (0, 0));
    }

    #[test]
    fn bilinear_sampling_reproduces_linear_fields() {
        let rd = ReactionDiffusion::new(&config(), 40, 1, 60);
        let (nl, nd) = rd.dims();
        let field: Vec<f64> = (0..nl * nd)
            .map(|i| 3.0 * (i % nl) as f64 + 0.5 * (i / nl) as f64)
            .collect();
        // Site centre x + 0.5 maps to grid coordinate (x + 0.5)/2 − 0.5.
        let s = rd.sample(&field, 9, 0, 13);
        let expected = 3.0 * ((9.5 / 2.0) - 0.5) + 0.5 * ((13.5 / 2.0) - 0.5);
        assert!((s - expected).abs() < 1e-12);
        // Clamped at the edges.
        assert_eq!(rd.sample(&field, 0, 0, 0), field[0]);
    }

    #[test]
    fn three_d_grid_conserves_pure_diffusion_and_interpolates_linear_fields() {
        let mut c = config();
        (c.a, c.b, c.gamma) = (0.0, 0.0, vec![(0, 0.0)]);
        c.initial_noise = 0.5;
        let mut rd = ReactionDiffusion::new(&c, 12, 10, 16);
        assert_eq!(rd.rows(), (30, 8));
        rd.u.iter_mut().for_each(|x| *x = 1.0);
        let mut rng = SimRng::seed_from_u64(5);
        rd.perturb(&mut rng);
        let frozen = rd.u[..2 * 30].to_vec();
        let mass = |rd: &ReactionDiffusion| rd.u[2 * 30..7 * 30].iter().sum::<f64>();
        let m0 = mass(&rd);
        let spread = |rd: &ReactionDiffusion| {
            let r = &rd.u[2 * 30..7 * 30];
            r.iter().copied().fold(f64::MIN, f64::max) - r.iter().copied().fold(f64::MAX, f64::min)
        };
        let s0 = spread(&rd);
        rd.advance(2, 7);
        assert_eq!(&rd.u[..2 * 30], frozen.as_slice());
        assert!((mass(&rd) - m0).abs() < 1e-9 * m0);
        assert!(spread(&rd) < s0, "diffusion smooths the field");
        // Trilinear sampling is exact on a linear field (grid index (d·5 + t)·6 + l).
        let field: Vec<f64> = (0..30 * 8)
            .map(|i| {
                let (l, t, d) = (i % 6, (i / 6) % 5, i / 30);
                3.0 * l as f64 - 2.0 * t as f64 + 0.5 * d as f64
            })
            .collect();
        let g = |site: u32| (site as f64 + 0.5) / 2.0 - 0.5;
        let s = rd.sample(&field, 5, 3, 9);
        assert!((s - (3.0 * g(5) - 2.0 * g(3) + 0.5 * g(9))).abs() < 1e-12);
    }
}
