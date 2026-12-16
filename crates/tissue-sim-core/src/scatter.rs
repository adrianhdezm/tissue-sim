//! A scattered initial condition: small cubes at random free positions, optionally among
//! static rods (Beltman et al., *J. Exp. Med.* **204**, 771 (2007), Methods).
//!
//! ```yaml
//! initialization:
//!   scatter:
//!     side: 3                          # every cell starts as a 3 × 3 × 3 cube
//!     counts: {t_cell: 3030, dc: 145}  # cells per type
//!     rods: {type: rn, count: 3000, radius: 1.0, length: 20.0}
//! ```
//!
//! With `scatter`, the tiling, the equilibration and the typing are skipped: the cells
//! start as small cubes and grow to their target volumes during the run.
//!
//! # Construction (all random numbers from the simulation's stream, in this order)
//!
//! 1. **Rods.** For each rod in turn: a centre uniform in the continuous box
//!    [0, W) × [0, H) × [0, D) (three uniforms), then an axis uniform on the sphere
//!    (z = 2u − 1, φ = 2πu′: two uniforms). The rod is the cylinder of the given radius
//!    and length around that axis; it claims every site whose centre lies inside it
//!    (|t| ≤ length/2 along the axis and at most `radius` from it) and that no earlier
//!    rod claimed. Periodic axes wrap; along a non-periodic axis the rod is clipped. A
//!    rod that claims no site makes no cell.
//! 2. **Cells**, type by type in declaration order, `counts` of each: a corner is drawn
//!    uniformly among the sites (one bounded integer per axis) until the `side`³ cube
//!    from it (`side`² squares in 2D) lies inside the lattice, wrapping along periodic
//!    axes, on free sites only. More than [`MAX_TRIES`] draws for one cell is an error.
//! 3. **Ids.** Cells are numbered 1, 2, … in placement order, then the rods follow, in
//!    their order. Every cell takes its type's target area.

use serde::{Deserialize, Serialize};

use crate::cell::{CellId, CellType, Cells};
use crate::config::SimulationConfig;
use crate::error::{Result, SimulationError};
use crate::lattice::Lattice;
use crate::monte_carlo::{SimRng, State, uniform_below, uniform_unit};
use crate::neighborhood::{BoundaryCondition, Neighbors};
use crate::type_map::TypeMap;

/// Most corners drawn for one cell before the placement fails.
pub const MAX_TRIES: u32 = 100_000;

/// The scattered initial condition (see the module documentation).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ScatterConfig {
    /// Edge of the cube (square in 2D) every cell starts as, in sites.
    pub side: u32,
    /// Number of cells of each type; unlisted types have none.
    pub counts: TypeMap<u32>,
    /// Static rods, placed before the cells (3D only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rods: Option<RodsConfig>,
}

impl Default for ScatterConfig {
    fn default() -> Self {
        Self {
            side: 3,
            counts: TypeMap::new(),
            rods: None,
        }
    }
}

/// Randomly placed and oriented cylinders, each one cell of `type` (the reticular network
/// of Beltman et al. 2007). Make the type `frozen` to keep them static.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RodsConfig {
    /// Type of the rod cells.
    #[serde(rename = "type")]
    pub cell_type: String,
    /// Number of rods.
    pub count: u32,
    /// Radius, in sites.
    pub radius: f64,
    /// Length (height of the cylinder), in sites.
    pub length: f64,
}

impl Default for RodsConfig {
    fn default() -> Self {
        Self {
            cell_type: String::new(),
            count: 0,
            radius: 1.0,
            length: 20.0,
        }
    }
}

impl ScatterConfig {
    /// Checks the block against the configuration.
    pub(crate) fn validate(&self, sim: &SimulationConfig) -> Result<()> {
        let types = sim.types();
        if self.side == 0 || [sim.width, sim.height].iter().any(|&n| self.side > n) {
            return Err(SimulationError::invalid(
                "initialization.scatter.side",
                "must be at least 1 and fit in the lattice",
            ));
        }
        if sim.is_3d() && self.side > sim.depth {
            return Err(SimulationError::invalid(
                "initialization.scatter.side",
                "must fit in the lattice depth",
            ));
        }
        self.counts
            .check_names("initialization.scatter.counts", &types)?;
        let cells: u64 = self.counts.entries().iter().map(|(_, n)| *n as u64).sum();
        if cells == 0 {
            return Err(SimulationError::invalid(
                "initialization.scatter.counts",
                "must place at least one cell",
            ));
        }
        let block = (self.side as u64).pow(sim.geometry().dim());
        if cells * block > sim.geometry().len() as u64 {
            return Err(SimulationError::invalid(
                "initialization.scatter.counts",
                "the cells do not fit in the lattice",
            ));
        }
        if let Some(rods) = &self.rods {
            let at = "initialization.scatter.rods";
            if !sim.is_3d() {
                return Err(SimulationError::invalid(at, "rods need a 3D lattice"));
            }
            if types.id(&rods.cell_type).is_none() {
                return Err(SimulationError::invalid(
                    format!("{at}.type"),
                    format!(
                        "`{}` is not a cell type (declared: {})",
                        rods.cell_type,
                        types.names().join(", ")
                    ),
                ));
            }
            for (field, v) in [("radius", rods.radius), ("length", rods.length)] {
                if !(v.is_finite() && v > 0.0) {
                    return Err(SimulationError::invalid(
                        format!("{at}.{field}"),
                        "must be a finite number > 0",
                    ));
                }
            }
            if 2.0 * (rods.radius + rods.length) >= sim.width.min(sim.height).min(sim.depth) as f64
            {
                return Err(SimulationError::invalid(
                    at,
                    "rods must be shorter than half the lattice",
                ));
            }
            if cells + rods.count as u64 >= u32::MAX as u64 {
                return Err(SimulationError::invalid(at, "too many cells"));
            }
        }
        Ok(())
    }
}

/// Builds the scattered lattice and its cells (see the module documentation).
pub(crate) fn build(config: &SimulationConfig, rng: &mut SimRng) -> Result<State> {
    let scatter = config
        .initialization
        .scatter
        .as_ref()
        .expect("a scatter block");
    let (w, h, d) = (config.width, config.height, config.depth);
    let periodic =
        [0, 1, 2].map(|a| config.boundary_condition.axis(a) == BoundaryCondition::Periodic);
    let dims = [w as i64, h as i64, d as i64];
    // Owner of every site during construction: 0 free, k + 1 rod k, CELL + j cell j.
    const CELL: u32 = 1 << 31;
    let mut owner = vec![0u32; config.geometry().len()];
    let wrap = |p: [i64; 3]| -> Option<usize> {
        let mut q = [0i64; 3];
        for a in 0..3 {
            q[a] = if periodic[a] {
                p[a].rem_euclid(dims[a])
            } else if (0..dims[a]).contains(&p[a]) {
                p[a]
            } else {
                return None;
            };
        }
        Some(((q[2] * dims[1] + q[1]) * dims[0] + q[0]) as usize)
    };

    let mut rods = 0u32;
    if let Some(r) = &scatter.rods {
        let half = r.length / 2.0;
        let reach = half + r.radius;
        for _ in 0..r.count {
            let c = [w, h, d].map(|n| uniform_unit(rng) * n as f64);
            let z = 2.0 * uniform_unit(rng) - 1.0;
            let phi = 2.0 * std::f64::consts::PI * uniform_unit(rng);
            let s = libm::sqrt((1.0 - z * z).max(0.0));
            let u = [s * libm::cos(phi), s * libm::sin(phi), z];
            let lo = c.map(|v| libm::floor(v - reach) as i64);
            let hi = c.map(|v| libm::ceil(v + reach) as i64);
            let mut claimed = false;
            for pz in lo[2]..=hi[2] {
                for py in lo[1]..=hi[1] {
                    for px in lo[0]..=hi[0] {
                        let v = [px as f64 - c[0], py as f64 - c[1], pz as f64 - c[2]];
                        let t = v[0] * u[0] + v[1] * u[1] + v[2] * u[2];
                        if t.abs() > half {
                            continue;
                        }
                        let r2 = (0..3).map(|a| (v[a] - t * u[a]).powi(2)).sum::<f64>();
                        if r2 > r.radius * r.radius {
                            continue;
                        }
                        if let Some(site) = wrap([px, py, pz])
                            && owner[site] == 0
                        {
                            owner[site] = rods + 1;
                            claimed = true;
                        }
                    }
                }
            }
            // A rod that claimed nothing leaves its label to the next one.
            rods += u32::from(claimed);
        }
    }

    let types = config.types();
    let side = scatter.side as i64;
    let side_z = if config.is_3d() { side } else { 1 };
    let mut cell_types: Vec<CellType> = Vec::new();
    for t in types.biological() {
        let n = scatter
            .counts
            .entries()
            .iter()
            .find(|(name, _)| name == types.name(t))
            .map_or(0, |&(_, n)| n);
        for _ in 0..n {
            let label = CELL + cell_types.len() as u32;
            let mut tries = 0;
            'draw: loop {
                tries += 1;
                if tries > MAX_TRIES {
                    return Err(SimulationError::invalid(
                        "initialization.scatter",
                        format!(
                            "no free place for cell {} after {MAX_TRIES} draws",
                            cell_types.len() + 1
                        ),
                    ));
                }
                let corner = [w, h, d].map(|n| uniform_below(rng, n) as i64);
                let mut sites = Vec::with_capacity((side * side * side_z) as usize);
                for z in 0..side_z {
                    for y in 0..side {
                        for x in 0..side {
                            match wrap([corner[0] + x, corner[1] + y, corner[2] + z]) {
                                Some(s) if owner[s] == 0 => sites.push(s),
                                _ => continue 'draw,
                            }
                        }
                    }
                }
                for s in sites {
                    owner[s] = label;
                }
                break;
            }
            cell_types.push(t);
        }
    }

    let n_cells = cell_types.len() as u32;
    let rod_type = scatter
        .rods
        .as_ref()
        .and_then(|r| types.id(&r.cell_type))
        .unwrap_or(CellType::Dark);
    let total = n_cells + rods;
    let mut lattice = Lattice::new3(w, h, d);
    for (s, &o) in owner.iter().enumerate() {
        let id = match o {
            0 => 0,
            o if o >= CELL => o - CELL + 1,
            o => n_cells + o,
        };
        lattice.set(s, CellId::new(id));
    }
    let first = cell_types.first().copied().unwrap_or(rod_type);
    let mut cells = Cells::new(total, first, config.target_area(first));
    for k in 0..total {
        let t = cell_types.get(k as usize).copied().unwrap_or(rod_type);
        let id = CellId::new(k + 1);
        cells.set_type(id, t);
        cells.set_target_area(id, config.target_area(t));
    }
    for &id in lattice.sites() {
        cells.add_site(id);
    }
    let neighbors = Neighbors::new(
        &config.geometry(),
        config.bond_order(),
        config.proposal_order(),
        config.neighbor_lookup,
    );
    Ok(State {
        lattice,
        cells,
        neighbors,
        trackers: Default::default(),
        occupancy: None,
        sweep: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand_chacha::rand_core::SeedableRng;

    fn config() -> SimulationConfig {
        let mut c = SimulationConfig {
            width: 40,
            height: 40,
            depth: 40,
            cell_types: vec!["t_cell".into(), "dc".into(), "rn".into()],
            adhesion_matrix: crate::hamiltonian::AdhesionMatrix::new([[0.0; 4]; 4]),
            ..Default::default()
        };
        c.initialization.scatter = Some(ScatterConfig {
            side: 3,
            counts: TypeMap::from_pairs([("t_cell", 50), ("dc", 5)]),
            rods: Some(RodsConfig {
                cell_type: "rn".into(),
                count: 100,
                radius: 1.0,
                length: 10.0,
            }),
        });
        c
    }

    #[test]
    fn places_cubes_and_rods_without_overlap() {
        let c = config();
        c.validate().unwrap();
        let mut rng = SimRng::seed_from_u64(1);
        let state = build(&c, &mut rng).unwrap();
        let cells = &state.cells;
        assert_eq!(cells.len(), 1 + 55 + (cells.len() - 56));
        for k in 1..=55u32 {
            let id = CellId::new(k);
            assert_eq!(cells.area(id), 27, "cell {k}");
            let t = if k <= 50 { "t_cell" } else { "dc" };
            assert_eq!(cells.cell_type(id), c.types().id(t).unwrap());
        }
        let rods = cells.len() - 56;
        assert!(rods > 90, "{rods} rods");
        let rn = c.types().id("rn").unwrap();
        let rod_sites: u64 = (56..cells.len() as u32)
            .map(|k| {
                let id = CellId::new(k);
                assert_eq!(cells.cell_type(id), rn);
                assert!(cells.area(id) > 0);
                cells.area(id) as u64
            })
            .sum();
        // 100 rods of volume π·1²·10 ≈ 31 sites, minus overlaps.
        let mean = rod_sites as f64 / rods as f64;
        assert!((20.0..45.0).contains(&mean), "mean rod volume {mean}");
    }

    #[test]
    fn is_deterministic() {
        let c = config();
        let a = build(&c, &mut SimRng::seed_from_u64(3)).unwrap();
        let b = build(&c, &mut SimRng::seed_from_u64(3)).unwrap();
        assert_eq!(a.lattice.sites(), b.lattice.sites());
        let other = build(&c, &mut SimRng::seed_from_u64(4)).unwrap();
        assert_ne!(a.lattice.sites(), other.lattice.sites());
    }

    #[test]
    fn rejects_a_crowded_lattice() {
        let mut c = config();
        c.initialization.scatter.as_mut().unwrap().counts = TypeMap::from_pairs([("t_cell", 3000)]);
        assert!(c.validate().is_err());
    }
}
