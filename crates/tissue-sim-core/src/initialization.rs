//! Initial condition: a rounded, randomly typed aggregate.
//!
//! Protocol (Graner & Glazier 1992: "rounding of a square homotypic aggregate of rectangular cells of
//! various sizes (A = 40). After 400 MCS … the aggregate has become round. … We use this
//! equilibrated rounded aggregate, with random assignment of cell types, as the initial
//! condition"):
//!
//! 1. **Tiling.** A square aggregate of side `S = round(√(N·A))` is centred in
//!    the lattice and cut into `R = round(√N)` horizontal bands; band `r` is cut into
//!    `⌊N/R⌋` or `⌈N/R⌉` rectangles so that exactly N cells exist. Every interior cut
//!    position is displaced from its regular position by a uniform random fraction in
//!    `[−j, +j]` of the nominal spacing (`j = size_jitter`), producing rectangles of
//!    various sizes with mean area ≈ A. Ids are assigned row-major from 1.
//! 2. **Homotypic equilibration (`equilibration_mcs`).** All cells carry
//!    `equilibration_cell_type` (dark by default) and evolve with the
//!    configured T, λ and J.
//! 3. **Random typing (exact count).** A Fisher–Yates shuffle of all cell ids
//!    selects exactly `round(dark_fraction · N)` dark cells; the rest are light.
//! 4. **Clock reset.** Attempt and acceptance counters restart at zero; the run
//!    begins at t = 0 MCS.
//!
//! In 3D the aggregate is a cube of side `round(∛(N·V))` (or the `region` box), cut into
//! `L = round(∛N)` jittered slabs along z; slab `l` holds `⌊N/L⌋` or `⌈N/L⌉` cells and is
//! tiled like the 2D square (`round(√n)` bands of jittered boxes). Ids run slab by slab.
//!
//! All random numbers come from the simulation's single seeded stream, in the order above.

use rand_chacha::rand_core::{Rng, SeedableRng};

use crate::cell::{CellId, CellType, Cells};
use crate::config::{Side, SimulationConfig};
use crate::error::Result;
use crate::lattice::Lattice;
use crate::monte_carlo::{SimRng, State, uniform_below, uniform_unit};
use crate::neighborhood::Neighbors;
use crate::simulation::Simulation;

/// Number of horizontal bands used to tile `cell_count` cells.
pub(crate) fn row_count(cell_count: u32) -> u32 {
    ((cell_count as f64).sqrt().round() as u32).clamp(1, cell_count.max(1))
}

/// Number of horizontal bands used to tile `cell_count` cells into `region`: the band
/// count that makes the rectangles closest to square, clamped to `[1, min(N, height)]`.
pub(crate) fn region_row_count(cell_count: u32, region: crate::config::Region) -> u32 {
    let ideal = (cell_count as f64 * region.height as f64 / region.width.max(1) as f64).sqrt();
    (ideal.round() as u32).clamp(1, cell_count.max(1).min(region.height.max(1)))
}

/// Cut positions `0 = c_0 < c_1 < … < c_parts = length` with jittered interior cuts.
/// Requires `parts ≤ length`. Draws exactly `parts − 1` uniforms.
fn partition(length: u32, parts: u32, jitter: f64, rng: &mut impl Rng) -> Vec<u32> {
    debug_assert!(parts >= 1 && parts <= length);
    let step = length as f64 / parts as f64;
    let mut cuts = Vec::with_capacity(parts as usize + 1);
    cuts.push(0u32);
    for i in 1..parts {
        let offset = (2.0 * uniform_unit(rng) - 1.0) * jitter * step;
        let nominal = (i as f64 * step + offset).round() as i64;
        let low = cuts[i as usize - 1] as i64 + 1;
        let high = (length - (parts - i)) as i64;
        cuts.push(nominal.clamp(low, high) as u32);
    }
    cuts.push(length);
    cuts
}

/// Slabs of a 3D box tiling of `cell_count` cells: `round(∛N)`, clamped to the box depth.
fn slab_count(cell_count: u32, depth: u32) -> u32 {
    ((cell_count as f64).cbrt().round() as u32).clamp(1, cell_count.max(1).min(depth.max(1)))
}

/// Bands of one slab of `cells` cells: `round(√n)`, clamped to the box height.
fn slab_row_count(cells: u32, height: u32) -> u32 {
    ((cells as f64).sqrt().round() as u32).clamp(1, cells.max(1).min(height.max(1)))
}

/// Whether `cell_count` cells can be tiled into `region` (3D) with boxes of at least one
/// site.
pub(crate) fn box_tiling_fits(cell_count: u32, region: crate::config::Region) -> bool {
    let layers = slab_count(cell_count, region.layers());
    let largest = cell_count.div_ceil(layers);
    let rows = slab_row_count(largest, region.height);
    cell_count >= 1 && largest.div_ceil(rows) <= region.width && layers <= region.layers()
}

/// The 3D box tiling of step 1 (see the module documentation).
fn tile_box(config: &SimulationConfig, lattice: &mut Lattice, rng: &mut impl Rng) {
    let init = &config.initialization;
    let n = init.cell_count;
    let rect = config.aggregate_rect();
    let layers = slab_count(n, rect.layers());
    let (base, extra) = (n / layers, n % layers);
    let slab_cuts = partition(rect.layers(), layers, init.size_jitter, rng);
    let mut next_id = 1u32;
    for l in 0..layers {
        let in_slab = base + u32::from(l < extra);
        let rows = slab_row_count(in_slab, rect.height);
        let (row_base, row_extra) = (in_slab / rows, in_slab % rows);
        let row_cuts = partition(rect.height, rows, init.size_jitter, rng);
        for r in 0..rows {
            let columns = row_base + u32::from(r < row_extra);
            let col_cuts = partition(rect.width, columns, init.size_jitter, rng);
            for c in 0..columns as usize {
                let id = CellId::new(next_id);
                for z in slab_cuts[l as usize]..slab_cuts[l as usize + 1] {
                    for y in row_cuts[r as usize]..row_cuts[r as usize + 1] {
                        for x in col_cuts[c]..col_cuts[c + 1] {
                            let index = lattice.index3(rect.x + x, rect.y + y, rect.z + z);
                            lattice.set(index, id);
                        }
                    }
                }
                next_id += 1;
            }
        }
    }
}

/// Builds the tiled aggregate (step 1: the centred square, or `initialization.region`) with every cell of the equilibration type.
pub(crate) fn tile_square_aggregate(config: &SimulationConfig, rng: &mut impl Rng) -> State {
    let mut lattice = Lattice::new3(config.width, config.height, config.depth);
    if config.is_3d() {
        tile_box(config, &mut lattice, rng);
    } else {
        tile_rectangle(config, &mut lattice, rng);
    }
    let n = config.initialization.cell_count;
    let mut cells = Cells::new(
        n,
        config.equilibration_type(),
        config.target_area(config.equilibration_type()),
    );
    for &id in lattice.sites() {
        cells.add_site(id);
    }
    let neighbors = Neighbors::new(
        &config.geometry(),
        config.bond_order(),
        config.proposal_order(),
        config.neighbor_lookup,
    );
    State {
        lattice,
        cells,
        neighbors,
        trackers: Default::default(),
        occupancy: None,
        sweep: None,
    }
}

/// The 2D tiling of step 1.
fn tile_rectangle(config: &SimulationConfig, lattice: &mut Lattice, rng: &mut impl Rng) {
    let init = &config.initialization;
    let n = init.cell_count;
    let rect = config.aggregate_rect();
    let rows = match init.region {
        Some(region) => region_row_count(n, region),
        None => row_count(n),
    };
    let (base, extra) = (n / rows, n % rows);
    let (x0, y0) = (rect.x, rect.y);

    let row_cuts = partition(rect.height, rows, init.size_jitter, rng);
    let mut next_id = 1u32;
    for r in 0..rows {
        let columns = base + u32::from(r < extra);
        let col_cuts = partition(rect.width, columns, init.size_jitter, rng);
        for c in 0..columns as usize {
            let id = CellId::new(next_id);
            for y in row_cuts[r as usize]..row_cuts[r as usize + 1] {
                for x in col_cuts[c]..col_cuts[c + 1] {
                    let index = lattice.index(x0 + x, y0 + y);
                    lattice.set(index, id);
                }
            }
            next_id += 1;
        }
    }
}

/// Step 3: shuffles the cells (Fisher–Yates) and gives the first `round(F₁·N)` of them the
/// first type, the next `round(F₂·N) − round(F₁·N)` the second, and so on, with Fₖ the
/// cumulative fraction of the first k types. With two types and fractions (f, 1 − f)
/// this is exactly `round(f · N)` cells of the first type.
pub(crate) fn assign_types(cells: &mut Cells, fractions: &[f64], rng: &mut impl Rng) {
    let mut ids: Vec<CellId> = cells.ids().collect();
    for i in (1..ids.len()).rev() {
        let j = crate::monte_carlo::uniform_below(rng, i as u32 + 1) as usize;
        ids.swap(i, j);
    }
    let n = ids.len();
    let mut ends = Vec::with_capacity(fractions.len());
    let mut cumulative = 0.0;
    for (k, f) in fractions.iter().enumerate() {
        cumulative += f;
        let end = if k + 1 == fractions.len() {
            n
        } else {
            ((cumulative * n as f64).round() as usize).min(n)
        };
        ends.push(end);
    }
    let mut t = 0;
    for (k, &id) in ids.iter().enumerate() {
        while t + 1 < ends.len() && k >= ends[t] {
            t += 1;
        }
        cells.set_type(id, CellType::new(t as u8 + 1));
    }
}

/// Step 3 with `typing: by_position`: the `N − round(dark_fraction · N)` cells whose
/// centroids lie nearest `light_side` become light, the others dark (ties broken by id).
/// Draws no random numbers.
pub(crate) fn assign_types_by_position(
    cells: &mut Cells,
    lattice: &Lattice,
    dark_fraction: f64,
    light_side: Side,
) {
    let n = cells.len();
    let (mut sum_x, mut sum_y, mut count) = (vec![0u64; n], vec![0u64; n], vec![0u64; n]);
    let mut sum_z = vec![0u64; n];
    for (i, id) in lattice.sites().iter().enumerate() {
        let (x, y, z) = lattice.coords3(i);
        let k = id.index();
        sum_x[k] += x as u64;
        sum_y[k] += y as u64;
        sum_z[k] += z as u64;
        count[k] += 1;
    }
    // Distance from the light side, as an exact rational compared by cross-multiplication.
    let key = |id: CellId| -> (u64, u64) {
        let k = id.index();
        let c = count[k].max(1);
        match light_side {
            Side::Top => (sum_y[k], c),
            Side::Bottom => ((lattice.height() as u64 - 1) * c - sum_y[k], c),
            Side::Left => (sum_x[k], c),
            Side::Right => ((lattice.width() as u64 - 1) * c - sum_x[k], c),
            Side::Front => (sum_z[k], c),
            Side::Back => ((lattice.depth() as u64 - 1) * c - sum_z[k], c),
        }
    };
    let mut ids: Vec<CellId> = cells.ids().collect();
    ids.sort_by(|&a, &b| {
        let ((na, da), (nb, db)) = (key(a), key(b));
        (na as u128 * db as u128)
            .cmp(&(nb as u128 * da as u128))
            .then(a.cmp(&b))
    });
    let dark = (dark_fraction * ids.len() as f64).round() as usize;
    let light = ids.len() - dark;
    for (k, &id) in ids.iter().enumerate() {
        let t = if k < light {
            CellType::Light
        } else {
            CellType::Dark
        };
        cells.set_type(id, t);
    }
}

/// The scattered initial condition of `initialization.scatter`: grid-placed cells first,
/// then the rods, then the randomly placed cells, each claiming only unclaimed sites.
/// Ids follow that order. Every random number comes from `rng`.
pub(crate) fn scatter_state(config: &SimulationConfig, rng: &mut SimRng) -> Result<State> {
    use crate::motility::{Placement, grid_side};
    use crate::neighborhood::BoundaryCondition;
    let scatter = config
        .initialization
        .scatter
        .as_ref()
        .expect("a scatter block");
    let types = config.types();
    let ty = |name: &str| types.id(name).expect("validated type");
    let dims = [config.width, config.height, config.depth];
    let dim = if config.is_3d() { 3 } else { 2 };
    let periodic =
        [0, 1, 2].map(|a| config.boundary_condition.axis(a) == BoundaryCondition::Periodic);
    // Site index of integer coordinates, wrapped on periodic axes (None outside).
    let site = |p: [i64; 3]| -> Option<usize> {
        let mut q = [0usize; 3];
        for a in 0..3 {
            let n = dims[a] as i64;
            let v = if periodic[a] {
                p[a].rem_euclid(n)
            } else {
                p[a]
            };
            if !(0..n).contains(&v) {
                return None;
            }
            q[a] = v as usize;
        }
        Some((q[2] * dims[1] as usize + q[1]) * dims[0] as usize + q[0])
    };
    let mut sites = vec![0u32; config.geometry().len()];
    let mut cell_types: Vec<CellType> = Vec::new();
    let error =
        |field: &str, message: &'static str| crate::error::SimulationError::invalid(field, message);
    // The sites of a cube of side `size` with its lower corner at `c`.
    let cube = |c: [i64; 3], size: u32| -> Option<Vec<usize>> {
        let s = size as i64;
        let zs = if dim == 3 { s } else { 1 };
        let mut out = Vec::with_capacity((s * s * zs) as usize);
        for z in 0..zs {
            for y in 0..s {
                for x in 0..s {
                    out.push(site([c[0] + x, c[1] + y, c[2] + z])?);
                }
            }
        }
        Some(out)
    };
    for slab in &scatter.slabs {
        cell_types.push(ty(&slab.cell_type));
        let id = cell_types.len() as u32;
        let a = slab.axis.index();
        for (s, owner) in sites.iter_mut().enumerate() {
            let (x, y, z) = (
                s % dims[0] as usize,
                (s / dims[0] as usize) % dims[1] as usize,
                s / (dims[0] as usize * dims[1] as usize),
            );
            let v = [x, y, z][a] as u32;
            if *owner == 0 && v >= slab.from && v < slab.from + slab.thickness {
                *owner = id;
            }
        }
    }
    for (k, group) in scatter.cells.iter().enumerate() {
        if group.placement != Placement::Grid {
            continue;
        }
        let side = grid_side(group.count, dim).expect("validated grid");
        let t = ty(&group.cell_type);
        let layers = if dim == 3 { side } else { 1 };
        for gz in 0..layers {
            for gy in 0..side {
                for gx in 0..side {
                    if !group.places((gz * side + gy) * side + gx) {
                        continue;
                    }
                    let g = [gx, gy, gz];
                    let corner: [i64; 3] = std::array::from_fn(|a| {
                        if a == 2 && dim == 2 {
                            return 0;
                        }
                        let centre = (2 * g[a] as u64 + 1) * dims[a] as u64 / (2 * side as u64);
                        centre as i64 - group.size as i64 / 2
                    });
                    let block = cube(corner, group.size).ok_or_else(|| {
                        error(
                            &format!("initialization.scatter.cells[{k}]"),
                            "a grid cell lies outside the lattice",
                        )
                    })?;
                    if block.iter().any(|&s| sites[s] != 0) {
                        return Err(error(
                            &format!("initialization.scatter.cells[{k}]"),
                            "grid cells overlap",
                        ));
                    }
                    cell_types.push(t);
                    let id = cell_types.len() as u32;
                    for s in block {
                        sites[s] = id;
                    }
                }
            }
        }
    }
    if let Some(rods) = &scatter.rods {
        let t = ty(&rods.cell_type);
        let half = rods.length / 2.0;
        let r2 = rods.radius * rods.radius;
        let reach = half + rods.radius;
        let mut block: Vec<usize> = Vec::new();
        for _ in 0..rods.count {
            let id = cell_types.len() as u32 + 1;
            for _ in 0..if rods.separate { 10_000 } else { 1 } {
                let centre: [f64; 3] = std::array::from_fn(|a| {
                    if a == 2 && dim == 2 {
                        0.0
                    } else {
                        uniform_unit(rng) * dims[a] as f64
                    }
                });
                let dir = crate::model::steppables::random_direction(rng, dim == 3);
                block.clear();
                let mut blocked = false;
                let lo = |a: usize| libm::floor(centre[a] - reach) as i64;
                let hi = |a: usize| libm::ceil(centre[a] + reach) as i64;
                let (z0, z1) = if dim == 3 { (lo(2), hi(2)) } else { (0, 0) };
                for z in z0..=z1 {
                    for y in lo(1)..=hi(1) {
                        for x in lo(0)..=hi(0) {
                            let v = [
                                x as f64 - centre[0],
                                y as f64 - centre[1],
                                z as f64 - centre[2],
                            ];
                            let along = if rods.length > 0.0 {
                                v[0] * dir[0] + v[1] * dir[1] + v[2] * dir[2]
                            } else {
                                0.0
                            };
                            if along.abs() > half {
                                continue;
                            }
                            let off: f64 = (0..3).map(|a| (v[a] - along * dir[a]).powi(2)).sum();
                            if off > r2 {
                                continue;
                            }
                            if let Some(s) = site([x, y, z]) {
                                if sites[s] == 0 {
                                    block.push(s);
                                } else {
                                    blocked = true;
                                }
                            }
                        }
                    }
                }
                if !(rods.separate && blocked) {
                    break;
                }
                block.clear();
            }
            for &s in &block {
                sites[s] = id;
            }
            if !block.is_empty() {
                cell_types.push(t);
            }
        }
    }
    for (k, group) in scatter.cells.iter().enumerate() {
        if group.placement != Placement::Random {
            continue;
        }
        let t = ty(&group.cell_type);
        let size = group.size;
        for _ in 0..group.count {
            let mut placed = false;
            for _ in 0..100_000 {
                let corner: [i64; 3] = std::array::from_fn(|a| {
                    if a == 2 && dim == 2 {
                        return 0;
                    }
                    let span = if periodic[a] {
                        dims[a]
                    } else {
                        dims[a] - size + 1
                    };
                    uniform_below(rng, span) as i64
                });
                let Some(block) = cube(corner, size) else {
                    continue;
                };
                if block.iter().all(|&s| sites[s] == 0) {
                    cell_types.push(t);
                    let id = cell_types.len() as u32;
                    for s in block {
                        sites[s] = id;
                    }
                    placed = true;
                    break;
                }
            }
            if !placed {
                return Err(error(
                    &format!("initialization.scatter.cells[{k}]"),
                    "no free place found for a cell: the lattice is too full",
                ));
            }
        }
    }
    if cell_types.is_empty() {
        return Err(error("initialization.scatter", "places no cell"));
    }
    let mut lattice = Lattice::new3(config.width, config.height, config.depth);
    for (s, &id) in sites.iter().enumerate() {
        lattice.set(s, CellId::new(id));
    }
    let mut cells = Cells::new(
        cell_types.len() as u32,
        cell_types[0],
        config.target_area(cell_types[0]),
    );
    for (k, &t) in cell_types.iter().enumerate() {
        let id = CellId::new(k as u32 + 1);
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

/// The initial condition of `initialization.uniform`: the region filled with cells of
/// `width` sites per axis on a pitch of `width + gap`, x fastest, their types cycling
/// through the list (CompuCell3D's `UniformInitializer`). With `shuffle` the cycle is
/// permuted over the cells, which keeps the count of each type and scatters them;
/// otherwise no random numbers are used.
pub(crate) fn uniform_state(config: &SimulationConfig) -> Result<State> {
    let uniform = config
        .initialization
        .uniform
        .as_ref()
        .expect("a uniform block");
    let types = config.types();
    let region = uniform.region(config.width, config.height, config.depth);
    let three_d = config.is_3d();
    let corners = uniform.corners(region, three_d);
    let (w, h) = (config.width as usize, config.height as usize);
    let mut lattice = Lattice::new3(config.width, config.height, config.depth);
    let mut cell_types: Vec<CellType> = Vec::with_capacity(corners.len());
    let mut order: Vec<usize> = (0..corners.len()).collect();
    if uniform.shuffle {
        // Fisher-Yates over the cells, from the project's seed: the same cycle, scattered.
        let mut rng = SimRng::seed_from_u64(config.seed);
        for i in (1..order.len()).rev() {
            let j = crate::monte_carlo::uniform_below(&mut rng, i as u32 + 1) as usize;
            order.swap(i, j);
        }
    }
    for (k, corner) in corners.iter().enumerate() {
        let t = types
            .id(&uniform.types[order[k] % uniform.types.len()])
            .expect("validated type");
        cell_types.push(t);
        let id = CellId::new(cell_types.len() as u32);
        let layers = if three_d { uniform.width } else { 1 };
        for dz in 0..layers {
            for dy in 0..uniform.width {
                for dx in 0..uniform.width {
                    let x = (region.x + corner[0] + dx) as usize;
                    let y = (region.y + corner[1] + dy) as usize;
                    let z = (region.z + corner[2] + dz) as usize;
                    lattice.set((z * h + y) * w + x, id);
                }
            }
        }
    }
    let mut cells = Cells::new(
        cell_types.len() as u32,
        cell_types[0],
        config.target_area(cell_types[0]),
    );
    for (k, &t) in cell_types.iter().enumerate() {
        let id = CellId::new(k as u32 + 1);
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

/// Incremental builder for the reference initial condition, so that the 400 MCS
/// equilibration can be spread over many short calls (e.g. in a Web Worker).
///
/// [`Simulation::new`] is equivalent to `Initializer::new(config)?.finish()`.
#[derive(Clone, Debug)]
pub struct Initializer {
    simulation: Simulation,
    total: u64,
    remaining: u64,
}

impl Initializer {
    /// Validates the configuration and builds the tiled homotypic aggregate.
    pub fn new(config: SimulationConfig) -> Result<Self> {
        config.validate()?;
        if config.initialization.pif.is_some() {
            return Err(crate::error::SimulationError::invalid(
                "initialization.pif",
                "the PIF file must be read by the caller and passed to `Initializer::from_layout`",
            ));
        }
        let mut rng = SimRng::seed_from_u64(config.seed);
        if config.initialization.uniform.is_some() {
            let state = uniform_state(&config)?;
            let mut simulation = Simulation::from_parts(config, state, rng);
            simulation.begin_sorting();
            return Ok(Self {
                simulation,
                total: 0,
                remaining: 0,
            });
        }
        if config.initialization.scatter.is_some() {
            let state = scatter_state(&config, &mut rng)?;
            let mut simulation = Simulation::from_parts(config, state, rng);
            simulation.begin_sorting();
            return Ok(Self {
                simulation,
                total: 0,
                remaining: 0,
            });
        }
        let state = tile_square_aggregate(&config, &mut rng);
        let total = config.initialization.equilibration_mcs as u64 * config.attempts_per_mcs();
        let mut simulation = Simulation::from_parts(config, state, rng);
        simulation.begin_equilibration();
        Ok(Self {
            simulation,
            total,
            remaining: total,
        })
    }

    /// Builds the initial condition from a PIF layout ([`crate::pif::parse`]): the cells,
    /// their types and their target areas as given, with no tiling, equilibration or
    /// typing. The random stream starts unused at t = 0.
    pub fn from_layout(config: SimulationConfig, layout: crate::pif::Layout) -> Result<Self> {
        config.validate()?;
        if layout.sites.len() != config.geometry().len() {
            return Err(crate::error::SimulationError::invalid(
                "initialization.pif",
                "was read for another lattice size",
            ));
        }
        let rng = SimRng::seed_from_u64(config.seed);
        let mut lattice = Lattice::new3(config.width, config.height, config.depth);
        for (s, &id) in layout.sites.iter().enumerate() {
            lattice.set(s, CellId::new(id));
        }
        let first = layout.types[0];
        let mut cells = Cells::new(layout.cell_count(), first, config.target_area(first));
        for (k, &t) in layout.types.iter().enumerate() {
            let id = CellId::new(k as u32 + 1);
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
        let state = State {
            lattice,
            cells,
            neighbors,
            trackers: Default::default(),
            occupancy: None,
            sweep: None,
        };
        let mut simulation = Simulation::from_parts(config, state, rng);
        simulation.begin_sorting();
        simulation
            .verify_invariants()
            .map_err(|e| crate::error::SimulationError::invalid("initialization.pif", e))?;
        Ok(Self {
            simulation,
            total: 0,
            remaining: 0,
        })
    }

    /// Runs at most `max_attempts` equilibration attempts. Returns `true` when done.
    pub fn advance(&mut self, max_attempts: u64) -> bool {
        let n = max_attempts.min(self.remaining);
        self.simulation.run_attempts(n);
        self.remaining -= n;
        self.remaining == 0
    }

    /// Fraction of equilibration completed, in `[0, 1]`.
    pub fn progress(&self) -> f64 {
        if self.total == 0 {
            1.0
        } else {
            1.0 - self.remaining as f64 / self.total as f64
        }
    }

    /// Whether equilibration has finished.
    pub fn is_done(&self) -> bool {
        self.remaining == 0
    }

    /// The homotypic aggregate in its current state (for progress display).
    pub fn simulation(&self) -> &Simulation {
        &self.simulation
    }

    /// Completes equilibration, assigns cell types and resets the clock to t = 0.
    pub fn finish(mut self) -> Simulation {
        if self.simulation.config().initialization.is_given() {
            // Built by `from_layout` or scattered: already typed and at t = 0.
            return self.simulation;
        }
        self.advance(self.remaining);
        self.simulation.begin_sorting();
        self.simulation
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn partition_is_strictly_increasing_and_complete() {
        let mut rng = SimRng::seed_from_u64(1);
        for (length, parts) in [(202, 32), (126, 20), (10, 10), (7, 1), (100, 3)] {
            for jitter in [0.0, 0.25, 0.5] {
                let cuts = partition(length, parts, jitter, &mut rng);
                assert_eq!(cuts.len(), parts as usize + 1);
                assert_eq!((cuts[0], *cuts.last().unwrap()), (0, length));
                assert!(cuts.windows(2).all(|w| w[0] < w[1]), "{cuts:?}");
            }
        }
    }

    #[test]
    fn tiling_creates_requested_cells_with_mean_target_area() {
        let mut large = SimulationConfig::default();
        (large.width, large.height, large.initialization.cell_count) = (300, 300, 1024);
        for (name, config) in [
            ("default", SimulationConfig::default()),
            ("1024 cells", large),
        ] {
            let mut rng = SimRng::seed_from_u64(config.seed);
            let state = tile_square_aggregate(&config, &mut rng);
            let n = config.initialization.cell_count;
            assert_eq!(state.cells.cell_count(), n as usize);
            let areas: Vec<u32> = state.cells.ids().map(|id| state.cells.area(id)).collect();
            assert!(areas.iter().all(|&a| a > 0));
            let side = config.aggregate_side() as u64;
            assert_eq!(areas.iter().map(|&a| a as u64).sum::<u64>(), side * side);
            let mean = areas.iter().sum::<u32>() as f64 / n as f64;
            assert!((mean - 40.0).abs() < 0.5, "{name}: mean area {mean}");
            // "Various sizes": jitter produces more than one distinct area.
            let distinct: std::collections::BTreeSet<_> = areas.iter().collect();
            assert!(distinct.len() > 5);
            // Medium margin on every side.
            let (w, h) = (config.width, config.height);
            for x in 0..w {
                assert!(state.lattice.at(x, 0).is_medium());
                assert!(state.lattice.at(x, h - 1).is_medium());
            }
        }
    }

    #[test]
    fn cells_are_rectangles() {
        let config = SimulationConfig::default();
        let mut rng = SimRng::seed_from_u64(3);
        let state = tile_square_aggregate(&config, &mut rng);
        let n = state.cells.len();
        let (mut min_x, mut min_y) = (vec![u32::MAX; n], vec![u32::MAX; n]);
        let (mut max_x, mut max_y) = (vec![0; n], vec![0; n]);
        for (i, id) in state.lattice.sites().iter().enumerate() {
            let (x, y) = state.lattice.coords(i);
            let k = id.index();
            min_x[k] = min_x[k].min(x);
            min_y[k] = min_y[k].min(y);
            max_x[k] = max_x[k].max(x);
            max_y[k] = max_y[k].max(y);
        }
        for id in state.cells.ids() {
            let k = id.index();
            let bbox = (max_x[k] - min_x[k] + 1) * (max_y[k] - min_y[k] + 1);
            assert_eq!(bbox, state.cells.area(id));
        }
    }

    #[test]
    fn typing_assigns_exact_fraction() {
        let mut cells = Cells::new(1024, CellType::Dark, 40);
        let mut rng = SimRng::seed_from_u64(5);
        assign_types(&mut cells, &[0.5, 0.5], &mut rng);
        let dark = cells
            .ids()
            .filter(|&id| cells.cell_type(id) == CellType::Dark)
            .count();
        assert_eq!(dark, 512);
        assign_types(&mut cells, &[0.0, 1.0], &mut rng);
        assert!(cells.ids().all(|id| cells.cell_type(id) == CellType::Light));
    }
}
