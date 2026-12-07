//! Steppables: model updates that run once per whole MCS of the run (CompuCell3D's
//! `Steppable`), in the order the model lists them.
//!
//! A steppable reads and writes the shared [`World`] (domain, fields, per-cell
//! bookkeeping) and changes cells only through a [`CellEditor`], which keeps the lattice,
//! the cell list and every watcher consistent. Structural changes (division, type
//! changes) therefore only ever happen between Monte Carlo attempts, never inside one;
//! this is why TissueSim needs no per-attempt `Stepper`.

use std::collections::{HashSet, VecDeque};

use crate::cell::{CellId, CellType, Cells};
use crate::lattice::Lattice;
use crate::monte_carlo::{SimRng, State, uniform_below};
use crate::morphogenesis::{DifferentiationConfig, DomainConfig, GrowthConfig, SamConfig};
use crate::neighborhood::BoundaryCondition;

use super::World;
use super::watchers::CellWatcher;

/// The only way a steppable changes cells.
#[derive(Debug)]
pub(crate) struct CellEditor<'a> {
    state: &'a mut State,
}

impl<'a> CellEditor<'a> {
    pub fn new(state: &'a mut State) -> Self {
        Self { state }
    }

    /// The lattice (read-only).
    #[inline]
    pub fn lattice(&self) -> &Lattice {
        &self.state.lattice
    }

    /// The cell list (read-only).
    #[inline]
    pub fn cells(&self) -> &Cells {
        &self.state.cells
    }

    /// Changes the type of a cell.
    pub fn set_type(&mut self, id: CellId, cell_type: CellType) {
        self.state.cells.set_type(id, cell_type);
    }

    /// Changes the target area of a cell.
    pub fn set_target_area(&mut self, id: CellId, area: u32) {
        self.state.cells.set_target_area(id, area);
    }

    /// Appends a new, empty cell.
    pub fn add_cell(&mut self, cell_type: CellType, target_area: u32) -> CellId {
        self.state.trackers.on_add_cell();
        self.state.cells.add_cell(cell_type, target_area)
    }

    /// Moves `site` to cell `to`, updating areas and watchers.
    pub fn move_site(&mut self, site: usize, to: CellId) {
        self.state.apply_copy_tracked(site, to);
    }
}

/// One model update per whole MCS.
pub(crate) trait Steppable {
    /// Runs the update. Every random number comes from the simulation's stream.
    fn step(&self, world: &mut World, editor: &mut CellEditor<'_>, rng: &mut SimRng);
}

/// The compiled-in steppables (enum dispatch).
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Step {
    /// The domain grows to `initial_length + growth_per_mcs · max(0, t − start_mcs)`.
    DomainGrowth(DomainConfig),
    /// `steps_per_mcs` reaction–diffusion steps on the integrated rows.
    ReactionDiffusion,
    /// SAM decays and is secreted by every site of a secreting cell.
    Secretion(SamConfig),
    /// Cells of type `from` whose mean activator exceeds `threshold` become `to`.
    Differentiation(DifferentiationConfig),
    /// Growing cells raise their target area; cells at twice it divide.
    GrowthAndDivision(GrowthConfig),
}

impl Steppable for Step {
    fn step(&self, world: &mut World, editor: &mut CellEditor<'_>, rng: &mut SimRng) {
        match self {
            Step::DomainGrowth(domain) => {
                let elapsed = world.steps.saturating_sub(domain.start_mcs) as f64;
                world.domain_length = (domain.initial_length as f64
                    + domain.growth_per_mcs * elapsed)
                    .min(world.axis.distal_len() as f64);
                world.limit = world.domain_length.floor() as u32;
            }
            Step::ReactionDiffusion => {
                let domain_length = world.domain_length;
                if let Some(rd) = &mut world.rd {
                    let (lo, hi) = rd.integration_rows(domain_length);
                    rd.advance(lo, hi);
                }
            }
            Step::Secretion(sam) => {
                let keep = 1.0 - sam.decay;
                let rate = sam.secretion.by_index();
                let cells = editor.cells();
                for (s, id) in editor.lattice().sites().iter().enumerate() {
                    let value = &mut world.sam[s];
                    if sam.decay > 0.0 {
                        *value *= keep;
                    }
                    *value += rate[cells.cell_type(*id).index()];
                }
            }
            Step::Differentiation(rule) => differentiate(rule, world, editor),
            Step::GrowthAndDivision(growth) => grow_and_divide(growth, world, editor, rng),
        }
    }
}

fn differentiate(rule: &DifferentiationConfig, world: &mut World, editor: &mut CellEditor<'_>) {
    let Some(rd) = &world.rd else {
        return;
    };
    let cells = editor.cells();
    let mut sum = vec![0.0; cells.len()];
    for (s, id) in editor.lattice().sites().iter().enumerate() {
        if cells.cell_type(*id) == rule.from {
            sum[id.index()] += rd.sample(rd.activator(), world.lateral[s], world.distal[s]);
        }
    }
    for id in (1..cells.len() as u32).map(CellId::new) {
        let cells = editor.cells();
        let area = cells.area(id);
        if area > 0
            && cells.cell_type(id) == rule.from
            && sum[id.index()] / area as f64 > rule.threshold
        {
            editor.set_type(id, rule.to);
            let extra = world.growth[id.index()].floor() as u32;
            editor.set_target_area(id, world.target_areas[rule.to.index()] + extra);
            world.differentiations += 1;
        }
    }
}

fn grow_and_divide(
    growth: &GrowthConfig,
    world: &mut World,
    editor: &mut CellEditor<'_>,
    rng: &mut SimRng,
) {
    let doubling = growth.doubling_mcs.by_index();
    let grow = match growth.target_density {
        None => true,
        Some(target) => {
            let lattice = editor.lattice();
            let occupied = lattice.len() as f64 - editor.cells().area(CellId::MEDIUM) as f64;
            let domain =
                world.axis.lateral_len() as f64 * world.limit.min(world.axis.distal_len()) as f64;
            occupied < target * domain
        }
    };
    let mut dividing = Vec::new();
    let n = editor.cells().len();
    for id in (1..n as u32).map(CellId::new) {
        let t = editor.cells().cell_type(id);
        let d = doubling[t.index()];
        if d <= 0.0 || editor.cells().area(id) == 0 {
            continue;
        }
        let base = world.target_areas[t.index()];
        let progress = &mut world.growth[id.index()];
        if grow {
            *progress = (*progress + base as f64 / d).min(base as f64);
            let target = base + progress.floor() as u32;
            editor.set_target_area(id, target);
        }
        if editor.cells().area(id) >= 2 * base {
            dividing.push(id);
        }
    }
    if dividing.is_empty() {
        return;
    }
    let mut slot = vec![usize::MAX; n];
    for (k, id) in dividing.iter().enumerate() {
        slot[id.index()] = k;
    }
    let mut sites: Vec<Vec<usize>> = vec![Vec::new(); dividing.len()];
    for (s, id) in editor.lattice().sites().iter().enumerate() {
        let k = slot[id.index()];
        if k != usize::MAX {
            sites[k].push(s);
        }
    }
    for (k, &parent) in dividing.iter().enumerate() {
        if let Some(half) = split(world.boundary, editor.lattice(), parent, &sites[k], rng) {
            let t = editor.cells().cell_type(parent);
            let base = world.target_areas[t.index()];
            let child = editor.add_cell(t, base);
            for &s in &half {
                editor.move_site(s, child);
            }
            editor.set_target_area(parent, base);
            world.growth[parent.index()] = 0.0;
            world.growth.push(0.0);
            world.divisions += 1;
        }
    }
}

/// Algorithm 3 of Izaguirre et al. (2004): breadth-first search through the cell's
/// 4-connected sites from a random boundary site; the first ⌊area/2⌋ sites visited form
/// the daughter. Returns `None` (no division this step) if the search cannot reach that
/// many sites.
fn split(
    boundary: BoundaryCondition,
    lattice: &Lattice,
    cell: CellId,
    sites: &[usize],
    rng: &mut SimRng,
) -> Option<Vec<usize>> {
    let edge_sites: Vec<usize> = sites
        .iter()
        .copied()
        .filter(|&s| {
            let mut edge = false;
            let mut count = 0;
            for_each_axial(boundary, lattice, s, |n| {
                edge |= lattice.get(n) != cell;
                count += 1;
            });
            edge || count < 4
        })
        .collect();
    if edge_sites.is_empty() {
        return None;
    }
    let start = edge_sites[uniform_below(rng, edge_sites.len() as u32) as usize];
    let half = sites.len() / 2;
    let mut visited = HashSet::with_capacity(half);
    let mut order = Vec::with_capacity(half);
    let mut queue = VecDeque::new();
    visited.insert(start);
    queue.push_back(start);
    while let Some(s) = queue.pop_front() {
        order.push(s);
        if order.len() == half {
            return Some(order);
        }
        for_each_axial(boundary, lattice, s, |n| {
            if lattice.get(n) == cell && visited.insert(n) {
                queue.push_back(n);
            }
        });
    }
    None
}

/// Calls `f` for the up-to-four axial neighbours of `site` (left, right, up, down).
fn for_each_axial(
    boundary: BoundaryCondition,
    lattice: &Lattice,
    site: usize,
    mut f: impl FnMut(usize),
) {
    let (w, h) = (lattice.width() as i64, lattice.height() as i64);
    let (x, y) = lattice.coords(site);
    let periodic = boundary == BoundaryCondition::Periodic;
    for (dx, dy) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1)] {
        let (mut nx, mut ny) = (x as i64 + dx, y as i64 + dy);
        if periodic {
            nx = nx.rem_euclid(w);
            ny = ny.rem_euclid(h);
        } else if !(0..w).contains(&nx) || !(0..h).contains(&ny) {
            continue;
        }
        f((ny * w + nx) as usize);
    }
}
