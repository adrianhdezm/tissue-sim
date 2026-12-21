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
use crate::monte_carlo::{SimRng, State, uniform_below, uniform_unit};
use crate::morphogenesis::{Division, DomainConfig};
use crate::neighborhood::{Boundaries, BoundaryCondition};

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

    /// The centre-of-mass watcher (needs it switched on).
    pub fn centre(&self) -> &super::watchers::CentreTracker {
        self.state.trackers.centre.as_ref().expect("centre tracker")
    }

    /// The stop-signal contacts, if tracked.
    pub fn contacts(&self) -> Option<&super::watchers::ContactTracker> {
        self.state.trackers.contacts.as_ref()
    }

    /// The desensitizing contacts, if tracked.
    pub fn sensing(&self) -> Option<&super::watchers::ContactTracker> {
        self.state.trackers.sensing.as_ref()
    }

    /// Lowers every site activity of the Act model by one.
    pub fn decay_activity(&mut self) {
        if let Some(a) = &mut self.state.trackers.activity {
            a.decay();
        }
    }

    /// The site nearest a cell's centre of mass (needs the centre tracker).
    pub fn nearest_site(&self, id: CellId) -> Option<usize> {
        self.centre().nearest_site(id)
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
    /// The domain grows to `initial_length + growth_per_mcs · max(0, t − start_mcs)`,
    /// plus whatever the density trigger added.
    DomainGrowth(DomainConfig),
    /// `steps_per_mcs` reaction–diffusion steps on the integrated rows.
    ReactionDiffusion,
    /// SAM decays and is secreted by every site of a secreting cell.
    Secretion {
        /// Secretion per site per MCS, by type.
        rate: [f64; CellType::MAX],
        /// Fraction lost per MCS.
        decay: f64,
    },
    /// The cell-type map: each cell takes the first row whose `from` is its type and
    /// whose conditions all hold on the field means at the start of the step.
    TypeTransitions(Vec<Transition>),
    /// Growing cells raise their target area; cells at twice it divide.
    GrowthAndDivision {
        /// Doubling time of the target area, by type (≤ 0: does not grow).
        doubling: [f64; CellType::MAX],
        /// Growth pauses at or above this cell density.
        target_density: Option<f64>,
        /// How a dividing cell is cut.
        division: Division,
    },
    /// Random type changes: each live cell of a row's `from` type, in id order, draws
    /// one uniform per row and changes type below its probability.
    Apoptosis(Vec<RandomTransition>),
    /// Cells of a dying type lose target volume every MCS.
    Death(Box<Death>),
    /// Every diffusing field, in list order.
    Fields,
    /// Growth and type changes read from the fields at each cell's centre.
    Behaviour(Box<Behaviour>),
    /// Division of the cells above a volume.
    Division(Box<Divide>),
    /// Links at least `max` long (or to a cell with no site) break for good.
    Ruptures { max: f64 },
    /// Polarity updates and stop signals of [`World::polarity`].
    Persistence,
    /// The actin bundles of [`World::dendrites`].
    Dendrites,
    /// Loss and recovery of chemotactic sensitivity ([`World::sensitivity`]).
    Sensitivity,
    /// Cells leaving and entering ([`World::turnover`]).
    Turnover,
    /// Every site activity of the Act model falls by one.
    ActDecay,
    /// Growth of the target volume and division at a sampled volume
    /// (`proliferation`, Belousov et al. 2024).
    Proliferation(Box<crate::kinetics::Proliferation>),
}

/// `cell_behaviour` growth and transitions, resolved to type indices.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Behaviour {
    pub growth: Vec<Growth>,
    pub transitions: Vec<FieldRule>,
    /// Number of diffusing fields (size of the per-cell sample cache).
    pub fields: usize,
}

/// One growth rule.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Growth {
    pub types: [bool; CellType::MAX],
    pub field: usize,
    pub volume_rate: f64,
    pub surface_rate: f64,
    pub k: f64,
    pub above: Option<f64>,
    pub after_mcs: Option<u64>,
    /// Neighbour types that count and the limit on the common surface.
    pub contact: Option<([bool; CellType::MAX], f64)>,
}

/// One field-driven type change.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct FieldRule {
    pub from: [bool; CellType::MAX],
    pub to: CellType,
    pub field: usize,
    pub above: bool,
    pub threshold: f64,
    pub after_mcs: Option<u64>,
    /// Whether `to` is a dying type (counted as a death).
    pub kills: bool,
}

/// Division at a volume: per type, the volume to exceed and the daughter's type.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Divide {
    pub rule: [Option<(u32, CellType)>; CellType::MAX],
    pub method: Division,
}

/// Cells of a dying type lose `shrink` of target volume per MCS, down to `floor`.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Death {
    /// Target volume lost per MCS, by type (only dying types are used).
    pub shrink: [f64; CellType::MAX],
    /// Lowest target, by type (`None`: no floor).
    pub floor: [Option<f64>; CellType::MAX],
    /// Whether a type is dying.
    pub dying: [bool; CellType::MAX],
}

/// One row of `apoptosis`.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RandomTransition {
    pub from: CellType,
    pub to: CellType,
    pub probability: f64,
    /// Whether `to` is a dying type (counted as a death).
    pub kills: bool,
}

impl Steppable for Step {
    fn step(&self, world: &mut World, editor: &mut CellEditor<'_>, rng: &mut SimRng) {
        match self {
            Step::DomainGrowth(domain) => {
                let elapsed = world.steps.saturating_sub(domain.start_mcs) as f64;
                let prescribed = domain.initial_length as f64 + domain.growth_per_mcs * elapsed;
                // Without a trigger the extra length is 0 and is not added, so the length
                // is bit-identical to earlier versions.
                let length = |extra: f64| {
                    if extra == 0.0 {
                        prescribed
                    } else {
                        prescribed + extra
                    }
                };
                let max = world.axis.distal_len() as f64;
                world.domain_length = length(world.triggered_length).min(max);
                world.limit = world.domain_length.floor() as u32;
                if let Some(trigger) = &domain.density_trigger
                    && world.steps >= world.division_pause_until
                    && world.domain_length < max
                    && tip_density(world, editor, trigger.window) > trigger.threshold
                {
                    world.triggered_length += trigger.growth as f64;
                    world.domain_length = length(world.triggered_length).min(max);
                    world.limit = world.domain_length.floor() as u32;
                    world.division_pause_until = world.steps + 1 + trigger.pause_mcs;
                }
            }
            Step::ReactionDiffusion => {
                let domain_length = world.domain_length;
                if let Some(rd) = &mut world.rd {
                    let (lo, hi) = rd.integration_rows(domain_length);
                    rd.advance(lo, hi);
                }
            }
            Step::Secretion { rate, decay } => {
                let keep = 1.0 - decay;
                let cells = editor.cells();
                for (s, id) in editor.lattice().sites().iter().enumerate() {
                    let value = &mut world.sam[s];
                    if *decay > 0.0 {
                        *value *= keep;
                    }
                    *value += rate[cells.cell_type(*id).index()];
                }
            }
            Step::TypeTransitions(rows) => transition(rows, world, editor),
            Step::GrowthAndDivision {
                doubling,
                target_density,
                division,
            } => grow_and_divide(doubling, *target_density, *division, world, editor, rng),
            Step::Apoptosis(rows) => {
                for id in (1..editor.cells().len() as u32).map(CellId::new) {
                    for row in rows {
                        let cells = editor.cells();
                        if cells.area(id) == 0 || cells.cell_type(id) != row.from {
                            continue;
                        }
                        if uniform_unit(rng) < row.probability {
                            editor.set_type(id, row.to);
                            world.apoptoses += 1;
                            if row.kills {
                                world.deaths += 1;
                            }
                        }
                    }
                }
            }
            Step::Behaviour(b) => behave(b, world, editor),
            Step::Division(d) => divide(d, world, editor, rng),
            Step::Ruptures { max } => rupture(*max, world, editor),
            Step::Persistence => {
                let steps = world.steps;
                if let Some(p) = &mut world.polarity {
                    p.step(steps, editor, rng);
                }
            }
            Step::Dendrites => {
                if let Some(d) = &mut world.dendrites {
                    d.step(editor, rng);
                }
            }
            Step::Sensitivity => {
                let steps = world.steps;
                if let Some(s) = &mut world.sensitivity {
                    s.step(steps, &world.fields, editor);
                }
            }
            Step::Turnover => super::turnover::Turnover::step(world, editor, rng),
            Step::Proliferation(p) => proliferate(p, world, editor, rng),
            Step::ActDecay => editor.decay_activity(),
            Step::Fields => {
                for field in &mut world.fields {
                    field.step(editor.lattice(), editor.cells());
                }
            }
            Step::Death(death) => {
                let Death {
                    shrink,
                    floor,
                    dying,
                } = &**death;
                let cells = editor.cells();
                for id in cells.ids() {
                    let t = cells.cell_type(id).index();
                    if !dying[t] || cells.area(id) == 0 {
                        continue;
                    }
                    let target = &mut world.volume_target[id.index()];
                    *target -= shrink[t];
                    if let Some(f) = floor[t] {
                        *target = target.max(f);
                    }
                }
            }
        }
    }
}

/// Fraction of the sites in the last `window` distal rows below the domain limit that
/// cells occupy.
fn tip_density(world: &World, editor: &CellEditor<'_>, window: u32) -> f64 {
    let hi = world.limit.min(world.axis.distal_len());
    let lo = hi.saturating_sub(window);
    let (mut occupied, mut total) = (0u64, 0u64);
    for (s, id) in editor.lattice().sites().iter().enumerate() {
        let d = world.distal[s];
        if d >= lo && d < hi {
            total += 1;
            occupied += u64::from(!id.is_medium());
        }
    }
    if total == 0 {
        0.0
    } else {
        occupied as f64 / total as f64
    }
}

/// A field a transition condition reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FieldRef {
    Activator,
    Inhibitor,
    Sam,
    /// Index into [`World::gradients`].
    Gradient(usize),
}

/// `mean(field) > threshold` (`above`) or `mean(field) < threshold`.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Condition {
    pub field: FieldRef,
    pub above: bool,
    pub threshold: f64,
}

/// One row of the cell-type map, with resolved types and fields.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Transition {
    pub from: CellType,
    pub to: CellType,
    pub when: Vec<Condition>,
}

/// The value of a field at site `s`.
fn field_at(world: &World, field: FieldRef, s: usize) -> f64 {
    match field {
        FieldRef::Activator | FieldRef::Inhibitor => {
            let rd = world.rd.as_ref().expect("validated: reaction–diffusion");
            let values = if field == FieldRef::Activator {
                rd.activator()
            } else {
                rd.inhibitor()
            };
            world.sample(rd, values, s)
        }
        FieldRef::Sam => world.sam[s],
        FieldRef::Gradient(g) => world.gradient_at(g, s),
    }
}

fn transition(rows: &[Transition], world: &mut World, editor: &mut CellEditor<'_>) {
    // Sum of every field a condition reads, over the sites of each cell that some row
    // may change; the means are those of the state at the start of the step.
    let mut fields: Vec<FieldRef> = Vec::new();
    let mut responds = [false; CellType::MAX];
    for row in rows {
        responds[row.from.index()] = true;
        for c in &row.when {
            if !fields.contains(&c.field) {
                fields.push(c.field);
            }
        }
    }
    let cells = editor.cells();
    let mut sums = vec![vec![0.0; cells.len()]; fields.len()];
    for (s, id) in editor.lattice().sites().iter().enumerate() {
        if responds[cells.cell_type(*id).index()] {
            for (f, &field) in fields.iter().enumerate() {
                sums[f][id.index()] += field_at(world, field, s);
            }
        }
    }
    for id in (1..cells.len() as u32).map(CellId::new) {
        let cells = editor.cells();
        let area = cells.area(id);
        if area == 0 {
            continue;
        }
        let t = cells.cell_type(id);
        let holds = |c: &Condition| {
            let f = fields.iter().position(|&x| x == c.field).expect("listed");
            let mean = sums[f][id.index()] / area as f64;
            if c.above {
                mean > c.threshold
            } else {
                mean < c.threshold
            }
        };
        if let Some(row) = rows
            .iter()
            .find(|row| row.from == t && row.when.iter().all(holds))
        {
            editor.set_type(id, row.to);
            let extra = world.growth[id.index()].floor() as u32;
            editor.set_target_area(id, world.target_areas[row.to.index()] + extra);
            world.differentiations += 1;
        }
    }
}

fn grow_and_divide(
    doubling: &[f64; CellType::MAX],
    target_density: Option<f64>,
    division: Division,
    world: &mut World,
    editor: &mut CellEditor<'_>,
    rng: &mut SimRng,
) {
    let grow = match target_density {
        None => true,
        Some(target) => {
            let lattice = editor.lattice();
            let occupied = lattice.len() as f64 - editor.cells().area(CellId::MEDIUM) as f64;
            let domain =
                world.axis.section() as f64 * world.limit.min(world.axis.distal_len()) as f64;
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
    if world.steps < world.division_pause_until {
        dividing.clear();
    }
    if dividing.is_empty() {
        return;
    }
    let sites = sites_of(editor.lattice(), n, &dividing);
    for (k, &parent) in dividing.iter().enumerate() {
        let half = cut(
            division,
            world.boundary,
            editor.lattice(),
            parent,
            &sites[k],
            rng,
        );
        if let Some(half) = half {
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

/// The sites of each of `cells`, in site order.
fn sites_of(lattice: &Lattice, n: usize, cells: &[CellId]) -> Vec<Vec<usize>> {
    let mut slot = vec![usize::MAX; n];
    for (k, id) in cells.iter().enumerate() {
        slot[id.index()] = k;
    }
    let mut sites: Vec<Vec<usize>> = vec![Vec::new(); cells.len()];
    for (s, id) in lattice.sites().iter().enumerate() {
        let k = slot[id.index()];
        if k != usize::MAX {
            sites[k].push(s);
        }
    }
    sites
}

/// The daughter's sites of a dividing cell, or `None` if it cannot be cut.
fn cut(
    division: Division,
    boundary: Boundaries,
    lattice: &Lattice,
    parent: CellId,
    sites: &[usize],
    rng: &mut SimRng,
) -> Option<Vec<usize>> {
    match division {
        Division::BreadthFirst => split(boundary, lattice, parent, sites, rng),
        Division::LongAxis => split_by_plane(boundary, lattice, sites, None),
        Division::RandomPlane => split_by_plane(boundary, lattice, sites, Some(rng)),
    }
}

/// Growth, then type changes, cell by cell in id order, each reading the fields at the
/// cell's centre (sampled once per cell, before any change).
fn behave(b: &Behaviour, world: &mut World, editor: &mut CellEditor<'_>) {
    let mcs = world.steps - 1;
    let active = |after: Option<u64>| after.is_none_or(|a| mcs > a);
    let n = editor.cells().len();
    let mut sample = vec![0.0; b.fields];
    // Common surfaces, per growth rule with a contact limit, computed only when needed.
    let mut contacts: Vec<Option<Vec<u32>>> = vec![None; b.growth.len()];
    for (r, rule) in b.growth.iter().enumerate() {
        if let Some((with, _)) = rule.contact
            && active(rule.after_mcs)
        {
            contacts[r] = Some(common_surfaces(world, editor, &rule.types, &with));
        }
    }
    for id in (1..n as u32).map(CellId::new) {
        let Some(site) = editor.nearest_site(id) else {
            continue;
        };
        for (v, f) in sample.iter_mut().zip(&world.fields) {
            *v = f.values[site];
        }
        let t = editor.cells().cell_type(id);
        for (r, rule) in b.growth.iter().enumerate() {
            if !rule.types[t.index()] || !active(rule.after_mcs) {
                continue;
            }
            let c = sample[rule.field];
            if rule.above.is_some_and(|a| c <= a) {
                continue;
            }
            if let (Some((_, below)), Some(area)) = (rule.contact, &contacts[r])
                && area[id.index()] as f64 >= below
            {
                continue;
            }
            let f = c / (rule.k + c);
            world.volume_target[id.index()] += rule.volume_rate * f;
            if !world.surface_target.is_empty() {
                world.surface_target[id.index()] += rule.surface_rate * f;
            }
        }
        if let Some(rule) = b.transitions.iter().find(|r| {
            r.from[t.index()]
                && active(r.after_mcs)
                && if r.above {
                    sample[r.field] > r.threshold
                } else {
                    sample[r.field] < r.threshold
                }
        }) {
            editor.set_type(id, rule.to);
            world.transitions += 1;
            if rule.kills {
                world.deaths += 1;
            }
        }
    }
}

/// For every live cell of the `cells` types, its number of face bonds to sites of other
/// cells of the `with` types (CompuCell3D's summed `commonSurfaceArea`); 0 for others.
fn common_surfaces(
    world: &World,
    editor: &CellEditor<'_>,
    cells: &[bool; CellType::MAX],
    with: &[bool; CellType::MAX],
) -> Vec<u32> {
    let (lattice, list) = (editor.lattice(), editor.cells());
    let mut area = vec![0u32; list.len()];
    let sites = lattice.sites();
    for (s, &id) in sites.iter().enumerate() {
        if id.is_medium() || !cells[list.cell_type(id).index()] {
            continue;
        }
        for_each_axial(world.boundary, lattice, s, |n| {
            let other = sites[n];
            if other != id && !other.is_medium() && with[list.cell_type(other).index()] {
                area[id.index()] += 1;
            }
        });
    }
    area
}

/// Divides every live cell whose volume exceeds its type's limit, in id order. The mother
/// keeps its type and the daughter takes the rule's; both restart from their types'
/// base targets.
fn divide(d: &Divide, world: &mut World, editor: &mut CellEditor<'_>, rng: &mut SimRng) {
    let n = editor.cells().len();
    let dividing: Vec<CellId> = (1..n as u32)
        .map(CellId::new)
        .filter(|&id| {
            let cells = editor.cells();
            d.rule[cells.cell_type(id).index()].is_some_and(|(v, _)| cells.area(id) > v)
        })
        .collect();
    if dividing.is_empty() {
        return;
    }
    let sites = sites_of(editor.lattice(), n, &dividing);
    for (k, &parent) in dividing.iter().enumerate() {
        let Some(half) = cut(
            d.method,
            world.boundary,
            editor.lattice(),
            parent,
            &sites[k],
            rng,
        ) else {
            continue;
        };
        let t = editor.cells().cell_type(parent);
        let daughter = d.rule[t.index()].expect("dividing type").1;
        let child = editor.add_cell(daughter, world.target_areas[daughter.index()]);
        for &s in &half {
            editor.move_site(s, child);
        }
        editor.set_target_area(parent, world.target_areas[t.index()]);
        world.reset_targets_of(parent, t);
        world.volume_target.push(0.0);
        if !world.surface_target.is_empty() {
            world.surface_target.push(0.0);
        }
        world.reset_targets_of(child, daughter);
        if !world.links.is_empty() {
            world.links.push(Vec::new());
        }
        world.growth.push(0.0);
        world.divisions += 1;
    }
}

/// Removes every link longer than `max` (a rupture) or to a cell with no site left.
fn rupture(max: f64, world: &mut World, editor: &CellEditor<'_>) {
    let centre = editor.centre();
    let mut broken = Vec::new();
    for (a, list) in world.links.iter().enumerate() {
        for &b in list.iter().filter(|&&b| b as usize > a) {
            let ids = (CellId::new(a as u32), CellId::new(b));
            match (centre.centre(ids.0), centre.centre(ids.1)) {
                (Some(p), Some(q)) => {
                    if centre.distance(p, q) > max {
                        broken.push((a, b as usize, true));
                    }
                }
                _ => broken.push((a, b as usize, false)),
            }
        }
    }
    for (a, b, ruptured) in broken {
        world.links[a].retain(|&x| x as usize != b);
        world.links[b].retain(|&x| x as usize != a);
        if ruptured {
            world.ruptured_links += 1;
        }
    }
}

/// Algorithm 3 of Izaguirre et al. (2004): breadth-first search through the cell's
/// face-connected sites (4 in 2D, 6 in 3D) from a random boundary site; the first ⌊area/2⌋ sites visited form
/// the daughter. Returns `None` (no division this step) if the search cannot reach that
/// many sites.
fn split(
    boundary: Boundaries,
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
            edge || count < 2 * lattice.dim() as usize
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

/// Calls `f` for the face neighbours of `site`: left, right, up, down and, in 3D, front
/// and back.
pub(crate) fn for_each_axial(
    boundary: Boundaries,
    lattice: &Lattice,
    site: usize,
    mut f: impl FnMut(usize),
) {
    let (w, h, d) = (
        lattice.width() as i64,
        lattice.height() as i64,
        lattice.depth() as i64,
    );
    let (x, y, z) = lattice.coords3(site);
    let wrap = |v: i64, n: i64, axis: usize| -> Option<i64> {
        if (0..n).contains(&v) {
            Some(v)
        } else if boundary.axis(axis) == BoundaryCondition::Periodic {
            Some(v.rem_euclid(n))
        } else {
            None
        }
    };
    const FACES: [(i64, i64, i64); 6] = [
        (-1, 0, 0),
        (1, 0, 0),
        (0, -1, 0),
        (0, 1, 0),
        (0, 0, -1),
        (0, 0, 1),
    ];
    let faces = if d > 1 { &FACES[..] } else { &FACES[..4] };
    for &(dx, dy, dz) in faces {
        if let (Some(nx), Some(ny), Some(nz)) = (
            wrap(x as i64 + dx, w, 0),
            wrap(y as i64 + dy, h, 1),
            wrap(z as i64 + dz, d, 2),
        ) {
            f(((nz * h + ny) * w + nx) as usize);
        }
    }
}

/// Positions of `sites` relative to the first one, unwrapped across periodic edges by
/// the minimum-image rule (cells are assumed smaller than half the lattice).
fn unwrapped(boundary: Boundaries, lattice: &Lattice, sites: &[usize]) -> Vec<[f64; 3]> {
    let dims = [lattice.width(), lattice.height(), lattice.depth()].map(|v| v as i64);
    let origin = lattice.coords3(sites[0]);
    let origin = [origin.0, origin.1, origin.2].map(|v| v as i64);
    sites
        .iter()
        .map(|&s| {
            let (x, y, z) = lattice.coords3(s);
            let mut p = [0.0; 3];
            for (axis, v) in [x, y, z].into_iter().enumerate() {
                let mut delta = v as i64 - origin[axis];
                let n = dims[axis];
                if boundary.axis(axis) == BoundaryCondition::Periodic {
                    if 2 * delta > n {
                        delta -= n;
                    } else if 2 * delta < -n {
                        delta += n;
                    }
                }
                p[axis] = delta as f64;
            }
            p
        })
        .collect()
}

/// Splits a cell by the plane through its centroid perpendicular to its longest axis of
/// inertia (`rng` = `None`) or to a uniformly random direction (two uniforms in 3D, one in
/// 2D). The sites on the positive side form the daughter. Returns `None` if one side
/// would be empty.
fn split_by_plane(
    boundary: Boundaries,
    lattice: &Lattice,
    sites: &[usize],
    rng: Option<&mut SimRng>,
) -> Option<Vec<usize>> {
    if sites.len() < 2 {
        return None;
    }
    let points = unwrapped(boundary, lattice, sites);
    let n = points.len() as f64;
    let mut c = [0.0; 3];
    for p in &points {
        for k in 0..3 {
            c[k] += p[k];
        }
    }
    c = c.map(|v| v / n);
    let three_d = lattice.dim() == 3;
    let normal = match rng {
        Some(rng) => random_direction(rng, three_d),
        None => {
            let mut m = [[0.0; 3]; 3];
            for p in &points {
                let d = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
                for i in 0..3 {
                    for j in 0..3 {
                        m[i][j] += d[i] * d[j];
                    }
                }
            }
            principal_axis(m)
        }
    };
    let daughter: Vec<usize> = sites
        .iter()
        .zip(&points)
        .filter(|(_, p)| {
            (p[0] - c[0]) * normal[0] + (p[1] - c[1]) * normal[1] + (p[2] - c[2]) * normal[2] > 0.0
        })
        .map(|(&s, _)| s)
        .collect();
    (!daughter.is_empty() && daughter.len() < sites.len()).then_some(daughter)
}

/// A uniformly random unit vector (in the xy plane in 2D).
pub(crate) fn random_direction(rng: &mut SimRng, three_d: bool) -> [f64; 3] {
    use crate::monte_carlo::uniform_unit;
    let phi = 2.0 * std::f64::consts::PI * uniform_unit(rng);
    if three_d {
        let cos_theta = 2.0 * uniform_unit(rng) - 1.0;
        let sin_theta = libm::sqrt((1.0 - cos_theta * cos_theta).max(0.0));
        [
            sin_theta * libm::cos(phi),
            sin_theta * libm::sin(phi),
            cos_theta,
        ]
    } else {
        [libm::cos(phi), libm::sin(phi), 0.0]
    }
}

/// Eigenvector of the largest eigenvalue of a symmetric 3 × 3 matrix (cyclic Jacobi
/// rotations; plain IEEE arithmetic and `libm`, so native and WebAssembly agree).
#[allow(clippy::needless_range_loop)] // index form mirrors the rotation formulas
pub(crate) fn principal_axis(mut a: [[f64; 3]; 3]) -> [f64; 3] {
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _ in 0..50 {
        let off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        if off <= 1e-30 * (a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2]) {
            break;
        }
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if a[p][q] == 0.0 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = theta.signum() / (theta.abs() + libm::sqrt(theta * theta + 1.0));
            let t = if theta == 0.0 { 1.0 } else { t };
            let cs = 1.0 / libm::sqrt(t * t + 1.0);
            let sn = t * cs;
            for k in 0..3 {
                let (akp, akq) = (a[k][p], a[k][q]);
                a[k][p] = cs * akp - sn * akq;
                a[k][q] = sn * akp + cs * akq;
            }
            for k in 0..3 {
                let (apk, aqk) = (a[p][k], a[q][k]);
                a[p][k] = cs * apk - sn * aqk;
                a[q][k] = sn * apk + cs * aqk;
            }
            for row in &mut v {
                let (vp, vq) = (row[p], row[q]);
                row[p] = cs * vp - sn * vq;
                row[q] = sn * vp + cs * vq;
            }
        }
    }
    let k = (0..3)
        .max_by(|&i, &j| a[i][i].total_cmp(&a[j][j]).then(j.cmp(&i)))
        .expect("three eigenvalues");
    [v[0][k], v[1][k], v[2][k]]
}

/// A division volume drawn for a new cell: the fixed one, or one of the empirical
/// volumes uniformly at random.
pub(crate) fn draw_division_volume(p: &crate::kinetics::Proliferation, rng: &mut SimRng) -> f64 {
    if p.division_volumes.is_empty() {
        p.division_volume
    } else {
        p.division_volumes[uniform_below(rng, p.division_volumes.len() as u32) as usize]
    }
}

/// A division volume for a cell that already has volume `above`: one of the empirical
/// volumes larger than it, uniformly at random (the largest if none is), or the fixed one.
pub(crate) fn draw_division_volume_above(
    p: &crate::kinetics::Proliferation,
    above: f64,
    rng: &mut SimRng,
) -> f64 {
    let larger = p.division_volumes.iter().filter(|&&v| v > above).count();
    if p.division_volumes.is_empty() || larger == p.division_volumes.len() {
        return draw_division_volume(p, rng);
    }
    if larger == 0 {
        return p.division_volumes.iter().copied().fold(f64::MIN, f64::max);
    }
    let k = uniform_below(rng, larger as u32) as usize;
    p.division_volumes
        .iter()
        .copied()
        .filter(|&v| v > above)
        .nth(k)
        .expect("k < larger")
}

/// Grows the target volume of every live cell of the proliferating types, then divides,
/// in id order, every such cell whose volume has reached its division volume. Both halves
/// keep the mother's type and take half her target volume; each draws a new division
/// volume.
fn proliferate(
    p: &crate::kinetics::Proliferation,
    world: &mut World,
    editor: &mut CellEditor<'_>,
    rng: &mut SimRng,
) {
    let n = editor.cells().len();
    let mut dividing = Vec::new();
    for id in (1..n as u32).map(CellId::new) {
        let cells = editor.cells();
        let area = cells.area(id);
        if area == 0 || !p.types[cells.cell_type(id).index()] {
            continue;
        }
        world.volume_target[id.index()] += p.volume_rate;
        if area as f64 >= world.division_volume[id.index()] {
            dividing.push(id);
        }
    }
    if dividing.is_empty() {
        return;
    }
    let sites = sites_of(editor.lattice(), n, &dividing);
    for (k, &parent) in dividing.iter().enumerate() {
        let Some(half) = cut(
            p.method,
            world.boundary,
            editor.lattice(),
            parent,
            &sites[k],
            rng,
        ) else {
            continue;
        };
        let t = editor.cells().cell_type(parent);
        let child = editor.add_cell(t, world.target_areas[t.index()]);
        for &s in &half {
            editor.move_site(s, child);
        }
        let target = world.volume_target[parent.index()] / 2.0;
        world.volume_target[parent.index()] = target;
        world.volume_target.push(target);
        if !world.surface_target.is_empty() {
            world.surface_target.push(world.surface_base[t.index()]);
        }
        if !world.links.is_empty() {
            world.links.push(Vec::new());
        }
        world.growth.push(0.0);
        world.division_volume[parent.index()] = draw_division_volume(p, rng);
        let v = draw_division_volume(p, rng);
        world.division_volume.push(v);
        world.divisions += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn principal_axis_finds_the_long_axis() {
        // Points along (1, 2, 2)/3 with a little spread.
        let dir = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
        let mut m = [[0.0; 3]; 3];
        for k in -10..=10 {
            for (e, w) in [([0.0, 0.0, 0.0], 1.0), ([1.0, 0.0, -0.5], 0.1)] {
                let p: [f64; 3] = std::array::from_fn(|i| k as f64 * dir[i] + w * e[i]);
                for i in 0..3 {
                    for j in 0..3 {
                        m[i][j] += p[i] * p[j];
                    }
                }
            }
        }
        let a = principal_axis(m);
        let dot: f64 = (0..3).map(|i| a[i] * dir[i]).sum();
        assert!(dot.abs() > 0.999, "{a:?}");
        // A diagonal matrix: the axis of the largest entry.
        let a = principal_axis([[1.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 2.0]]);
        assert_eq!(a, [0.0, 1.0, 0.0]);
    }
}
