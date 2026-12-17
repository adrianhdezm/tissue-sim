//! The parts of the chemotaxis model of Vroomans, Marée, de Boer & Beltman (2012, *PLoS
//! Comput. Biol.* 8, e1002763): loss and recovery of chemotactic sensitivity, and cell
//! turnover (cells leave at one side of the tissue and enter in a region). The
//! configuration is in [`crate::motility`]; the rules are listed in
//! `docs/mathematical-model.md` §18.

use crate::cell::{CellId, CellType};
use crate::monte_carlo::{SimRng, uniform_below};

use super::World;
use super::motility::Grid;
use super::steppables::CellEditor;

// ------------------------------------------------------------------ sensitivity

/// Sensitivity of a cell.
pub(crate) const SENSITIVE: u8 = 0;
/// Sensitive, counting down to desensitization (gradient mechanism).
pub(crate) const COUNTING: u8 = 1;
/// Insensitive until its recovery time.
pub(crate) const INSENSITIVE: u8 = 2;

/// Chemotactic sensitivity per cell (by id): configuration and state.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Sensitivity {
    /// Types that can lose sensitivity.
    pub types: [bool; CellType::MAX],
    /// The field and threshold of the gradient mechanism (`None`: contact mechanism).
    pub gradient: Option<(usize, f64)>,
    pub recovery: u64,
    pub desensitization: u64,
    /// State per cell: [`SENSITIVE`], [`COUNTING`] or [`INSENSITIVE`].
    pub state: Vec<u8>,
    /// Step at which the current countdown or recovery ends.
    pub until: Vec<u64>,
}

impl Sensitivity {
    fn fit(&mut self, n: usize) {
        if self.state.len() < n {
            self.state.resize(n, SENSITIVE);
            self.until.resize(n, 0);
        }
    }

    /// Whether cell `id` responds to the rows marked `sensitive_only`.
    #[inline]
    pub fn is_sensitive(&self, id: CellId) -> bool {
        self.state.get(id.index()).is_none_or(|&s| s != INSENSITIVE)
    }

    /// One MCS (`steps` = MCS done, this one included): recovery first, then the
    /// mechanism. Contact: a sensitive cell touching a cell of a `by` type becomes
    /// insensitive until `steps + recovery`. Gradient: a sensitive cell whose centre site
    /// has a value above the threshold starts counting down; at the end of the countdown
    /// it becomes insensitive until `recovery` MCS later.
    pub fn step(
        &mut self,
        steps: u64,
        world_fields: &[super::fields::Field],
        editor: &CellEditor<'_>,
    ) {
        let cells = editor.cells();
        self.fit(cells.len());
        for id in cells.ids() {
            if !self.types[cells.cell_type(id).index()] || cells.area(id) == 0 {
                continue;
            }
            let i = id.index();
            if self.state[i] == INSENSITIVE && steps >= self.until[i] {
                self.state[i] = SENSITIVE;
            }
            match self.gradient {
                None => {
                    let touching = editor.sensing().is_some_and(|k| k.get(id) > 0);
                    if self.state[i] == SENSITIVE && touching {
                        self.state[i] = INSENSITIVE;
                        self.until[i] = steps + self.recovery;
                    }
                }
                Some((field, threshold)) => {
                    if self.state[i] == COUNTING && steps >= self.until[i] {
                        self.state[i] = INSENSITIVE;
                        self.until[i] = steps + self.recovery;
                    } else if self.state[i] == SENSITIVE
                        && let Some(site) = editor.nearest_site(id)
                        && world_fields[field].values[site] > threshold
                    {
                        self.state[i] = COUNTING;
                        self.until[i] = steps + self.desensitization;
                        if self.desensitization == 0 {
                            self.state[i] = INSENSITIVE;
                            self.until[i] = steps + self.recovery;
                        }
                    }
                }
            }
        }
    }

    pub fn write(&self, w: &mut crate::checkpoint::Writer) {
        w.u64(self.state.len() as u64);
        for i in 0..self.state.len() {
            w.u8(self.state[i]);
            w.u64(self.until[i]);
        }
    }

    pub fn read(&mut self, r: &mut crate::checkpoint::Reader<'_>) -> crate::error::Result<()> {
        let n = r.len(u32::MAX as usize)?;
        self.state = Vec::with_capacity(n);
        self.until = Vec::with_capacity(n);
        for _ in 0..n {
            self.state.push(r.u8()?);
            self.until.push(r.u64()?);
        }
        Ok(())
    }

    pub fn hash_into(&self, write: &mut impl FnMut(&[u8])) {
        write(&self.state);
        for u in &self.until {
            write(&u.to_le_bytes());
        }
    }
}

// ------------------------------------------------------------------ turnover

/// Cells leaving at one side and entering in a region.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Turnover {
    pub grid: Grid,
    pub types: [bool; CellType::MAX],
    /// Exit axis and layer coordinate.
    pub exit_axis: usize,
    pub exit_layer: u32,
    pub min: [u32; 3],
    pub max: [u32; 3],
    pub size: u32,
    pub into: [bool; CellType::MAX],
    pub attempts: u32,
    pub three_d: bool,
    /// Cells shrinking towards their exit, in the order they touched the exit side.
    pub leaving: Vec<u32>,
    /// Cells that have left and still await their replacement, by type, in order.
    pub pending: Vec<CellType>,
    pub entered: u64,
    pub exited: u64,
}

impl Turnover {
    /// One MCS: cells that have shrunk away leave, cells touching the exit side start
    /// leaving, and the cells that left are replaced.
    pub fn step(world: &mut World, editor: &mut CellEditor<'_>, rng: &mut SimRng) {
        let Some(mut turnover) = world.turnover.take() else {
            return;
        };
        let t = &mut turnover;
        // 1. Cells with no site left have exited.
        let cells = editor.cells();
        let mut k = 0;
        while k < t.leaving.len() {
            let id = CellId::new(t.leaving[k]);
            if cells.area(id) == 0 {
                t.leaving.remove(k);
                t.exited += 1;
                t.pending.push(cells.cell_type(id));
            } else {
                k += 1;
            }
        }
        // 2. Cells touching the exit layer start to leave (in site order).
        let lattice = editor.lattice();
        let mut touching: Vec<u32> = Vec::new();
        let dims = [lattice.width(), lattice.height(), lattice.depth()];
        let (w, h) = (dims[0] as usize, dims[1] as usize);
        let layer = t.exit_layer as usize;
        let mut visit = |s: usize| {
            let id = lattice.get(s);
            if !id.is_medium()
                && t.types[cells.cell_type(id).index()]
                && cells.target_area(id) > 0
                && !touching.contains(&id.get())
            {
                touching.push(id.get());
            }
        };
        match t.exit_axis {
            0 => {
                for z in 0..dims[2] as usize {
                    for y in 0..h {
                        visit((z * h + y) * w + layer);
                    }
                }
            }
            1 => {
                for z in 0..dims[2] as usize {
                    for x in 0..w {
                        visit((z * h + layer) * w + x);
                    }
                }
            }
            _ => {
                for y in 0..h {
                    for x in 0..w {
                        visit((layer * h + y) * w + x);
                    }
                }
            }
        }
        for id in touching {
            editor.set_target_area(CellId::new(id), 0);
            t.leaving.push(id);
        }
        // 3. Replacements.
        let mut placed: Vec<CellId> = Vec::new();
        while let Some(&ty) = t.pending.first() {
            let Some(sites) = t.find_place(editor, rng) else {
                break;
            };
            t.pending.remove(0);
            let target = world.target_areas[ty.index()];
            let id = editor.add_cell(ty, target);
            for s in sites {
                editor.move_site(s, id);
            }
            t.entered += 1;
            placed.push(id);
        }
        for id in placed {
            world.growth.push(0.0);
            if !world.volume_target.is_empty() {
                world.volume_target.push(0.0);
            }
            if !world.surface_target.is_empty() {
                world.surface_target.push(0.0);
            }
            let ty = editor.cells().cell_type(id);
            world.reset_targets_of(id, ty);
            if !world.links.is_empty() {
                world.links.push(Vec::new());
            }
            if let Some(p) = &mut world.polarity {
                p.start(id, editor, rng);
            }
            if let Some(s) = &mut world.sensitivity {
                let n = editor.cells().len();
                s.fit(n);
                s.state[id.index()] = SENSITIVE;
                s.until[id.index()] = 0;
            }
        }
        world.turnover = Some(turnover);
    }

    /// The sites of a cube at a random position of the entry region that a new cell may
    /// take: medium or sites of cells of the `into` types that are not leaving, each of
    /// which keeps at least one site. `None` after `attempts` failures.
    fn find_place(&self, editor: &CellEditor<'_>, rng: &mut SimRng) -> Option<Vec<usize>> {
        let (lattice, cells) = (editor.lattice(), editor.cells());
        let axes = if self.three_d { 3 } else { 2 };
        let n = self.size as i64;
        let mut sites = Vec::with_capacity((n * n * if self.three_d { n } else { 1 }) as usize);
        let mut taken: Vec<(CellId, u32)> = Vec::new();
        'attempt: for _ in 0..self.attempts {
            let corner: [i64; 3] = std::array::from_fn(|a| {
                if a >= axes {
                    0
                } else {
                    let span = self.max[a] - self.min[a] - self.size + 1;
                    (self.min[a] + uniform_below(rng, span)) as i64
                }
            });
            sites.clear();
            taken.clear();
            let nz = if self.three_d { n } else { 1 };
            for dz in 0..nz {
                for dy in 0..n {
                    for dx in 0..n {
                        let s = self
                            .grid
                            .site([corner[0] + dx, corner[1] + dy, corner[2] + dz])?;
                        let id = lattice.get(s);
                        if !id.is_medium() {
                            if !self.into[cells.cell_type(id).index()] || cells.target_area(id) == 0
                            {
                                continue 'attempt;
                            }
                            match taken.iter_mut().find(|(c, _)| *c == id) {
                                Some((_, k)) => *k += 1,
                                None => taken.push((id, 1)),
                            }
                        }
                        sites.push(s);
                    }
                }
            }
            if taken.iter().all(|&(id, k)| cells.area(id) > k) {
                return Some(sites.clone());
            }
        }
        None
    }

    pub fn write(&self, w: &mut crate::checkpoint::Writer) {
        w.u64(self.entered);
        w.u64(self.exited);
        w.u64(self.leaving.len() as u64);
        for &id in &self.leaving {
            w.u32(id);
        }
        w.u64(self.pending.len() as u64);
        for t in &self.pending {
            w.u8(t.code());
        }
    }

    pub fn read(&mut self, r: &mut crate::checkpoint::Reader<'_>) -> crate::error::Result<()> {
        self.entered = r.u64()?;
        self.exited = r.u64()?;
        let n = r.len(u32::MAX as usize)?;
        self.leaving = (0..n)
            .map(|_| r.u32())
            .collect::<crate::error::Result<_>>()?;
        let n = r.len(u32::MAX as usize)?;
        self.pending = (0..n)
            .map(|_| r.u8().map(CellType::new))
            .collect::<crate::error::Result<_>>()?;
        Ok(())
    }

    pub fn hash_into(&self, write: &mut impl FnMut(&[u8])) {
        write(&self.entered.to_le_bytes());
        write(&self.exited.to_le_bytes());
        for id in &self.leaving {
            write(&id.to_le_bytes());
        }
        for t in &self.pending {
            write(&[t.code()]);
        }
    }
}
