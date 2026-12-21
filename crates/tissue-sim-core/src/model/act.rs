//! The Act model of Niculescu, Textor & de Boer (2015, *PLoS Comput. Biol.* **11**,
//! e1004280) and the local connectivity constraint of Merks et al. (2006).
//!
//! *Activity.* Every site carries an activity value. A site that a copy gives to a cell
//! of an Act type takes that type's Max_Act; a site given to the medium or to a cell of
//! another type takes 0. At the end of every MCS every value above 0 falls by one.
//!
//! *Energy.* A copy from site u (cell σ_u) into site v (cell σ_v) adds
//!
//!   ΔH_Act = −(λ_Act / Max_Act) · (GM(u) − GM(v)),
//!
//! with GM(x) the geometric mean of the activities of x and of the sites of x's bond
//! neighbourhood that belong to x's cell (the 3 × 3 Moore box of the paper's Fig. 1,
//! the site itself included), 0 for the medium. λ_Act and Max_Act are those of σ_u's
//! type when it is an Act type, else those of σ_v's type; a copy between two cells
//! that are not of an Act type adds nothing. The rule is not the gradient of a
//! potential and has no share in the full H.
//!
//! *Connectivity.* A copy that takes a site from a cell of a listed type is refused (or,
//! with a penalty, pays it) when removing the site could split the cell. In 2D: the
//! cell's sites among the eight neighbours of the site, walked round in a ring, form more
//! than one run (Merks et al. 2006). In 3D, its analogue: the cell's sites among the 26
//! neighbours of the site, joined through shared faces, form more than one piece. As in the
//! Tissue Simulation Toolkit, the check is not enforced where the neighbours hold no
//! medium and only one other cell. The exact 3D check instead searches the cell where the
//! box objects, and refuses only copies that split it.

use crate::cell::{CellId, CellType, Cells};
use crate::lattice::{Geometry, Lattice};
use crate::monte_carlo::State;
use crate::neighborhood::BoundaryCondition;
use crate::neighborhood::{NO_NEIGHBOR, Neighbors};

use super::watchers::CellWatcher;

/// The activity of every site.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct ActivityTracker {
    /// Activity per site.
    pub activity: Vec<u16>,
    /// Max_Act per type (0: not an Act type).
    pub max: [u16; CellType::MAX],
}

impl ActivityTracker {
    pub fn new(max: [u16; CellType::MAX]) -> Self {
        Self {
            activity: Vec::new(),
            max,
        }
    }

    /// One MCS has passed: every positive value falls by one.
    pub fn decay(&mut self) {
        for a in &mut self.activity {
            *a = a.saturating_sub(1);
        }
    }

    /// GM of `site`, a site of `id`, over its bond neighbourhood `around`.
    #[inline]
    pub fn geometric_mean(
        &self,
        lattice: &Lattice,
        site: usize,
        around: &[u32],
        id: CellId,
    ) -> f64 {
        if id.is_medium() {
            return 0.0;
        }
        let a0 = self.activity[site];
        if a0 == 0 {
            return 0.0;
        }
        let sites = lattice.sites();
        let mut product = a0 as f64;
        let mut n = 1u32;
        for &k in around {
            if k == NO_NEIGHBOR || sites[k as usize] != id {
                continue;
            }
            let a = self.activity[k as usize];
            if a == 0 {
                return 0.0;
            }
            product *= a as f64;
            n += 1;
        }
        if n == 1 {
            product
        } else {
            product.powf(1.0 / n as f64)
        }
    }
}

impl CellWatcher for ActivityTracker {
    #[inline]
    fn on_copy(
        &mut self,
        _lattice: &Lattice,
        cells: &Cells,
        site: usize,
        _around: &[u32],
        _old: CellId,
        new: CellId,
    ) {
        self.activity[site] = if new.is_medium() {
            0
        } else {
            self.max[cells.cell_type(new).index()]
        };
    }

    fn on_add_cell(&mut self) {}

    /// Keeps the history it cannot recompute, but clears every site that no Act cell
    /// holds and caps the others at their type's maximum.
    fn rebuild(&mut self, lattice: &Lattice, cells: &Cells, _neighbors: &Neighbors) {
        self.activity.resize(lattice.len(), 0);
        for (a, id) in self.activity.iter_mut().zip(lattice.sites()) {
            let max = if id.is_medium() {
                0
            } else {
                self.max[cells.cell_type(*id).index()]
            };
            *a = (*a).min(max);
        }
    }
}

/// λ_Act / Max_Act per type, resolved.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Act {
    /// λ_Act / Max_Act per type (0: not an Act type).
    pub scale: [f64; CellType::MAX],
}

impl Act {
    /// ΔH_Act of copying `new` from `source` into `site` (currently `old`).
    #[inline]
    pub fn delta(
        &self,
        state: &State,
        site: usize,
        source: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) -> f64 {
        let cells = &state.cells;
        let scale_of = |id: CellId| {
            if id.is_medium() {
                0.0
            } else {
                self.scale[cells.cell_type(id).index()]
            }
        };
        let scale = match scale_of(new) {
            s if s > 0.0 => s,
            _ => scale_of(old),
        };
        if scale == 0.0 {
            return 0.0;
        }
        let Some(tracker) = &state.trackers.activity else {
            return 0.0;
        };
        let lattice = &state.lattice;
        let mut buf = [0; crate::neighborhood::MAX_NEIGHBORS];
        let gm_source = if new.is_medium() {
            0.0
        } else {
            let around_source = state.neighbors.of(source, &mut buf);
            tracker.geometric_mean(lattice, source, around_source, new)
        };
        let gm_site = tracker.geometric_mean(lattice, site, around, old);
        -scale * (gm_source - gm_site)
    }
}

/// The local connectivity check of a site's loss: in 2D a ring walk over the eight
/// Moore neighbours, in 3D a face-connectivity test inside the 3 × 3 × 3 box.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Connectivity {
    /// The constrained types.
    pub types: [bool; CellType::MAX],
    /// How the neighbourhood of a site is read.
    pub local: Local,
    /// No exemption: the check applies wherever the losing cell meets.
    pub strict: bool,
    /// 3D: refuse only the copies that really split the cell. Where the check of the box
    /// objects, the cell is searched for a way round the site. No exemption.
    pub exact: bool,
    /// 3D: the test of Durand & Guesnet (2016) as modified by Belousov et al. (2024):
    /// only the cell's face neighbours of the site must stay joined inside the box, and
    /// a site whose four face neighbours in the cell form a ring in one plane is kept
    /// (its loss would open a tunnel). No exemption.
    pub faces: bool,
}

/// The neighbourhood of a connectivity check.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Local {
    /// 2D: bond indices of the ring (NW, N, NE, E, SE, S, SW, W).
    Ring([u8; 8]),
    /// 3D: the 26 neighbours of the box, found from the coordinates (the bond list need
    /// not hold them all).
    Box(Geometry),
}

/// The 26 offsets of the 3 × 3 × 3 box around a site, in lexicographic order of
/// (dz, dy, dx).
const BOX: [[i32; 3]; 26] = {
    let mut out = [[0; 3]; 26];
    let mut n = 0;
    let mut i = 0;
    while i < 27 {
        let o = [i % 3 - 1, (i / 3) % 3 - 1, i / 9 - 1];
        if !(o[0] == 0 && o[1] == 0 && o[2] == 0) {
            out[n] = o;
            n += 1;
        }
        i += 1;
    }
    out
};

/// For each position of [`BOX`], the positions of the box that share a face with it
/// (the centre excluded).
const BOX_ADJACENT: [u32; 26] = {
    let mut out = [0u32; 26];
    let mut i = 0;
    while i < 26 {
        let mut j = 0;
        while j < 26 {
            let (a, b) = (BOX[i], BOX[j]);
            let d = (a[0] - b[0]).abs() + (a[1] - b[1]).abs() + (a[2] - b[2]).abs();
            if d == 1 {
                out[i] |= 1 << j;
            }
            j += 1;
        }
        i += 1;
    }
    out
};

/// The positions of [`BOX`] that share a face with the centre.
const BOX_FACES: u32 = {
    let mut out = 0u32;
    let mut i = 0;
    while i < 26 {
        let o = BOX[i];
        if o[0].abs() + o[1].abs() + o[2].abs() == 1 {
            out |= 1 << i;
        }
        i += 1;
    }
    out
};

/// The face-connected piece of `inside` that holds the lowest bit of `from`.
#[inline]
fn box_piece(inside: u32, from: u32) -> u32 {
    let mut piece = from & from.wrapping_neg();
    let mut frontier = piece;
    while frontier != 0 {
        let mut next = 0;
        let mut f = frontier;
        while f != 0 {
            let b = f.trailing_zeros();
            f &= f - 1;
            next |= BOX_ADJACENT[b as usize];
        }
        frontier = next & inside & !piece;
        piece |= frontier;
    }
    piece
}

/// The test of Durand & Guesnet (2016) with the change of Belousov et al. (2024, SM
/// Fig. S3h) on the bits `inside` of the box: the cell's face neighbours of the centre
/// must lie in one face-connected piece of the cell's sites in the box, and four face
/// neighbours that form a ring in one plane always refuse.
#[inline]
fn faces_joined(inside: u32) -> bool {
    let need = inside & BOX_FACES;
    match need.count_ones() {
        0 | 1 => true,
        4 => {
            // A ring in one plane misses exactly one opposite pair of faces; any other
            // four miss two faces that are not opposite.
            let missing = BOX_FACES & !need;
            let a = missing.trailing_zeros() as usize;
            let b = (31 - missing.leading_zeros()) as usize;
            let (oa, ob) = (BOX[a], BOX[b]);
            let opposite = oa[0] == -ob[0] && oa[1] == -ob[1] && oa[2] == -ob[2];
            !opposite && box_piece(inside, need) & need == need
        }
        _ => box_piece(inside, need) & need == need,
    }
}

/// Whether the bits of `inside` (positions of [`BOX`]) form at most one face-connected
/// piece.
#[inline]
fn box_connected(inside: u32) -> bool {
    if inside.count_ones() <= 1 {
        return true;
    }
    let mut piece = inside & inside.wrapping_neg();
    let mut frontier = piece;
    while frontier != 0 {
        let mut next = 0;
        let mut f = frontier;
        while f != 0 {
            let b = f.trailing_zeros();
            f &= f - 1;
            next |= BOX_ADJACENT[b as usize];
        }
        frontier = next & inside & !piece;
        piece |= frontier;
    }
    piece == inside
}

/// The site indices of [`BOX`] around `site` ([`NO_NEIGHBOR`] beyond a non-periodic edge).
#[inline]
fn box_sites(geometry: &Geometry, site: usize) -> [u32; 26] {
    let mut index = [NO_NEIGHBOR; 26];
    let (x, y, z) = geometry.coords3(site);
    let at = [x as i64, y as i64, z as i64];
    let dims = geometry.dims();
    'offsets: for (k, o) in BOX.iter().enumerate() {
        let mut c = [0u32; 3];
        for a in 0..3 {
            let n = dims[a] as i64;
            let mut v = at[a] + o[a] as i64;
            if v < 0 || v >= n {
                if geometry.boundaries.axis(a) == BoundaryCondition::NonPeriodic {
                    continue 'offsets;
                }
                v = v.rem_euclid(n);
            }
            c[a] = v as u32;
        }
        index[k] = geometry.index(c[0], c[1], c[2]) as u32;
    }
    index
}

impl Connectivity {
    /// The check of a 2D bond list (the bond neighbourhood must hold the 8 Moore
    /// offsets) or of a 3D geometry.
    pub fn new(types: [bool; CellType::MAX], geometry: Geometry, bonds: &[[i32; 3]]) -> Self {
        if geometry.dim() == 3 {
            return Self {
                types,
                local: Local::Box(geometry),
                strict: false,
                exact: false,
                faces: false,
            };
        }
        let order = [
            [-1, -1],
            [0, -1],
            [1, -1],
            [1, 0],
            [1, 1],
            [0, 1],
            [-1, 1],
            [-1, 0],
        ];
        let ring = order.map(|[dx, dy]| {
            bonds
                .iter()
                .position(|o| *o == [dx, dy, 0])
                .expect("the Moore offsets are bonds") as u8
        });
        Self {
            types,
            local: Local::Ring(ring),
            strict: false,
            exact: false,
            faces: false,
        }
    }

    /// Whether `old` may lose `site`.
    #[inline]
    pub fn allows(&self, state: &State, site: usize, old: CellId) -> bool {
        if old.is_medium() || !self.types[state.cells.cell_type(old).index()] {
            return true;
        }
        match &self.local {
            Local::Ring(ring) => self.allows_ring(ring, state, site, old),
            Local::Box(geometry) => self.allows_box(geometry, state, site, old),
        }
    }

    fn allows_ring(&self, ring: &[u8; 8], state: &State, site: usize, old: CellId) -> bool {
        let mut buf = [0; crate::neighborhood::MAX_NEIGHBORS];
        let around = state.neighbors.of(site, &mut buf);
        let sites = state.lattice.sites();
        let inside = |k: u8| {
            let n = around[k as usize];
            n != NO_NEIGHBOR && sites[n as usize] == old
        };
        let mut changes = 0;
        let mut previous = inside(ring[7]);
        for &k in ring {
            let now = inside(k);
            changes += (now != previous) as u32;
            previous = now;
        }
        if changes <= 2 {
            return true;
        }
        // Merks's exemption, as in the Tissue Simulation Toolkit: the check is not
        // enforced where only `old` and one other cell meet, without medium.
        let neighbours = ring.iter().map(|&k| around[k as usize]);
        !self.strict && Self::exempt(sites, neighbours)
    }

    fn allows_box(&self, geometry: &Geometry, state: &State, site: usize, old: CellId) -> bool {
        let sites = state.lattice.sites();
        let index = box_sites(geometry, site);
        let mut inside = 0u32;
        for (k, &i) in index.iter().enumerate() {
            if i != NO_NEIGHBOR && sites[i as usize] == old {
                inside |= 1 << k;
            }
        }
        if self.faces {
            return faces_joined(inside);
        }
        if box_connected(inside) {
            return true;
        }
        if self.exact {
            return Self::joined_without(geometry, state, site, old, inside, &index);
        }
        !self.strict && Self::exempt(sites, index.into_iter())
    }

    /// Whether the sites of `old` around `site` (the bits `inside` of the box, with site
    /// indices `index`) are joined to each other through sites of `old` other than `site`,
    /// by steps to any of the 26 neighbours: the loss of `site` then leaves a connected
    /// cell connected. Searches the cell from one of them until all are found.
    fn joined_without(
        geometry: &Geometry,
        state: &State,
        site: usize,
        old: CellId,
        inside: u32,
        index: &[u32; 26],
    ) -> bool {
        let sites = state.lattice.sites();
        let mut wanted: Vec<u32> = (0..26)
            .filter(|k| inside >> k & 1 == 1)
            .map(|k| index[k])
            .collect();
        let first = wanted.pop().expect("at least two sites");
        // The sites seen, in an open-addressing table at most half full.
        let size = (2 * state.cells.area(old) as usize + 2).next_power_of_two();
        let mut seen = vec![NO_NEIGHBOR; size];
        let mut insert = |s: u32| -> bool {
            let mut k = s.wrapping_mul(0x9E37_79B1) as usize & (size - 1);
            while seen[k] != NO_NEIGHBOR {
                if seen[k] == s {
                    return false;
                }
                k = (k + 1) & (size - 1);
            }
            seen[k] = s;
            true
        };
        insert(site as u32);
        insert(first);
        let mut queue = vec![first];
        let mut next = 0;
        while next < queue.len() {
            let around = box_sites(geometry, queue[next] as usize);
            next += 1;
            for s in around {
                if s == NO_NEIGHBOR || sites[s as usize] != old || !insert(s) {
                    continue;
                }
                if let Some(k) = wanted.iter().position(|&w| w == s) {
                    wanted.swap_remove(k);
                    if wanted.is_empty() {
                        return true;
                    }
                }
                queue.push(s);
            }
        }
        false
    }

    /// Merks's exemption, as in the Tissue Simulation Toolkit: no medium among the
    /// neighbours, and at most two cells (the losing one and one more).
    fn exempt(sites: &[CellId], neighbours: impl Iterator<Item = u32>) -> bool {
        let mut ids = [CellId::MEDIUM; 2];
        let mut distinct = 0;
        for n in neighbours {
            if n == NO_NEIGHBOR {
                continue;
            }
            let id = sites[n as usize];
            if id.is_medium() {
                return false;
            }
            if !ids[..distinct].contains(&id) {
                if distinct == 2 {
                    return false;
                }
                ids[distinct] = id;
                distinct += 1;
            }
        }
        true
    }

    /// The energy a copy pays for taking `site` from `old` where [`Self::allows`] would
    /// refuse it (`penalty`), or 0.
    #[inline]
    pub fn delta(&self, state: &State, site: usize, old: CellId, penalty: f64) -> f64 {
        if self.allows(state, site, old) {
            0.0
        } else {
            penalty
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Project, Simulation};

    /// Two Act types on a 12 × 12 periodic lattice, each with one cell.
    fn sim(extra: &str) -> Simulation {
        let yaml = format!(
            r#"
version: 1
name: act-test
simulation:
  width: 12
  height: 12
  neighbor_order: 2
  seed: 1
  cell_types: [a, b]
  temperature: 20.0
  lambda_area: 50.0
  target_cell_areas: {{a: 20, b: 20}}
  adhesion_matrix:
    - [0.0, 20.0, 20.0]
    - [20.0, 100.0, 100.0]
    - [20.0, 100.0, 100.0]
  attempts_per_site_per_mcs: 1
  initialization:
    scatter:
      cells:
        - {{type: a, count: 1, size: 3, placement: grid}}
        - {{type: b, count: 1, size: 1}}
  act:
    - {{type: a, lambda: 200.0, max: 20}}
    - {{type: b, lambda: 100.0, max: 40}}
{extra}
protocol:
  simulation_mcs: 1000
  snapshot_mcs: [0]
"#
        );
        Simulation::new(Project::from_yaml(&yaml).unwrap().simulation).unwrap()
    }

    /// Paints the lattice: every site medium except the listed (x, y, cell) triples.
    fn paint(s: &mut Simulation, sites: &[(u32, u32, u32)]) {
        let n = s.state().lattice.len();
        for i in 0..n {
            s.state_mut().apply_copy_tracked(i, CellId::MEDIUM);
        }
        for &(x, y, c) in sites {
            let i = s.state().lattice.index(x, y);
            s.state_mut().apply_copy_tracked(i, CellId::new(c));
        }
    }

    fn set(s: &mut Simulation, x: u32, y: u32, a: u16) {
        let i = s.state().lattice.index(x, y);
        s.state_mut().trackers.activity.as_mut().unwrap().activity[i] = a;
    }

    /// The copy of the paper's Fig. 1A: u (magenta, cell 1) at (1, 2) with its cell's
    /// sites (0, 2), (0, 3), (1, 3), (2, 3); v (cyan, cell 2) at (2, 1) with its cell's
    /// sites (2, 0), (3, 0), (3, 1).
    #[test]
    fn delta_reproduces_figure_1() {
        let mut s = sim("");
        let magenta = [(0, 2, 18), (1, 2, 20), (0, 3, 15), (1, 3, 17), (2, 3, 15)];
        let cyan = [(2, 0, 19), (3, 0, 11), (2, 1, 17), (3, 1, 16)];
        let mut sites: Vec<(u32, u32, u32)> =
            magenta.iter().map(|&(x, y, _)| (x + 4, y + 4, 1)).collect();
        sites.extend(cyan.iter().map(|&(x, y, _)| (x + 4, y + 4, 2)));
        paint(&mut s, &sites);
        for &(x, y, a) in magenta.iter().chain(&cyan) {
            set(&mut s, x + 4, y + 4, a);
        }
        let st = s.state();
        let u = st.lattice.index(5, 6);
        let v = st.lattice.index(6, 5);
        let mut buf = [0; crate::neighborhood::MAX_NEIGHBORS];
        let around = st.neighbors.of(v, &mut buf).to_vec();
        let tracker = st.trackers.activity.as_ref().unwrap();
        let mut b2 = [0; crate::neighborhood::MAX_NEIGHBORS];
        let gm_u =
            tracker.geometric_mean(&st.lattice, u, st.neighbors.of(u, &mut b2), CellId::new(1));
        let gm_v = tracker.geometric_mean(&st.lattice, v, &around, CellId::new(2));
        let expect_u = (15.0f64 * 17.0 * 15.0 * 18.0 * 20.0).powf(0.2);
        let expect_v = (17.0f64 * 16.0 * 19.0 * 11.0).powf(0.25);
        assert!((gm_u - expect_u).abs() < 1e-12, "{gm_u} {expect_u}");
        assert!((gm_v - expect_v).abs() < 1e-12, "{gm_v} {expect_v}");
        // The paper prints 1.46 (1.455 exactly); λ/Max is the copying cell's (a: 200/20).
        assert!(((expect_u - expect_v) - 1.46).abs() < 0.02);
        let act = Act {
            scale: {
                let mut sc = [0.0; CellType::MAX];
                sc[1] = 10.0;
                sc[2] = 2.5;
                sc
            },
        };
        let d = act.delta(st, v, u, &around, CellId::new(2), CellId::new(1));
        assert!((d + 10.0 * (expect_u - expect_v)).abs() < 1e-9, "{d}");
        // The reverse copy, v into u, uses b's λ/Max.
        let around_u = st.neighbors.of(u, &mut b2).to_vec();
        let d = act.delta(st, u, v, &around_u, CellId::new(1), CellId::new(2));
        assert!((d + 2.5 * (expect_v - expect_u)).abs() < 1e-9, "{d}");
        // A retraction by the medium uses the cell's parameters and resists it.
        let m = st.lattice.index(4, 6);
        let d = act.delta(st, u, m, &around_u, CellId::new(1), CellId::MEDIUM);
        assert!((d - 10.0 * expect_u).abs() < 1e-9, "{d}");
    }

    #[test]
    fn a_zero_activity_in_the_neighbourhood_nullifies_the_mean() {
        let mut s = sim("");
        paint(&mut s, &[(5, 5, 1), (6, 5, 1)]);
        set(&mut s, 5, 5, 20);
        set(&mut s, 6, 5, 0);
        let st = s.state();
        let i = st.lattice.index(5, 5);
        let mut buf = [0; crate::neighborhood::MAX_NEIGHBORS];
        let t = st.trackers.activity.as_ref().unwrap();
        assert_eq!(
            t.geometric_mean(&st.lattice, i, st.neighbors.of(i, &mut buf), CellId::new(1)),
            0.0
        );
    }

    #[test]
    fn new_sites_take_max_and_decay_by_one_per_mcs() {
        let mut s = sim("");
        s.run(5);
        s.verify_invariants().unwrap();
        let act = s.activity().unwrap().to_vec();
        let lattice = &s.state().lattice;
        for (i, &a) in act.iter().enumerate() {
            let id = lattice.get(i);
            let max = match id.get() {
                0 => 0,
                1 => 20,
                _ => 40,
            };
            assert!(a <= max, "site {i}: {a} > {max}");
        }
        assert!(act.iter().any(|&a| a > 0));
        let before = act.clone();
        // Decay alone.
        s.state_mut().trackers.activity.as_mut().unwrap().decay();
        let after = s.activity().unwrap();
        for (b, a) in before.iter().zip(after) {
            assert_eq!(*a, b.saturating_sub(1));
        }
    }

    #[test]
    fn act_survives_a_checkpoint() {
        let mut s = sim("");
        s.run(7);
        let bytes = s.checkpoint().unwrap();
        let mut r = Simulation::resume(&bytes).unwrap();
        assert_eq!(r.activity(), s.activity());
        s.run(5);
        r.run(5);
        assert_eq!(r.activity(), s.activity());
        assert_eq!(r.state().lattice.sites(), s.state().lattice.sites());
    }

    #[test]
    fn connectivity_refuses_a_bridge_site() {
        let mut s = sim("  connectivity: [a]");
        // A horizontal bar of three sites: the middle one is a bridge, the ends are not.
        paint(&mut s, &[(4, 5, 1), (5, 5, 1), (6, 5, 1)]);
        let st = s.state();
        let c = Connectivity::new(
            {
                let mut m = [false; CellType::MAX];
                m[1] = true;
                m
            },
            Geometry::new(12, 12, 1, BoundaryCondition::Periodic.into()),
            &crate::neighborhood::offsets(2, 2),
        );
        assert!(!c.allows(st, st.lattice.index(5, 5), CellId::new(1)));
        assert!(c.allows(st, st.lattice.index(4, 5), CellId::new(1)));
        assert!(c.allows(st, st.lattice.index(6, 5), CellId::new(1)));
        // Cell b is not constrained.
        assert!(c.allows(st, st.lattice.index(0, 0), CellId::new(2)));
    }

    #[test]
    fn connectivity_is_not_enforced_between_two_cells_alone() {
        let mut s = sim("  connectivity: [a]");
        // The bar of cell a between two rows of cell b: (5, 5) is a bridge, but only a
        // and b meet around it (the Tissue Simulation Toolkit's exemption).
        let mut sites = vec![(4, 5, 1), (5, 5, 1), (6, 5, 1)];
        for x in 3..8 {
            sites.push((x, 4, 2));
            sites.push((x, 6, 2));
        }
        paint(&mut s, &sites);
        let c = Connectivity::new(
            {
                let mut m = [false; CellType::MAX];
                m[1] = true;
                m
            },
            Geometry::new(12, 12, 1, BoundaryCondition::Periodic.into()),
            &crate::neighborhood::offsets(2, 2),
        );
        let site = s.state().lattice.index(5, 5);
        assert!(c.allows(s.state(), site, CellId::new(1)));
        assert_eq!(c.delta(s.state(), site, CellId::new(1), 1000.0), 0.0);
        let strict = Connectivity {
            strict: true,
            ..c.clone()
        };
        assert!(!strict.allows(s.state(), site, CellId::new(1)));
        // One medium neighbour, and the check applies: refused, or a penalty.
        let i = s.state().lattice.index(6, 4);
        s.state_mut().apply_copy_tracked(i, CellId::MEDIUM);
        assert!(!c.allows(s.state(), site, CellId::new(1)));
        assert_eq!(c.delta(s.state(), site, CellId::new(1), 1000.0), 1000.0);
    }

    #[test]
    fn connected_cells_stay_connected() {
        let mut s = sim("  connectivity: [a, b]");
        s.run(200);
        s.verify_invariants().unwrap();
        let st = s.state();
        // Every cell is one 8-connected piece.
        let (w, h) = (st.lattice.width() as i64, st.lattice.height() as i64);
        for id in [1u32, 2] {
            let sites: Vec<usize> = (0..st.lattice.len())
                .filter(|&i| st.lattice.get(i).get() == id)
                .collect();
            if sites.is_empty() {
                continue;
            }
            let mut seen = vec![false; st.lattice.len()];
            let mut stack = vec![sites[0]];
            seen[sites[0]] = true;
            let mut count = 0;
            while let Some(i) = stack.pop() {
                count += 1;
                let (x, y) = st.lattice.coords(i);
                for dy in -1..=1i64 {
                    for dx in -1..=1i64 {
                        let nx = (x as i64 + dx).rem_euclid(w) as u32;
                        let ny = (y as i64 + dy).rem_euclid(h) as u32;
                        let j = st.lattice.index(nx, ny);
                        if !seen[j] && st.lattice.get(j).get() == id {
                            seen[j] = true;
                            stack.push(j);
                        }
                    }
                }
            }
            assert_eq!(count, sites.len(), "cell {id} broke");
        }
    }
}

#[cfg(test)]
mod tests_3d {
    use super::*;
    use crate::{Project, Simulation};

    /// Two types on a 10 × 10 × 10 lattice (non-periodic along z), a few cells each.
    fn sim(extra: &str, temperature: f64) -> Simulation {
        sim_with(extra, temperature, 2)
    }

    fn sim_with(extra: &str, temperature: f64, proposal_order: u32) -> Simulation {
        Simulation::new(
            Project::from_yaml(&yaml(extra, temperature, proposal_order))
                .unwrap()
                .simulation,
        )
        .unwrap()
    }

    fn yaml(extra: &str, temperature: f64, proposal_order: u32) -> String {
        format!(
            r#"
version: 1
name: connectivity-3d-test
simulation:
  width: 10
  height: 10
  depth: 10
  boundary_condition: {{x: periodic, y: periodic, z: non_periodic}}
  neighbor_order: 2
  proposal_neighbor_order: {proposal_order}
  seed: 3
  cell_types: [a, b]
  temperature: {temperature}
  lambda_area: 2.0
  target_cell_areas: {{a: 40, b: 40}}
  adhesion_matrix:
    - [0.0, 10.0, 10.0]
    - [10.0, 4.0, 8.0]
    - [10.0, 8.0, 4.0]
  attempts_per_site_per_mcs: 1
  initialization:
    scatter:
      cells:
        - {{type: a, count: 4, size: 3}}
        - {{type: b, count: 4, size: 3}}
{extra}
protocol:
  simulation_mcs: 100
  snapshot_mcs: [0]
"#
        )
    }

    fn constrain_a(s: &Simulation) -> Connectivity {
        let mut m = [false; CellType::MAX];
        m[1] = true;
        let l = &s.state().lattice;
        let g = Geometry::new(
            l.width(),
            l.height(),
            l.depth(),
            crate::neighborhood::Boundaries {
                x: BoundaryCondition::Periodic,
                y: BoundaryCondition::Periodic,
                z: BoundaryCondition::NonPeriodic,
            },
        );
        Connectivity::new(m, g, &crate::neighborhood::offsets(3, 2))
    }

    /// Paints the lattice: every site medium except the listed (x, y, z, cell) sites.
    fn paint(s: &mut Simulation, sites: &[(u32, u32, u32, u32)]) {
        let n = s.state().lattice.len();
        for i in 0..n {
            s.state_mut().apply_copy_tracked(i, CellId::MEDIUM);
        }
        for &(x, y, z, c) in sites {
            let i = s.state().lattice.index3(x, y, z);
            s.state_mut().apply_copy_tracked(i, CellId::new(c));
        }
    }

    fn at(s: &Simulation, x: u32, y: u32, z: u32) -> usize {
        s.state().lattice.index3(x, y, z)
    }

    #[test]
    fn the_face_test_of_durand_and_guesnet() {
        let bit = |o: [i32; 3]| 1u32 << BOX.iter().position(|b| *b == o).unwrap();
        let bits = |os: &[[i32; 3]]| os.iter().fold(0, |m, &o| m | bit(o));
        assert_eq!(BOX_FACES.count_ones(), 6);
        // One face neighbour, or none: allowed (an isolated corner does not matter,
        // which the box check refuses).
        let lone = bits(&[[1, 0, 0], [-1, 1, 1]]);
        assert!(faces_joined(lone) && !box_connected(lone));
        // Two adjacent faces, joined through their edge site, or not.
        assert!(faces_joined(bits(&[[1, 0, 0], [0, 1, 0], [1, 1, 0]])));
        assert!(!faces_joined(bits(&[[1, 0, 0], [0, 1, 0]])));
        // Two opposite faces joined round the side.
        let round = bits(&[[1, 0, 0], [1, 1, 0], [0, 1, 0], [-1, 1, 0], [-1, 0, 0]]);
        assert!(faces_joined(round));
        // Four faces in a ring of the xy plane, edges filled: joined, but refused (Fig. S3h).
        let ring = bits(&[
            [1, 0, 0],
            [0, 1, 0],
            [-1, 0, 0],
            [0, -1, 0],
            [1, 1, 0],
            [-1, 1, 0],
            [1, -1, 0],
            [-1, -1, 0],
        ]);
        assert!(box_connected(ring) && !faces_joined(ring));
        // Four faces not in a ring, joined: allowed (Fig. S3g).
        let four = bits(&[
            [1, 0, 0],
            [-1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 1, 0],
            [-1, 1, 0],
            [0, 1, 1],
        ]);
        assert!(faces_joined(four));
    }

    #[test]
    fn the_box_tables_are_consistent() {
        for (i, adj) in BOX_ADJACENT.iter().enumerate() {
            assert_eq!(adj & (1 << i), 0);
            for (j, other) in BOX_ADJACENT.iter().enumerate() {
                assert_eq!(adj >> j & 1, other >> i & 1, "{i} {j}");
            }
        }
        // A face neighbour of the centre shares a face with 4 box sites (the centre is
        // not in the box), an edge neighbour with 4 (2 faces, 2 corners), a corner with 3.
        for (i, o) in BOX.iter().enumerate() {
            let expect = match o[0].abs() + o[1].abs() + o[2].abs() {
                1 => 4,
                2 => 4,
                _ => 3,
            };
            assert_eq!(BOX_ADJACENT[i].count_ones(), expect, "{o:?}");
        }
    }

    #[test]
    fn a_bar_bridge_is_refused_and_its_ends_are_not() {
        let mut s = sim("  connectivity: [a]", 10.0);
        paint(&mut s, &[(4, 5, 5, 1), (5, 5, 5, 1), (6, 5, 5, 1)]);
        let c = constrain_a(&s);
        let a = CellId::new(1);
        assert!(!c.allows(s.state(), at(&s, 5, 5, 5), a));
        assert!(c.allows(s.state(), at(&s, 4, 5, 5), a));
        assert!(c.allows(s.state(), at(&s, 6, 5, 5), a));
        // The same bar along z and along y.
        paint(&mut s, &[(5, 5, 4, 1), (5, 5, 5, 1), (5, 5, 6, 1)]);
        assert!(!c.allows(s.state(), at(&s, 5, 5, 5), a));
        paint(&mut s, &[(5, 4, 5, 1), (5, 5, 5, 1), (5, 6, 5, 1)]);
        assert!(!c.allows(s.state(), at(&s, 5, 5, 5), a));
        // A one-site cell may vanish.
        paint(&mut s, &[(5, 5, 5, 1)]);
        assert!(c.allows(s.state(), at(&s, 5, 5, 5), a));
    }

    #[test]
    fn a_corner_closes_the_loop_around_a_site() {
        let mut s = sim("  connectivity: [a]", 10.0);
        let a = CellId::new(1);
        // An L: (5,5,5) joins (6,5,5) and (5,6,5); without (6,6,5) it is a bridge.
        paint(&mut s, &[(5, 5, 5, 1), (6, 5, 5, 1), (5, 6, 5, 1)]);
        let c = constrain_a(&s);
        assert!(!c.allows(s.state(), at(&s, 5, 5, 5), a));
        // With (6,6,5) the two arms touch through a face: no longer a bridge.
        let i = at(&s, 6, 6, 5);
        s.state_mut().apply_copy_tracked(i, a);
        assert!(c.allows(s.state(), at(&s, 5, 5, 5), a));
        // Arms along x and z, closed by a site out of the plane z = 5.
        paint(&mut s, &[(5, 5, 5, 1), (6, 5, 5, 1), (5, 5, 6, 1)]);
        assert!(!c.allows(s.state(), at(&s, 5, 5, 5), a));
        let i = at(&s, 6, 5, 6);
        s.state_mut().apply_copy_tracked(i, a);
        assert!(c.allows(s.state(), at(&s, 5, 5, 5), a));
        // A loop through three box sites: x arm, (6,6,5), (6,6,6)... (5,6,6), z arm.
        paint(
            &mut s,
            &[
                (5, 5, 5, 1),
                (6, 5, 5, 1),
                (5, 5, 6, 1),
                (6, 6, 5, 1),
                (6, 6, 6, 1),
                (5, 6, 6, 1),
            ],
        );
        assert!(c.allows(s.state(), at(&s, 5, 5, 5), a));
    }

    #[test]
    fn the_box_respects_the_boundaries() {
        let mut s = sim("  connectivity: [a]", 10.0);
        let a = CellId::new(1);
        let c = constrain_a(&s);
        // Periodic x: a bar across the seam, (9,5,5)-(0,5,5)-(1,5,5).
        paint(&mut s, &[(9, 5, 5, 1), (0, 5, 5, 1), (1, 5, 5, 1)]);
        assert!(!c.allows(s.state(), at(&s, 0, 5, 5), a));
        // Non-periodic z: (5,5,9) and (5,5,0) are not neighbours, so (5,5,0) with
        // (5,5,1) above it is an end, not a bridge.
        paint(&mut s, &[(5, 5, 9, 1), (5, 5, 0, 1), (5, 5, 1, 1)]);
        assert!(c.allows(s.state(), at(&s, 5, 5, 0), a));
    }

    #[test]
    fn the_exemption_and_the_penalty_hold_in_3d() {
        let mut s = sim("  connectivity: [a]", 10.0);
        let a = CellId::new(1);
        let c = constrain_a(&s);
        // A bar of a inside a block of b: a bridge, but only a and b meet around it.
        let mut sites = Vec::new();
        for z in 4..7 {
            for y in 4..7 {
                for x in 3..8 {
                    sites.push((x, y, z, 2));
                }
            }
        }
        sites.extend([(4, 5, 5, 1), (5, 5, 5, 1), (6, 5, 5, 1)]);
        paint(&mut s, &sites);
        // paint() painted b first, then a over it.
        assert!(c.allows(s.state(), at(&s, 5, 5, 5), a));
        assert_eq!(c.delta(s.state(), at(&s, 5, 5, 5), a, 1000.0), 0.0);
        // Strict: no exemption.
        let strict = Connectivity {
            strict: true,
            ..c.clone()
        };
        assert!(!strict.allows(s.state(), at(&s, 5, 5, 5), a));
        // One medium site at a corner of the box, and the check applies.
        let i = at(&s, 6, 6, 6);
        s.state_mut().apply_copy_tracked(i, CellId::MEDIUM);
        assert!(!c.allows(s.state(), at(&s, 5, 5, 5), a));
        assert_eq!(c.delta(s.state(), at(&s, 5, 5, 5), a, 1000.0), 1000.0);
        // b is not constrained.
        assert!(c.allows(s.state(), at(&s, 3, 5, 5), CellId::new(2)));
    }

    /// A ring of eight sites in the plane z = 5: any one may go (the rest is an open
    /// chain), which the check of the box refuses; then the chain's inner sites may not.
    #[test]
    fn exact_opens_loops_and_never_splits() {
        let mut s = sim("  connectivity: [a]", 10.0);
        let a = CellId::new(1);
        let ring = [
            (4, 4),
            (5, 4),
            (6, 4),
            (6, 5),
            (6, 6),
            (5, 6),
            (4, 6),
            (4, 5),
        ];
        paint(&mut s, &ring.map(|(x, y)| (x, y, 5, 1)));
        let strict = Connectivity {
            strict: true,
            ..constrain_a(&s)
        };
        let exact = Connectivity {
            exact: true,
            ..constrain_a(&s)
        };
        for (x, y) in ring {
            assert!(exact.allows(s.state(), at(&s, x, y, 5), a));
        }
        assert!(!strict.allows(s.state(), at(&s, 5, 4, 5), a));
        let gone = at(&s, 5, 4, 5);
        s.state_mut().apply_copy_tracked(gone, CellId::MEDIUM);
        assert!(!exact.allows(s.state(), at(&s, 5, 6, 5), a));
        assert!(!exact.allows(s.state(), at(&s, 4, 5, 5), a));
        assert!(exact.allows(s.state(), at(&s, 4, 4, 5), a));
        // No exemption: a bar inside a block of b may not be cut.
        let mut sites = Vec::new();
        for z in 4..7 {
            for y in 4..7 {
                sites.extend((3..8).map(|x| (x, y, z, 2)));
            }
        }
        sites.extend([(4, 5, 5, 1), (5, 5, 5, 1), (6, 5, 5, 1)]);
        paint(&mut s, &sites);
        assert!(!exact.allows(s.state(), at(&s, 5, 5, 5), a));

        let mut s = sim("  connectivity: [a, b]\n  connectivity_exact: true", 40.0);
        for _ in 0..10 {
            s.run(10);
            s.verify_invariants().unwrap();
            assert_eq!(split(&s, false), 0, "{:?}", pieces(&s, false));
        }
    }

    /// The number of pieces of every cell, its sites joined through faces (`faces`) or
    /// through any of the 26 box neighbours (periodic along x and y).
    fn pieces(s: &Simulation, faces: bool) -> Vec<(u32, usize)> {
        let l = &s.state().lattice;
        let (w, h, d) = (l.width() as i64, l.height() as i64, l.depth() as i64);
        let reach: Vec<[i64; 3]> = BOX
            .iter()
            .filter(|o| !faces || o[0].abs() + o[1].abs() + o[2].abs() == 1)
            .map(|o| [o[0] as i64, o[1] as i64, o[2] as i64])
            .collect();
        let mut seen = vec![false; l.len()];
        let mut count = std::collections::BTreeMap::<u32, usize>::new();
        for start in 0..l.len() {
            let id = l.get(start);
            if id.is_medium() || seen[start] {
                continue;
            }
            *count.entry(id.get()).or_default() += 1;
            seen[start] = true;
            let mut stack = vec![start];
            while let Some(i) = stack.pop() {
                let (x, y, z) = l.coords3(i);
                for o in &reach {
                    let nz = z as i64 + o[2];
                    if nz < 0 || nz >= d {
                        continue;
                    }
                    let nx = (x as i64 + o[0]).rem_euclid(w) as u32;
                    let ny = (y as i64 + o[1]).rem_euclid(h) as u32;
                    let j = l.index3(nx, ny, nz as u32);
                    if !seen[j] && l.get(j) == id {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
        }
        count.into_iter().collect()
    }

    fn split(s: &Simulation, faces: bool) -> usize {
        pieces(s, faces).iter().filter(|(_, n)| *n > 1).count()
    }

    /// With copies from the 18 face and edge neighbours, a cell stays in one piece of
    /// 26-connected sites (as in 2D, where the ring keeps cells 8-connected).
    #[test]
    fn connected_cells_stay_connected_in_3d() {
        // A high temperature that fragments cells without the constraint.
        let mut free = sim("", 40.0);
        free.run(100);
        assert!(
            split(&free, false) > 0,
            "the unconstrained run should fragment a cell"
        );

        let mut s = sim("  connectivity: [a, b]\n  connectivity_strict: true", 40.0);
        assert_eq!(split(&s, true), 0);
        for _ in 0..10 {
            s.run(10);
            s.verify_invariants().unwrap();
            assert_eq!(split(&s, false), 0, "{:?}", pieces(&s, false));
        }
    }

    /// With copies from the 6 face neighbours only, a cell stays in one piece of
    /// face-connected sites.
    #[test]
    fn face_proposals_keep_cells_face_connected() {
        let mut free = sim_with("", 40.0, 1);
        free.run(100);
        assert!(
            split(&free, true) > 0,
            "the unconstrained run should fragment a cell"
        );

        // The strict box check and the face test of Durand & Guesnet both keep cells
        // face-connected.
        for extra in ["connectivity_strict: true", "connectivity_faces: true"] {
            let mut s = sim_with(&format!("  connectivity: [a, b]\n  {extra}"), 40.0, 1);
            for _ in 0..10 {
                s.run(10);
                s.verify_invariants().unwrap();
                assert_eq!(split(&s, true), 0, "{extra}: {:?}", pieces(&s, true));
            }
            // Cells still move: the constraint does not freeze them.
            assert!(pieces(&s, true).len() == 8);
        }
    }

    #[test]
    fn validation_accepts_3d_and_needs_types_for_strict() {
        let ok = |extra: &str| {
            Project::from_yaml(&yaml(extra, 10.0, 1))
                .ok()
                .is_some_and(|p| Simulation::new(p.simulation).is_ok())
        };
        // In 3D the box is read from the coordinates: any bond order will do (here 2).
        assert!(ok(""));
        assert!(ok("  connectivity: [a]"));
        assert!(ok("  connectivity: [a]\n  connectivity_strict: true"));
        assert!(ok("  connectivity: [a]\n  connectivity_faces: true"));
        assert!(!ok("  connectivity_faces: true"));
        assert!(!ok(
            "  connectivity: [a]\n  connectivity_strict: true\n  connectivity_faces: true"
        ));
        assert!(!ok("  connectivity_strict: true"));
        assert!(ok("  connectivity: [a]\n  connectivity_exact: true"));
        assert!(!ok("  connectivity_exact: true"));
        assert!(!ok(
            "  connectivity: [a]\n  connectivity_strict: true\n  connectivity_exact: true"
        ));
    }

    #[test]
    fn the_soft_constraint_runs_in_3d() {
        let mut s = sim("  connectivity: [a]\n  connectivity_penalty: 1000.0", 10.0);
        s.run(50);
        s.verify_invariants().unwrap();
    }
}
