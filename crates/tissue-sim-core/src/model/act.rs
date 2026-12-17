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
//! with a penalty, pays it) when the cell's sites among the eight neighbours of the site,
//! walked round in a ring, form more than one run: removing the site could split the
//! cell (Merks et al. 2006). As in the Tissue Simulation Toolkit, the check is not
//! enforced where the eight neighbours hold no medium and only one other cell.

use crate::cell::{CellId, CellType, Cells};
use crate::lattice::Lattice;
use crate::monte_carlo::State;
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

/// The local connectivity check: indices into the bond list of the eight neighbours of a
/// site, in ring order.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Connectivity {
    /// The constrained types.
    pub types: [bool; CellType::MAX],
    /// Bond indices of the ring (NW, N, NE, E, SE, S, SW, W).
    pub ring: [u8; 8],
}

impl Connectivity {
    /// The ring of a 2D bond list (the bond neighbourhood must hold the 8 Moore offsets).
    pub fn new(types: [bool; CellType::MAX], bonds: &[[i32; 3]]) -> Self {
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
        Self { types, ring }
    }

    /// Whether `old` may lose `site`.
    #[inline]
    pub fn allows(&self, state: &State, site: usize, old: CellId) -> bool {
        if old.is_medium() || !self.types[state.cells.cell_type(old).index()] {
            return true;
        }
        let mut buf = [0; crate::neighborhood::MAX_NEIGHBORS];
        let around = state.neighbors.of(site, &mut buf);
        let sites = state.lattice.sites();
        let inside = |k: u8| {
            let n = around[k as usize];
            n != NO_NEIGHBOR && sites[n as usize] == old
        };
        let mut changes = 0;
        let mut previous = inside(self.ring[7]);
        for &k in &self.ring {
            let now = inside(k);
            changes += (now != previous) as u32;
            previous = now;
        }
        if changes <= 2 {
            return true;
        }
        // Merks's exemption, as in the Tissue Simulation Toolkit: the check is not
        // enforced where only `old` and one other cell meet, without medium.
        let mut ids = [CellId::MEDIUM; 8];
        let mut distinct = 0;
        for &k in &self.ring {
            let n = around[k as usize];
            if n == NO_NEIGHBOR {
                continue;
            }
            let id = sites[n as usize];
            if id.is_medium() {
                return false;
            }
            if !ids[..distinct].contains(&id) {
                ids[distinct] = id;
                distinct += 1;
            }
        }
        distinct <= 2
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
            &crate::neighborhood::offsets(2, 2),
        );
        let site = s.state().lattice.index(5, 5);
        assert!(c.allows(s.state(), site, CellId::new(1)));
        assert_eq!(c.delta(s.state(), site, CellId::new(1), 1000.0), 0.0);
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
