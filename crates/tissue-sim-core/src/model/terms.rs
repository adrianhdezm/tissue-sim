//! Energy terms beyond the core Hamiltonian (CompuCell3D's `EnergyFunction`) and
//! constraints on copies.
//!
//! The core Hamiltonian, adhesion plus the area constraint, is evaluated inline by the
//! Monte Carlo attempt: it is the plain fast path and is never routed through this module.
//! Every other term implements [`EnergyTerm`] and is listed in the model in a fixed
//! order; the attempt adds their local changes in that order (see
//! `numerical-methods.md`).
//!
//! # Adding an energy term
//!
//! 1. Add a variant to [`Term`] and implement its `delta` (local ΔH of one copy) and
//!    `total` (its share of the full H, computed from scratch).
//! 2. If it needs a per-cell quantity, read it from a watcher in
//!    [`Trackers`](super::watchers::Trackers) (and switch that watcher on in
//!    [`Model::new`](super::Model::new)).
//! 3. Add its configuration (validated, omitted from the YAML while unset) and append it
//!    to the term list in `Model::new`.
//! 4. Add it to the generators of the property tests in `simulation.rs`: the local ΔH must
//!    equal the change of the full H on random states, and every watcher must equal its
//!    recomputation.

use crate::cell::{CellId, CellType};
use crate::monte_carlo::State;

use super::World;

/// One energy term: a local change for the Monte Carlo attempt and a full value for
/// measurements and tests.
pub(crate) trait EnergyTerm {
    /// ΔH of copying `new` from `source` into `site` (currently `old`); `around` are the
    /// bond neighbours of `site`.
    #[allow(clippy::too_many_arguments)]
    fn delta(
        &self,
        world: &World,
        state: &State,
        site: usize,
        source: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) -> f64;
    /// This term's share of the full Hamiltonian, recomputed from scratch.
    fn total(&self, world: &World, state: &State) -> f64;
}

/// The compiled-in energy terms (enum dispatch: no virtual calls in the hot loop).
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Term {
    /// Haptotaxis towards the secreted SAM: H gains −Σ_sites μ(τ)·SAM (Izaguirre et al.
    /// 2004, eq. 3).
    Haptotaxis {
        /// μ per cell type.
        mu: [f64; CellType::MAX],
    },
    /// Surface constraint λ_s Σ_{σ ≠ medium} (s(σ) − S(τ))², with s the bond count of
    /// [`SurfaceTracker`] (Cickovski et al. 2005, eq. 7).
    Surface {
        /// λ_s.
        lambda: f64,
        /// Target surface S per cell type.
        target: [f64; CellType::MAX],
    },
    /// Volume constraint Σ_{σ ≠ medium} λ(τ)·(a(σ) − A(σ))², with a real target per cell
    /// in [`World::volume_target`] (CompuCell3D's `VolumeLocalFlex`).
    Volume {
        /// λ per cell type.
        lambda: [f64; CellType::MAX],
    },
    /// Surface constraint Σ_{σ ≠ medium} λ(τ)·(s(σ) − S(σ))², with a real target per cell
    /// in [`World::surface_target`] (CompuCell3D's `SurfaceLocalFlex`).
    SurfaceFlex {
        /// λ_s per cell type.
        lambda: [f64; CellType::MAX],
    },
    /// Elastic links Σ_links λ·(l − l_t)² between centres of mass, over the links of
    /// [`World::links`] shorter than `max` (CompuCell3D's `PlasticityEnergy`).
    Links { lambda: f64, target: f64, max: f64 },
    /// Chemotaxis by CompuCell3D's `merks` rule (not a potential: no share of the full H).
    Chemotaxis(Vec<Chemotaxis>),
}

/// One chemotaxis row, resolved.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Chemotaxis {
    pub field: usize,
    pub cell_type: CellType,
    pub lambda: f64,
    pub saturation: Option<f64>,
    /// Types it may replace (all true when the list is empty).
    pub towards: [bool; CellType::MAX],
}

impl Chemotaxis {
    #[inline]
    fn f(&self, c: f64) -> f64 {
        match self.saturation {
            Some(s) => c / (s + c),
            None => c,
        }
    }
}

/// Energy of one link of length `l` (0 at or beyond `max`).
#[inline]
fn link_energy(lambda: f64, target: f64, max: f64, l: f64) -> f64 {
    if l < max {
        let d = l - target;
        lambda * d * d
    } else {
        0.0
    }
}

impl Term {
    /// Name of the term in [`EnergyBreakdown`](crate::EnergyBreakdown).
    pub fn name(&self) -> &'static str {
        match self {
            Term::Haptotaxis { .. } => "haptotaxis",
            Term::Surface { .. } | Term::SurfaceFlex { .. } => "surface",
            Term::Volume { .. } => "area",
            Term::Links { .. } => "links",
            Term::Chemotaxis(_) => "chemotaxis",
        }
    }
}

impl EnergyTerm for Term {
    #[inline]
    fn delta(
        &self,
        world: &World,
        state: &State,
        site: usize,
        source: usize,
        around: &[u32],
        old: CellId,
        new: CellId,
    ) -> f64 {
        match self {
            Term::Links {
                lambda,
                target,
                max,
            } => {
                // No links before t = 0 (equilibration).
                let of = |id: CellId| world.links.get(id.index()).map_or(&[][..], Vec::as_slice);
                let (lo, ln) = (of(old), of(new));
                if lo.is_empty() && ln.is_empty() {
                    return 0.0;
                }
                let centre = state.trackers.centre.as_ref().expect("centre watcher");
                let after = |id: CellId| -> Option<[f64; 3]> {
                    if id == old {
                        centre.centre_after(id, site, -1)
                    } else if id == new {
                        centre.centre_after(id, site, 1)
                    } else {
                        centre.centre(id)
                    }
                };
                let mut e = 0.0;
                // CompuCell3D: ΔH = λ((l′ − l_t)² − (l − l_t)²) for a link shorter than
                // the maximum (the link vanishes with a cell that loses its last site).
                let mut link = |a: CellId, b: CellId| {
                    let (Some(pa), Some(pb)) = (centre.centre(a), centre.centre(b)) else {
                        return;
                    };
                    let l = centre.distance(pa, pb);
                    if l >= *max {
                        return;
                    }
                    let before = link_energy(*lambda, *target, f64::INFINITY, l);
                    let now = match (after(a), after(b)) {
                        (Some(qa), Some(qb)) => {
                            link_energy(*lambda, *target, f64::INFINITY, centre.distance(qa, qb))
                        }
                        _ => 0.0,
                    };
                    e += now - before;
                };
                for &other in lo.iter() {
                    link(old, CellId::new(other));
                }
                for &other in ln.iter() {
                    if other != old.get() {
                        link(new, CellId::new(other));
                    }
                }
                e
            }
            Term::Chemotaxis(rows) => {
                let cells = &state.cells;
                let (t_old, t_new) = (cells.cell_type(old), cells.cell_type(new));
                let mut e = 0.0;
                for row in rows {
                    let applies =
                        (!new.is_medium() && t_new == row.cell_type && row.towards[t_old.index()])
                            || (!old.is_medium()
                                && t_old == row.cell_type
                                && row.towards[t_new.index()]);
                    if applies {
                        let values = &world.fields[row.field].values;
                        e += row.lambda * (row.f(values[source]) - row.f(values[site]));
                    }
                }
                e
            }
            Term::Haptotaxis { mu } => {
                let cells = &state.cells;
                let (t_old, t_new) = (cells.cell_type(old), cells.cell_type(new));
                -(mu[t_new.index()] - mu[t_old.index()]) * world.sam[site]
            }
            Term::Surface { lambda, target } => {
                let tracker = state.trackers.surface.as_ref().expect("surface watcher");
                let (d_old, d_new) = tracker.deltas(&state.lattice, around, old, new);
                let change = |id: CellId, d: i64| {
                    if id.is_medium() {
                        return 0.0;
                    }
                    let s = tracker.get(id) as f64 - target[state.cells.cell_type(id).index()];
                    let after = s + d as f64;
                    after * after - s * s
                };
                lambda * (change(old, d_old) + change(new, d_new))
            }
            Term::Volume { lambda } => {
                let cells = &state.cells;
                let targets = &world.volume_target;
                // λ((a ∓ 1 − A)² − (a − A)²) = λ(1 ∓ 2(a − A)).
                let change = |id: CellId, sign: f64| {
                    if id.is_medium() {
                        return 0.0;
                    }
                    let d = cells.area(id) as f64 - targets[id.index()];
                    lambda[cells.cell_type(id).index()] * (1.0 + sign * 2.0 * d)
                };
                change(old, -1.0) + change(new, 1.0)
            }
            Term::SurfaceFlex { lambda } => {
                let cells = &state.cells;
                let tracker = state.trackers.surface.as_ref().expect("surface watcher");
                let (d_old, d_new) = tracker.deltas(&state.lattice, around, old, new);
                let change = |id: CellId, d: i64| {
                    if id.is_medium() || d == 0 {
                        return 0.0;
                    }
                    let l = lambda[cells.cell_type(id).index()];
                    let s = tracker.get(id) as f64 - world.surface_target[id.index()];
                    let after = s + d as f64;
                    l * (after * after - s * s)
                };
                change(old, d_old) + change(new, d_new)
            }
        }
    }

    fn total(&self, world: &World, state: &State) -> f64 {
        let cells = &state.cells;
        match self {
            Term::Links {
                lambda,
                target,
                max,
            } => {
                let centre = state.trackers.centre.as_ref().expect("centre watcher");
                let mut e = 0.0;
                for (a, list) in world.links.iter().enumerate() {
                    for &b in list.iter().filter(|&&b| b as usize > a) {
                        let ids = (CellId::new(a as u32), CellId::new(b));
                        if let (Some(p), Some(q)) = (centre.centre(ids.0), centre.centre(ids.1)) {
                            e += link_energy(*lambda, *target, *max, centre.distance(p, q));
                        }
                    }
                }
                e
            }
            Term::Chemotaxis(_) => 0.0,
            Term::Haptotaxis { mu } => {
                if world.sam.is_empty() {
                    return 0.0;
                }
                let mut e = 0.0;
                for (s, id) in state.lattice.sites().iter().enumerate() {
                    e -= mu[cells.cell_type(*id).index()] * world.sam[s];
                }
                e
            }
            Term::Surface { lambda, target } => {
                let tracker = state.trackers.surface.as_ref().expect("surface watcher");
                let surface = tracker.recount(&state.lattice, &state.cells, &state.neighbors);
                let mut e = 0.0;
                for id in cells.ids() {
                    let d = surface[id.index()] as f64 - target[cells.cell_type(id).index()];
                    e += d * d;
                }
                lambda * e
            }
            Term::Volume { lambda } => {
                let mut e = 0.0;
                for id in cells.ids() {
                    let d = cells.area(id) as f64 - world.volume_target[id.index()];
                    e += lambda[cells.cell_type(id).index()] * d * d;
                }
                e
            }
            Term::SurfaceFlex { lambda } => {
                let tracker = state.trackers.surface.as_ref().expect("surface watcher");
                let surface = tracker.recount(&state.lattice, &state.cells, &state.neighbors);
                let mut e = 0.0;
                for id in cells.ids() {
                    let d = surface[id.index()] as f64 - world.surface_target[id.index()];
                    e += lambda[cells.cell_type(id).index()] * d * d;
                }
                e
            }
        }
    }
}

/// A condition every copy must meet; a refused copy is a null move (no acceptance draw).
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Constraint {
    /// Cells may only occupy sites whose distal distance is below the domain length.
    Domain,
}

impl Constraint {
    /// Whether a copy into `site` is allowed.
    #[inline]
    pub fn allows(&self, world: &World, site: usize) -> bool {
        match self {
            Constraint::Domain => world.distal[site] < world.limit,
        }
    }
}
