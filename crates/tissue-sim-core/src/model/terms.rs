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
use super::watchers::SurfaceTracker;

/// One energy term: a local change for the Monte Carlo attempt and a full value for
/// measurements and tests.
pub(crate) trait EnergyTerm {
    /// ΔH of copying `new` into `site` (currently `old`); `around` are the bond
    /// neighbours of `site`.
    fn delta(
        &self,
        world: &World,
        state: &State,
        site: usize,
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
        mu: [f64; CellType::COUNT],
    },
    /// Surface constraint λ_s Σ_{σ ≠ medium} (s(σ) − S(τ))², with s the bond count of
    /// [`SurfaceTracker`] (Cickovski et al. 2005, eq. 7).
    Surface {
        /// λ_s.
        lambda: f64,
        /// Target surface S per cell type.
        target: [f64; CellType::COUNT],
    },
}

impl Term {
    /// Name of the term in [`EnergyBreakdown`](crate::EnergyBreakdown).
    pub fn name(&self) -> &'static str {
        match self {
            Term::Haptotaxis { .. } => "haptotaxis",
            Term::Surface { .. } => "surface",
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
        around: &[u32],
        old: CellId,
        new: CellId,
    ) -> f64 {
        match self {
            Term::Haptotaxis { mu } => {
                let cells = &state.cells;
                let (t_old, t_new) = (cells.cell_type(old), cells.cell_type(new));
                -(mu[t_new.index()] - mu[t_old.index()]) * world.sam[site]
            }
            Term::Surface { lambda, target } => {
                let tracker = state.trackers.surface.as_ref().expect("surface watcher");
                let (d_old, d_new) = SurfaceTracker::deltas(&state.lattice, around, old, new);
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
        }
    }

    fn total(&self, world: &World, state: &State) -> f64 {
        let cells = &state.cells;
        match self {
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
                let surface =
                    SurfaceTracker::recount(&state.lattice, &state.cells, &state.neighbors);
                let mut e = 0.0;
                for id in cells.ids() {
                    let d = surface[id.index()] as f64 - target[cells.cell_type(id).index()];
                    e += d * d;
                }
                lambda * e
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
