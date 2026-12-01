//! # tissue-sim-core
//!
//! Platform-independent engine for the two-dimensional extended (Cellular) Potts model of
//! Graner & Glazier, *Phys. Rev. Lett.* **69**, 2013 (1992).
//!
//! ```no_run
//! use tissue_sim_core::{ExperimentConfig, Simulation};
//!
//! let config = ExperimentConfig::graner_glazier_1992();
//! let mut sim = Simulation::new(config.simulation)?; // tiling + 400 MCS equilibration
//! sim.run(100);                                       // 100 MCS of sorting
//! let m = sim.annealed(2).measurements();             // paper-style statistics
//! println!("dark–light boundary fraction: {:.3}", m.fraction_dark_light);
//! # Ok::<(), tissue_sim_core::SimulationError>(())
//! ```
//!
//! The crate has no dependency on browsers, JavaScript or command-line libraries.

#![warn(missing_docs)]

pub mod analysis;
pub mod cell;
pub mod config;
pub mod error;
pub mod hamiltonian;
pub mod initialization;
pub mod lattice;
pub mod measurements;
pub mod monte_carlo;
pub mod neighborhood;
pub mod simulation;
pub mod snapshot;

pub use cell::{CellId, CellType, Cells};
pub use config::{ExperimentConfig, InitializationConfig, ProtocolConfig, SimulationConfig};
pub use error::SimulationError;
pub use hamiltonian::{AdhesionMatrix, EnergyBreakdown};
pub use initialization::Initializer;
pub use lattice::Lattice;
pub use measurements::Measurements;
pub use monte_carlo::AttemptOutcome;
pub use neighborhood::{BoundaryCondition, Neighborhood};
pub use simulation::Simulation;
pub use snapshot::SimulationSnapshot;

/// Crate version, recorded in every export.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
