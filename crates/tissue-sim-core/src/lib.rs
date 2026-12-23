//! # tissue-sim-core
//!
//! Platform-independent engine for the two-dimensional extended (Cellular) Potts model
//! (Graner & Glazier, *Phys. Rev. Lett.* **69**, 2013 (1992)) with two cell types.
//!
//! A simulation is described by a [`Project`] (YAML), which holds the model, the run
//! protocol and optional analysis:
//!
//! ```no_run
//! use tissue_sim_core::{Project, Simulation};
//!
//! let project = Project::from_yaml(&std::fs::read_to_string("project.yaml").unwrap())?;
//! let mut sim = Simulation::new(project.simulation)?; // tiling + homotypic equilibration
//! sim.run(100);                                        // 100 MCS of dynamics
//! let m = sim.annealed(2).measurements();              // statistics on an annealed copy
//! println!("dark–light boundary fraction: {:.3}", m.get("fraction_dark_light").unwrap());
//! # Ok::<(), tissue_sim_core::SimulationError>(())
//! ```
//!
//! The optional [`morphogenesis`] module couples the dynamics to the sub-models of
//! CompuCell (Izaguirre et al., *Bioinformatics* **20**, 1129 (2004)): reaction–diffusion,
//! a secreted matrix with haptotaxis, growth and division, differentiation and a growing
//! domain. A project without a `morphogenesis` block runs the plain model, bit for bit.
//!
//! The crate has no dependency on browsers, JavaScript or command-line libraries.

#![warn(missing_docs)]

pub mod analysis;
pub mod biology;
pub mod cell;
mod checkpoint;
pub mod config;
pub mod correlation;
pub mod error;
pub mod hamiltonian;
pub mod initialization;
pub mod kinetics;
pub mod lattice;
pub mod measurements;
pub(crate) mod model;
pub mod monte_carlo;
pub mod morphogenesis;
pub mod motility;
pub mod neighborhood;
pub mod pif;
pub mod project;
mod reaction_diffusion;
pub mod regression;
pub mod simulation;
pub mod snapshot;
pub mod type_map;
pub mod vtk;

pub use biology::{
    AlternativeDaughter, ApoptosisRule, BiologyMeasurements, BoundarySecretion,
    CellBehaviourConfig, ContactCondition, ContactLimit, ContactSecretion, CouplingTerm, DeathRule,
    DivisionRule, FieldConfig, FieldLevel, FieldSolverConfig, FieldTransition, GrowthRule,
    RandomChange, UptakeConfig, VolumeConstraintConfig,
};
pub use cell::{CellId, CellType, CellTypes, Cells, default_type_names};
pub use config::{
    CellTyping, InitializationConfig, ProtocolConfig, Region, Side, SimulationConfig,
    SurfaceConstraintConfig, Sweep, UniformInitializerConfig,
};
pub use error::SimulationError;
pub use hamiltonian::{AdhesionMatrix, ContactTable, EnergyBreakdown};
pub use initialization::Initializer;
pub use kinetics::{CellShape, KineticsConfig, ProliferationConfig, cell_shapes, sorting_score};
pub use lattice::{Geometry, Lattice, LatticeKind};
pub use measurements::{Measurements, NeighborStatistics};
pub use monte_carlo::AttemptOutcome;
pub use morphogenesis::{
    ActiveZone, ConditionConfig, DensityTrigger, DifferentiationConfig, Division, DomainConfig,
    GradientConfig, GradientOrigin, GrowthConfig, MorphogenesisConfig, MorphogenesisMeasurements,
    ReactionDiffusionConfig, SamConfig, TransitionConfig, TypeValues,
};
pub use motility::{
    ActRule, ContactBonds, DendriteAnchor, DendriteContactConfig, DendriteProtection,
    DendritesConfig, DesensitizationConfig, DesensitizationMechanism, EntryConfig, ExitConfig,
    LatticeAxis, OnStop, PersistenceConfig, Placement, RodsConfig, ScatterCellsConfig,
    ScatterConfig, SlabConfig, StopSignalConfig, TurnoverConfig,
};
pub use neighborhood::{
    Boundaries, BoundaryCondition, NeighborLookup, Neighborhood, Neighbors, OffsetSet, hex_offsets,
};
pub use project::{AnalysisConfig, LogFitConfig, PROJECT_FORMAT_VERSION, Project};
pub use simulation::Simulation;
pub use snapshot::{SimulationSnapshot, TypeComponents};
pub use type_map::TypeMap;

/// Crate version, recorded in every export.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
