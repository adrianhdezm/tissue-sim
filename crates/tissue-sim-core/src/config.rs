//! Model and protocol parameters of a simulation, with validation and defaults.
//!
//! [`SimulationConfig`] describes the physical model, the lattice and the initial
//! condition; [`ProtocolConfig`] describes how long a run lasts and when it is measured.
//! Both are embedded in a [`Project`](crate::Project), the unit that is saved, loaded and
//! run. Their `Default` values describe a medium-sized differential-adhesion cell-sorting
//! system that initialises in a few seconds.

use serde::{Deserialize, Serialize};

use crate::biology::{
    ApoptosisRule, CellBehaviourConfig, ChemotaxisRule, DeathRule, FieldConfig, LinksConfig,
    VolumeConstraintConfig, finite_non_negative, resolve,
};
use crate::cell::{CellType, CellTypes, default_type_names};
use crate::error::{Result, SimulationError};
use crate::hamiltonian::AdhesionMatrix;
use crate::lattice::{Geometry, LatticeKind};
use crate::morphogenesis::{MorphogenesisConfig, TypeValues};
use crate::motility::{
    ActRule, DendritesConfig, DesensitizationConfig, PersistenceConfig, ScatterConfig,
    TurnoverConfig,
};
use crate::neighborhood::{
    Boundaries, BoundaryCondition, MAX_ORDER_2D, MAX_ORDER_3D, NeighborLookup, Neighborhood,
};
use crate::type_map::TypeMap;

/// Default `initialization.equilibration_cell_type`; it stands for the first declared
/// type when no type has this name.
const DEFAULT_EQUILIBRATION_TYPE: &str = "dark";

/// Longest cell-type name.
pub const MAX_TYPE_NAME: usize = 32;

/// Largest lattice accepted (sites). Keeps indices in `u32` and memory bounded.
pub const MAX_SITES: u64 = 1 << 26;

/// Largest seed accepted. Seeds must round-trip through JavaScript numbers (2^53 − 1).
pub const MAX_SEED: u64 = (1 << 53) - 1;

/// Physical model, lattice and initial condition of one simulation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SimulationConfig {
    /// Lattice columns.
    pub width: u32,
    /// Lattice rows.
    pub height: u32,
    /// Lattice layers; 1 (the default) is a 2D lattice, more makes it 3D.
    #[serde(skip_serializing_if = "is_one")]
    pub depth: u32,
    /// Edge treatment of the lattice: one condition for every axis, or one per axis
    /// (`{x, y, z}`).
    pub boundary_condition: Boundaries,
    /// How the sites are arranged: `square` (the default) or `hexagonal`, 2D only. On a
    /// hexagonal lattice every site has six nearest neighbours at distance 1, so a cell
    /// of `V` sites has `4√3·√V` surface where a square lattice gives it `4√V`.
    #[serde(default, skip_serializing_if = "is_square_lattice")]
    pub lattice: LatticeKind,
    /// Neighbourhood used both for bonds of the Hamiltonian and for copy proposals, unless
    /// `neighbor_order` is given (`moore` is order 2, `von_neumann` order 1).
    pub neighborhood: Neighborhood,
    /// Neighbour order of the Hamiltonian's bonds (1–4 in 2D, 1–5 in 3D); overrides
    /// `neighborhood`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub neighbor_order: Option<u32>,
    /// Neighbour order of copy proposals (at most the bond order); `None`: the bond order.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub proposal_neighbor_order: Option<u32>,
    /// How neighbour lists are looked up (`auto`, `table` or `offsets`); never changes a
    /// trajectory.
    #[serde(skip_serializing_if = "is_auto_lookup")]
    pub neighbor_lookup: NeighborLookup,
    /// Seed of the ChaCha8 random stream; the same seed gives the same trajectory.
    pub seed: u64,
    /// Temperature T in energy units (k_B = 1). T = 0 accepts neutral moves with P = ½.
    pub temperature: f64,
    /// Area-constraint strength λ (`lambda_volume` is accepted as well; in 3D the
    /// "area" of a cell is its volume).
    #[serde(alias = "lambda_volume")]
    pub lambda_area: f64,
    /// Target area A of every biological cell (sites), unless a per-type value is given
    /// (`target_cell_volume` is accepted as well).
    #[serde(alias = "target_cell_volume")]
    pub target_cell_area: u32,
    /// Target area of dark cells; `None` uses `target_cell_area`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub target_cell_area_dark: Option<u32>,
    /// Target area of light cells; `None` uses `target_cell_area`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub target_cell_area_light: Option<u32>,
    /// Target area per cell type, for types not covered by the two fields above; types
    /// not listed use `target_cell_area`.
    #[serde(
        skip_serializing_if = "TypeMap::is_empty",
        alias = "target_cell_volumes"
    )]
    pub target_cell_areas: TypeMap<u32>,
    /// Names of the biological cell types, in order (at most 15). Type `k` is row and
    /// column `k` of `adhesion_matrix`; row 0 is the medium.
    #[serde(skip_serializing_if = "crate::cell::is_default_type_names")]
    pub cell_types: Vec<String>,
    /// Symmetric contact energies J(τ, τ′), indexed medium, then the cell types in order.
    pub adhesion_matrix: AdhesionMatrix,
    /// Copy attempts per lattice site that make up one Monte Carlo step (MCS).
    pub attempts_per_site_per_mcs: u32,
    /// How the target sites of an MCS are drawn: `random` (the default), uniformly with
    /// replacement; `permutation`, every site once per pass in a fresh random order
    /// (Beltman et al. 2007: "after all positions in the lattice have been considered
    /// for updating").
    #[serde(skip_serializing_if = "Sweep::is_random")]
    pub sweep: Sweep,
    /// Probability that a copy attempt proposes the medium spin instead of a neighbour's,
    /// whatever the neighbours are (nucleation of medium-filled vacancies). Applies from
    /// t = 0, not during the equilibration of the initial aggregate. 0 (the default): a
    /// site only copies a neighbour's spin.
    #[serde(skip_serializing_if = "is_zero")]
    pub medium_nucleation_probability: f64,
    /// Initial condition (aggregate geometry and type assignment).
    pub initialization: InitializationConfig,
    /// Optional multi-model extension (CompuCell, Izaguirre et al. 2004): reaction–diffusion
    /// fields, a secreted substrate, haptotaxis, growth and division, differentiation and a
    /// growing domain. `None` (the default): the plain Cellular Potts model.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub morphogenesis: Option<MorphogenesisConfig>,
    /// Optional surface constraint λ_s Σ (s − S_τ)² (CompuCell3D's surface constraint;
    /// Cickovski et al. 2005, eq. 7). `None` (the default): no surface term.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub surface_constraint: Option<SurfaceConstraintConfig>,
    /// Temperature per cell type (CompuCell3D's `CellMotility`); unlisted types use
    /// `temperature`. A copy between two cells uses the smaller of their values, a copy
    /// between a cell and the medium the cell's. Not used at T = 0 (annealing).
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub temperature_by_type: TypeValues,
    /// Volume constraint with a λ per type and a real target per cell; replaces the core
    /// area term (see [`VolumeConstraintConfig`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub volume_constraint: Option<VolumeConstraintConfig>,
    /// Dying types: their cells lose target volume every MCS until they disappear, and
    /// never grow, divide or change type again. Needs `volume_constraint`.
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub death: TypeMap<DeathRule>,
    /// Random death (or any random type change), per cell per MCS.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub apoptosis: Vec<ApoptosisRule>,
    /// Diffusing fields (oxygen, growth factors), solved once per MCS in list order.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub fields: Vec<FieldConfig>,
    /// Growth, type changes and division read from the fields (see
    /// [`CellBehaviourConfig`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cell_behaviour: Option<CellBehaviourConfig>,
    /// Elastic links between neighbouring cells (see [`LinksConfig`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub links: Option<LinksConfig>,
    /// Chemotaxis up the fields (see [`ChemotaxisRule`]).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub chemotaxis: Vec<ChemotaxisRule>,
    /// Frozen types (CompuCell3D's `Freeze`): no copy ever changes a site of a cell of
    /// these types or copies one of them into another site.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub frozen: Vec<String>,
    /// Persistent motility with optional stop signals (see [`PersistenceConfig`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub persistence: Option<PersistenceConfig>,
    /// Dendrites driven by actin bundles (see [`DendritesConfig`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dendrites: Option<DendritesConfig>,
    /// Cells that leave at one side and enter in a region (see [`TurnoverConfig`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub turnover: Option<TurnoverConfig>,
    /// Loss and recovery of chemotactic sensitivity (see [`DesensitizationConfig`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub desensitization: Option<DesensitizationConfig>,
    /// The Act model of Niculescu et al. (2015), one row per type (see [`ActRule`]).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub act: Vec<ActRule>,
    /// Types whose cells must stay connected: a copy that could split one is refused
    /// (the local check of Merks et al. 2006 in 2D, its face-connected analogue in 3D).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub connectivity: Vec<String>,
    /// With a value > 0, `connectivity` is soft: such a copy is not refused but adds this
    /// energy to ΔH (the Tissue Simulation Toolkit's `conn_diss`).
    #[serde(skip_serializing_if = "is_zero")]
    pub connectivity_penalty: f64,
    /// Enforce `connectivity` everywhere, without the Tissue Simulation Toolkit's
    /// exemption for sites where only the losing cell and one other cell meet.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub connectivity_strict: bool,
    /// 3D: refuse only the copies that would really split a cell. Where the local check
    /// objects, the cell is searched for another path, so cells can open loops and
    /// untangle. Has no exemption; excludes `connectivity_strict`.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub connectivity_exact: bool,
    /// 3D: the local test of Durand & Guesnet (2016) as modified by Belousov et al.
    /// (2024): only the cell's face neighbours of the site must stay joined inside the
    /// 3 × 3 × 3 box, and a site with four face neighbours of the cell in one plane is
    /// kept. No exemption; excludes `connectivity_strict` and `connectivity_exact`.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub connectivity_faces: bool,
    /// Poissonian kinetics with action rates per type (Belousov et al. 2024; see
    /// [`crate::kinetics`]). Without it, the Metropolis dynamics.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub kinetics: Option<crate::kinetics::KineticsConfig>,
    /// Growth of the target volume and division at a sampled volume (see
    /// [`crate::kinetics`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub proliferation: Option<crate::kinetics::ProliferationConfig>,
}

/// The surface constraint. The surface s of a cell is its number of bonds (site pairs of
/// the bond neighbourhood) to sites of other cells, the medium included: a perimeter in
/// 2D, an area in 3D, in units of bonds. The medium is not constrained.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct SurfaceConstraintConfig {
    /// Strength λ_s (≥ 0).
    pub lambda: f64,
    /// Target surface S per cell type (bonds, ≥ 0).
    pub target: TypeValues,
    /// λ_s per cell type, in place of `lambda` (unlisted types use `lambda`). With this,
    /// `neighbor_order` or `cell_behaviour`, each cell has its own real target, which
    /// starts at its type's value.
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub lambda_by_type: TypeValues,
    /// Neighbour order of the surface (CompuCell3D's `SurfaceTracker` uses 1, the face
    /// neighbours); `None`: the bond order of the Hamiltonian.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub neighbor_order: Option<u32>,
    /// Factor k per cell type: whenever a cell's target volume changes, its target
    /// surface becomes k·√(target volume), as the steppables of CompuCell3D models set
    /// `targetSurface = k*sqrt(targetVolume)`. Unlisted types keep their target.
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub from_volume: TypeValues,
}

impl SurfaceConstraintConfig {
    /// Whether the surface needs per-cell targets or its own neighbourhood.
    pub(crate) fn is_flexible(&self) -> bool {
        !self.lambda_by_type.is_empty() || self.neighbor_order.is_some()
            || !self.from_volume.is_empty()
    }
}

/// A rectangle of lattice sites (row 0 is the top), or a box in 3D.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Region {
    /// First column.
    pub x: u32,
    /// First row.
    pub y: u32,
    /// Number of columns.
    pub width: u32,
    /// Number of rows.
    pub height: u32,
    /// First layer (3D).
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub z: u32,
    /// Number of layers (3D; 0 stands for 1).
    #[serde(default, skip_serializing_if = "is_zero_u32")]
    pub depth: u32,
}

impl Region {
    /// Number of layers (at least 1).
    pub fn layers(&self) -> u32 {
        self.depth.max(1)
    }
}

fn is_zero_u32(v: &u32) -> bool {
    *v == 0
}

fn is_square_lattice(v: &LatticeKind) -> bool {
    matches!(v, LatticeKind::Square)
}

fn is_one(v: &u32) -> bool {
    *v == 1
}

fn is_auto_lookup(v: &NeighborLookup) -> bool {
    *v == NeighborLookup::Auto
}

/// How cell types are assigned to the equilibrated aggregate.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CellTyping {
    /// A uniformly random choice of exactly `round(dark_fraction · N)` dark cells.
    #[default]
    Random,
    /// The cells whose centroids lie nearest `light_side` are light, the rest dark, with
    /// the same exact count of dark cells.
    ByPosition,
}

/// A side of the aggregate (lattice row 0 is the top).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Side {
    /// Smallest row index.
    #[default]
    Top,
    /// Largest row index.
    Bottom,
    /// Smallest column index.
    Left,
    /// Largest column index.
    Right,
    /// Smallest layer index (3D only).
    Front,
    /// Largest layer index (3D only).
    Back,
}

impl Side {
    /// Whether the side exists only on a 3D lattice.
    pub fn is_3d_only(self) -> bool {
        matches!(self, Side::Front | Side::Back)
    }
}

/// How copy attempts choose their target sites.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Sweep {
    /// Every target drawn uniformly among all sites, with replacement.
    #[default]
    Random,
    /// Every site once per pass of `width · height · depth` attempts, in an order
    /// reshuffled (Fisher–Yates) at the start of each pass.
    Permutation,
}

impl Sweep {
    fn is_random(&self) -> bool {
        *self == Sweep::Random
    }
}

fn is_zero(value: &f64) -> bool {
    *value == 0.0
}

fn is_default<T: Default + PartialEq>(value: &T) -> bool {
    *value == T::default()
}

/// Initial condition: a square aggregate of rectangular cells, equilibrated as a single
/// cell type, then randomly typed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct InitializationConfig {
    /// Number of cells in the aggregate.
    pub cell_count: u32,
    /// Exact fraction of cells assigned the first cell type after equilibration (the rest
    /// get the second); used with two cell types when `type_fractions` is not given.
    pub dark_fraction: f64,
    /// Fraction of cells of each type after equilibration (must sum to 1). Required with
    /// more than two cell types; with it, `dark_fraction` is ignored.
    #[serde(skip_serializing_if = "TypeMap::is_empty")]
    pub type_fractions: TypeMap<f64>,
    /// MCS of homotypic equilibration before the cells are typed.
    pub equilibration_mcs: u32,
    /// Type carried by every cell during equilibration (a declared type name; the
    /// default, `dark`, stands for the first type when no type is called `dark`).
    pub equilibration_cell_type: String,
    /// Temperature during equilibration; `None` uses the run's temperature.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub equilibration_temperature: Option<f64>,
    /// Area-constraint strength during equilibration; `None` uses the run's λ.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub equilibration_lambda_area: Option<f64>,
    /// Contact energies during equilibration; `None` uses the run's matrix.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub equilibration_adhesion_matrix: Option<AdhesionMatrix>,
    /// Relative jitter of the rectangle cut positions (0 = identical rectangles, 0.5 =
    /// maximal).
    pub size_jitter: f64,
    /// How cell types are assigned after equilibration.
    #[serde(skip_serializing_if = "is_default")]
    pub typing: CellTyping,
    /// Side of the aggregate that receives the light cells when `typing` is
    /// `by_position`.
    #[serde(skip_serializing_if = "is_default")]
    pub light_side: Side,
    /// Rectangle tiled with the initial cells; `None` tiles a square of side
    /// `round(√(N·A))` centred in the lattice.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub region: Option<Region>,
    /// A CompuCell3D PIF file (path relative to the project file) that gives the initial
    /// cells and their types. With it, the tiling, the equilibration and the typing are
    /// skipped (`cell_count`, `region`, the fractions and `equilibration_*` are not used).
    /// The file is read by the caller: see [`crate::pif`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pif: Option<String>,
    /// A generated initial condition of rods and small cubic cells (see
    /// [`ScatterConfig`]). Like `pif`, it gives the cells and their types: the tiling,
    /// the equilibration and the typing are skipped.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scatter: Option<ScatterConfig>,
    /// A box filled with equal square (cubic) cells on a regular pitch, their types
    /// cycling through a list (CompuCell3D's `UniformInitializer`). Like `pif`, it gives
    /// the cells and their types.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub uniform: Option<UniformInitializerConfig>,
}

/// A box filled with cells of `width` sites per axis, `gap` sites apart, whose types
/// cycle through `types` (CompuCell3D's `UniformInitializer`). Cells are laid out from
/// the lower corner of the region, x fastest, and one is placed only where it fits
/// inside the region.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct UniformInitializerConfig {
    /// The box filled; `None` fills the lattice.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub region: Option<Region>,
    /// Side of each cell (sites).
    pub width: u32,
    /// Sites left to the medium between two cells.
    pub gap: u32,
    /// Cell types, cycling in list order.
    pub types: Vec<String>,
    /// Whether the cycled types are shuffled over the cells (seeded), keeping the count
    /// of each exactly as the cycle gives it but scattering them.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub shuffle: bool,
}

impl InitializationConfig {
    /// Whether the initial cells and their types are given (by a PIF file or a scatter
    /// block) rather than tiled, equilibrated and typed.
    pub fn is_given(&self) -> bool {
        self.pif.is_some() || self.scatter.is_some() || self.uniform.is_some()
    }

    /// How the initial condition is made: `pif`, `scatter` or `tiling`.
    pub fn kind(&self) -> &'static str {
        if self.pif.is_some() {
            "pif"
        } else if self.scatter.is_some() {
            "scatter"
        } else if self.uniform.is_some() {
            "uniform"
        } else {
            "tiling"
        }
    }

    /// The number of cells asked for: the scattered cells and rods, or `cell_count`
    /// (a PIF file gives its own cells).
    pub fn planned_cells(&self) -> usize {
        if self.uniform.is_some() {
            // Set by the initializer from the lattice: `UniformInitializerConfig`.
            return 0;
        }
        match &self.scatter {
            Some(s) => {
                // Grid boxes left out by `only`/`except` get no cell.
                s.cells
                    .iter()
                    .map(|g| (0..g.count).filter(|&k| g.places(k)).count())
                    .sum::<usize>()
                    + s.rods.as_ref().map_or(0, |r| r.count as usize)
            }
            None => self.cell_count as usize,
        }
    }
}

/// When a run ends and when it is measured.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ProtocolConfig {
    /// Length of the run in MCS (after the initial condition is built).
    pub simulation_mcs: u64,
    /// Zero-temperature annealing MCS applied to a copy of the state before it is measured
    /// or saved as an annealed snapshot (0 = measure the raw state).
    pub annealing_mcs: u32,
    /// Times (MCS) at which full lattice snapshots are saved.
    pub snapshot_mcs: Vec<u64>,
    /// Logarithmically spaced measurement times per decade of MCS (0 = none).
    pub samples_per_decade: u32,
    /// Additional linear sampling interval in MCS (0 = none).
    pub sample_interval_mcs: u64,
}

impl Default for SimulationConfig {
    /// 400 cells of area 40 on a 200 × 200 periodic lattice with the Moore neighbourhood,
    /// T = 10, λ = 1, 16 attempts per site per MCS, 400 MCS of homotypic equilibration and
    /// the contact energies of [`AdhesionMatrix::default`] (dark cells most cohesive).
    fn default() -> Self {
        Self {
            width: 200,
            height: 200,
            depth: 1,
            boundary_condition: Boundaries::uniform(BoundaryCondition::Periodic),
            lattice: LatticeKind::default(),
            neighborhood: Neighborhood::Moore,
            neighbor_order: None,
            proposal_neighbor_order: None,
            neighbor_lookup: NeighborLookup::Auto,
            seed: 42,
            temperature: 10.0,
            lambda_area: 1.0,
            target_cell_area: 40,
            target_cell_area_dark: None,
            target_cell_area_light: None,
            target_cell_areas: TypeMap::new(),
            cell_types: default_type_names(),
            adhesion_matrix: AdhesionMatrix::default(),
            attempts_per_site_per_mcs: 16,
            sweep: Sweep::Random,
            medium_nucleation_probability: 0.0,
            initialization: InitializationConfig::default(),
            morphogenesis: None,
            surface_constraint: None,
            temperature_by_type: TypeValues::new(),
            volume_constraint: None,
            death: TypeMap::new(),
            apoptosis: Vec::new(),
            fields: Vec::new(),
            cell_behaviour: None,
            links: None,
            chemotaxis: Vec::new(),
            frozen: Vec::new(),
            persistence: None,
            dendrites: None,
            turnover: None,
            desensitization: None,
            act: Vec::new(),
            connectivity: Vec::new(),
            connectivity_penalty: 0.0,
            connectivity_strict: false,
            connectivity_exact: false,
            connectivity_faces: false,
            kinetics: None,
            proliferation: None,
        }
    }
}

impl UniformInitializerConfig {
    /// The region filled, given the lattice (`region` or the whole lattice).
    pub fn region(&self, width: u32, height: u32, depth: u32) -> Region {
        self.region.unwrap_or(Region {
            x: 0,
            y: 0,
            width,
            height,
            z: 0,
            depth,
        })
    }

    /// Lower corners of the cells in the region, x fastest, as offsets from its corner.
    pub fn corners(&self, region: Region, three_d: bool) -> Vec<[u32; 3]> {
        let pitch = self.width + self.gap;
        let count = |extent: u32| -> u32 {
            if extent < self.width {
                0
            } else {
                (extent - self.width) / pitch + 1
            }
        };
        let (nx, ny) = (count(region.width), count(region.height));
        let nz = if three_d { count(region.layers()) } else { 1 };
        let mut out = Vec::with_capacity((nx * ny * nz) as usize);
        for z in 0..nz {
            for y in 0..ny {
                for x in 0..nx {
                    out.push([x * pitch, y * pitch, z * pitch]);
                }
            }
        }
        out
    }

    /// Number of cells it places on a lattice of these dimensions.
    pub fn cell_count(&self, width: u32, height: u32, depth: u32) -> usize {
        let region = self.region(width, height, depth);
        self.corners(region, depth > 1).len()
    }
}

impl Default for InitializationConfig {
    fn default() -> Self {
        Self {
            cell_count: 400,
            dark_fraction: 0.5,
            type_fractions: TypeMap::new(),
            equilibration_mcs: 400,
            equilibration_cell_type: DEFAULT_EQUILIBRATION_TYPE.to_owned(),
            equilibration_temperature: None,
            equilibration_lambda_area: None,
            equilibration_adhesion_matrix: None,
            size_jitter: 0.25,
            typing: CellTyping::Random,
            light_side: Side::Top,
            region: None,
            pif: None,
            scatter: None,
            uniform: None,
        }
    }
}

impl Default for ProtocolConfig {
    /// 10 000 MCS, measured 20 times per decade after 2 annealing MCS, with snapshots at
    /// 0, 1, 100, 1000, 4000 and 10 000 MCS.
    fn default() -> Self {
        Self {
            simulation_mcs: 10_000,
            annealing_mcs: 2,
            snapshot_mcs: vec![0, 1, 100, 1000, 4000, 10_000],
            samples_per_decade: 20,
            sample_interval_mcs: 0,
        }
    }
}

impl SimulationConfig {
    /// Attempts that make up one MCS: `attempts_per_site_per_mcs × sites`.
    pub fn attempts_per_mcs(&self) -> u64 {
        self.attempts_per_site_per_mcs as u64 * self.geometry().len() as u64
    }

    /// The declared cell types.
    pub fn types(&self) -> CellTypes {
        CellTypes::new(self.cell_types.clone())
    }

    /// Target area of cells of type `cell_type` (0 for the medium, which has none).
    pub fn target_area(&self, cell_type: CellType) -> u32 {
        if cell_type == CellType::Medium {
            return 0;
        }
        let types = self.types();
        let name = types.name(cell_type);
        let legacy = match name {
            "dark" => self.target_cell_area_dark,
            "light" => self.target_cell_area_light,
            _ => None,
        };
        legacy
            .or_else(|| {
                self.target_cell_areas
                    .entries()
                    .iter()
                    .find(|(n, _)| n == name)
                    .map(|&(_, a)| a)
            })
            .unwrap_or(self.target_cell_area)
    }

    /// Target areas indexed by [`CellType::index`] (0 for the medium and undeclared
    /// indices).
    pub fn target_areas(&self) -> [u32; CellType::MAX] {
        let mut out = [0; CellType::MAX];
        for t in self.types().biological() {
            out[t.index()] = self.target_area(t);
        }
        out
    }

    /// Fraction of cells given each type after equilibration, in type order: the
    /// `type_fractions`, or `dark_fraction` and its complement with two types.
    pub fn type_fraction_list(&self) -> Vec<f64> {
        let init = &self.initialization;
        let types = self.types();
        if !init.type_fractions.is_empty() {
            return types
                .names()
                .iter()
                .map(|n| init.type_fractions.get(n))
                .collect();
        }
        match types.len() {
            1 => vec![1.0],
            _ => vec![init.dark_fraction, 1.0 - init.dark_fraction],
        }
    }

    /// The type every cell carries during equilibration (the first type if the name is
    /// not declared, which validation rejects).
    ///
    /// The default name, `dark`, stands for the first declared type when no type is
    /// called `dark`.
    pub fn equilibration_type(&self) -> CellType {
        self.types()
            .id(&self.initialization.equilibration_cell_type)
            .unwrap_or(CellType::Dark)
    }

    /// Lists every declared type in each per-type map, in declaration order, so a saved
    /// project shows every value. Never changes a run.
    pub fn normalize(&mut self) {
        let types = self.types();
        if types
            .id(&self.initialization.equilibration_cell_type)
            .is_none()
            && self.initialization.equilibration_cell_type == DEFAULT_EQUILIBRATION_TYPE
        {
            self.initialization.equilibration_cell_type = types.names()[0].clone();
        }
        if let Some(m) = &mut self.morphogenesis {
            m.normalize(&types);
        }
        if let Some(s) = &mut self.surface_constraint {
            s.target.normalize(&types);
            s.from_volume.normalize(&types);
        }
        if let Some(v) = &mut self.volume_constraint {
            v.lambda.normalize(&types);
        }
        if !self.initialization.type_fractions.is_empty() {
            self.initialization.type_fractions.normalize(&types);
        }
    }

    /// Side length (sites) of the initial square aggregate: `round(√(N·A))`, with A the
    /// target area of the equilibration cell type; in 3D the cube of side
    /// `round(∛(N·V))`.
    pub fn aggregate_side(&self) -> u32 {
        let target = self.target_area(self.equilibration_type());
        let area = self.initialization.cell_count as f64 * target as f64;
        let side = if self.is_3d() {
            area.cbrt()
        } else {
            area.sqrt()
        };
        side.round().max(1.0) as u32
    }

    /// The rectangle `(x, y, width, height)` tiled by the initial cells: the configured
    /// `region`, or the centred square of side [`SimulationConfig::aggregate_side`] (a
    /// centred cube in 3D).
    pub fn aggregate_rect(&self) -> Region {
        if let Some(region) = self.initialization.region {
            return region;
        }
        let side = self.aggregate_side();
        let (z, depth) = if self.is_3d() {
            (self.depth.saturating_sub(side) / 2, side)
        } else {
            (0, 0)
        };
        Region {
            x: self.width.saturating_sub(side) / 2,
            y: self.height.saturating_sub(side) / 2,
            width: side,
            height: side,
            z,
            depth,
        }
    }

    /// The lattice size as text: `WxH`, or `WxHxD` in 3D.
    pub fn size_label(&self) -> String {
        if self.is_3d() {
            format!("{}x{}x{}", self.width, self.height, self.depth)
        } else {
            format!("{}x{}", self.width, self.height)
        }
    }

    /// Whether the lattice is 3D (`depth > 1`).
    pub fn is_3d(&self) -> bool {
        self.depth > 1
    }

    /// The lattice geometry.
    pub fn geometry(&self) -> Geometry {
        Geometry::new(self.width, self.height, self.depth, self.boundary_condition)
            .on(self.lattice)
    }

    /// Neighbour order of the bonds.
    pub fn bond_order(&self) -> u32 {
        self.neighbor_order.unwrap_or(self.neighborhood.order())
    }

    /// Neighbour order of copy proposals.
    pub fn proposal_order(&self) -> u32 {
        self.proposal_neighbor_order.unwrap_or(self.bond_order())
    }

    /// Checks every parameter; returns the first violation found.
    pub fn validate(&self) -> Result<()> {
        if self.width < 3 || self.height < 3 {
            return Err(SimulationError::invalid(
                "width/height",
                "lattice must be at least 3×3",
            ));
        }
        if self.lattice == LatticeKind::Hexagonal {
            if self.depth > 1 {
                return Err(SimulationError::invalid(
                    "lattice",
                    "the hexagonal lattice is 2D only (depth must be 1)",
                ));
            }
            if self.boundary_condition.y == BoundaryCondition::Periodic && self.height % 2 != 0 {
                return Err(SimulationError::invalid(
                    "height",
                    "a hexagonal lattice that wraps in y needs an even height, so that the \
                     rows keep alternating across the seam",
                ));
            }
        }
        if self.depth == 0 || self.depth == 2 {
            return Err(SimulationError::invalid(
                "depth",
                "must be 1 (2D) or at least 3 (3D)",
            ));
        }
        let sites = self.width as u64 * self.height as u64 * self.depth as u64;
        if sites > MAX_SITES {
            return Err(SimulationError::invalid(
                "width/height/depth",
                format!("lattice has {sites} sites; the maximum is {MAX_SITES}"),
            ));
        }
        let max_order = if self.is_3d() {
            MAX_ORDER_3D
        } else {
            MAX_ORDER_2D
        };
        if !(1..=max_order).contains(&self.bond_order()) {
            return Err(SimulationError::invalid(
                "neighbor_order",
                format!(
                    "must lie in [1, {max_order}] on a {}D lattice",
                    if self.is_3d() { 3 } else { 2 }
                ),
            ));
        }
        if !(1..=self.bond_order()).contains(&self.proposal_order()) {
            return Err(SimulationError::invalid(
                "proposal_neighbor_order",
                format!("must lie in [1, {}] (the bond order)", self.bond_order()),
            ));
        }
        if self.seed > MAX_SEED {
            return Err(SimulationError::invalid(
                "seed",
                format!("must be at most 2^53 − 1 = {MAX_SEED}"),
            ));
        }
        validate_temperature(self.temperature)?;
        validate_lambda(self.lambda_area)?;
        for (field, area) in [
            ("target_cell_area", Some(self.target_cell_area)),
            ("target_cell_area_dark", self.target_cell_area_dark),
            ("target_cell_area_light", self.target_cell_area_light),
        ] {
            if area == Some(0) {
                return Err(SimulationError::invalid(field, "must be at least 1"));
            }
        }
        self.validate_types()?;
        self.adhesion_matrix
            .validate_size(self.cell_types.len() + 1)?;
        if !(0.0..1.0).contains(&self.medium_nucleation_probability) {
            return Err(SimulationError::invalid(
                "medium_nucleation_probability",
                "must lie in [0, 1)",
            ));
        }
        if self.attempts_per_site_per_mcs == 0 {
            return Err(SimulationError::invalid(
                "attempts_per_site_per_mcs",
                "must be at least 1",
            ));
        }
        self.validate_initialization()?;
        if let Some(morphogenesis) = &self.morphogenesis {
            morphogenesis.validate(self)?;
        }
        if let Some(surface) = &self.surface_constraint {
            if !(surface.lambda.is_finite() && surface.lambda >= 0.0) {
                return Err(SimulationError::invalid(
                    "surface_constraint.lambda",
                    "must be a finite number ≥ 0",
                ));
            }
            surface
                .target
                .validate("surface_constraint.target", true, &self.types())?;
            surface.lambda_by_type.validate(
                "surface_constraint.lambda_by_type",
                true,
                &self.types(),
            )?;
            surface
                .from_volume
                .validate("surface_constraint.from_volume", true, &self.types())?;
            if let Some(order) = surface.neighbor_order
                && !(1..=self.bond_order()).contains(&order)
            {
                return Err(SimulationError::invalid(
                    "surface_constraint.neighbor_order",
                    format!("must lie in [1, {}] (the bond order)", self.bond_order()),
                ));
            }
        }
        self.validate_biology()
    }

    /// The number of cells the initial condition places (a PIF file gives its own).
    pub fn planned_cell_count(&self) -> usize {
        match &self.initialization.uniform {
            Some(u) => u.cell_count(self.width, self.height, self.depth),
            None => self.initialization.planned_cells(),
        }
    }

    /// Whether a biology block (other than morphogenesis and the surface constraint) is
    /// present.
    pub(crate) fn has_biology(&self) -> bool {
        !self.temperature_by_type.is_empty()
            || self.volume_constraint.is_some()
            || !self.death.is_empty()
            || !self.apoptosis.is_empty()
            || !self.fields.is_empty()
            || self.cell_behaviour.is_some()
            || self.links.is_some()
            || !self.chemotaxis.is_empty()
            || !self.frozen.is_empty()
            || self.persistence.is_some()
            || self.dendrites.is_some()
            || self.turnover.is_some()
            || self.desensitization.is_some()
            || !self.act.is_empty()
            || !self.connectivity.is_empty()
            || self.proliferation.is_some()
    }

    /// The core area term's λ: 0 when the volume constraint replaces it.
    pub(crate) fn core_lambda_area(&self) -> f64 {
        if self.volume_constraint.is_some() {
            0.0
        } else {
            self.lambda_area
        }
    }

    fn validate_biology(&self) -> Result<()> {
        let types = self.types();
        if self.has_biology() && self.morphogenesis.is_some() {
            return Err(SimulationError::invalid(
                "morphogenesis",
                "cannot be combined with temperature_by_type, volume_constraint, death, frozen, \
                 apoptosis, fields, cell_behaviour, links or chemotaxis",
            ));
        }
        self.temperature_by_type
            .validate("temperature_by_type", true, &types)?;
        for (k, field) in self.fields.iter().enumerate() {
            field.validate(k, self)?;
            if self.fields[..k].iter().any(|f| f.name == field.name) {
                return Err(SimulationError::invalid(
                    format!("fields[{k}].name"),
                    format!("`{}` is used twice", field.name),
                ));
            }
        }
        if let Some(v) = &self.volume_constraint {
            v.lambda
                .validate("volume_constraint.lambda", true, &types)?;
        }
        if let Some(behaviour) = &self.cell_behaviour {
            behaviour.validate(self)?;
        }
        if let Some(k) = &self.kinetics {
            k.validate(self)?;
        }
        if let Some(p) = &self.proliferation {
            p.validate(self)?;
        }
        if let Some(links) = &self.links {
            links.validate(self)?;
        }
        for (k, rule) in self.chemotaxis.iter().enumerate() {
            rule.validate(k, self)?;
        }
        self.death.check_names("death", &types)?;
        for (name, rule) in self.death.entries() {
            rule.validate(&format!("death.{name}"))?;
        }
        if !self.death.is_empty() && self.volume_constraint.is_none() {
            return Err(SimulationError::invalid(
                "death",
                "needs volume_constraint: dying cells lose target volume",
            ));
        }
        for (k, rule) in self.apoptosis.iter().enumerate() {
            let field = format!("apoptosis[{k}]");
            for name in [&rule.from, &rule.to] {
                if resolve(&types, &field, name)? == 0 {
                    return Err(SimulationError::invalid(field, "the medium cannot die"));
                }
            }
            if self.is_dying(&rule.from) {
                return Err(SimulationError::invalid(
                    format!("{field}.from"),
                    "a dying type never changes type",
                ));
            }
            finite_non_negative(&format!("{field}.probability"), rule.probability)?;
            if rule.probability > 1.0 {
                return Err(SimulationError::invalid(
                    format!("{field}.probability"),
                    "must lie in [0, 1]",
                ));
            }
        }
        crate::motility::validate(self)
    }

    /// Whether `name` is a dying type.
    pub(crate) fn is_dying(&self, name: &str) -> bool {
        self.death.entries().iter().any(|(n, _)| n == name)
    }

    fn validate_types(&self) -> Result<()> {
        let names = &self.cell_types;
        if names.is_empty() || names.len() >= CellType::MAX {
            return Err(SimulationError::invalid(
                "cell_types",
                format!("must list 1 to {} cell types", CellType::MAX - 1),
            ));
        }
        for (i, name) in names.iter().enumerate() {
            let ok = !name.is_empty()
                && name.len() <= MAX_TYPE_NAME
                && name
                    .chars()
                    .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
                && name != "medium";
            if !ok {
                return Err(SimulationError::invalid(
                    "cell_types",
                    format!(
                        "`{name}`: names use a–z, 0–9 and _ (at most {MAX_TYPE_NAME} characters) and cannot be `medium`"
                    ),
                ));
            }
            if names[..i].contains(name) {
                return Err(SimulationError::invalid(
                    "cell_types",
                    format!("`{name}` is listed twice"),
                ));
            }
        }
        let types = self.types();
        for (field, area) in [
            ("target_cell_area_dark", self.target_cell_area_dark),
            ("target_cell_area_light", self.target_cell_area_light),
        ] {
            let name = field.trim_start_matches("target_cell_area_");
            if area.is_some() && types.id(name).is_none() {
                return Err(SimulationError::invalid(
                    field,
                    format!("there is no `{name}` cell type; use target_cell_areas"),
                ));
            }
        }
        self.target_cell_areas
            .check_names("target_cell_areas", &types)?;
        if self
            .target_cell_areas
            .entries()
            .iter()
            .any(|&(_, a)| a == 0)
        {
            return Err(SimulationError::invalid(
                "target_cell_areas",
                "must be at least 1",
            ));
        }
        Ok(())
    }

    fn validate_initialization(&self) -> Result<()> {
        let init = &self.initialization;
        if init.cell_count == 0 {
            return Err(SimulationError::invalid(
                "initialization.cell_count",
                "must be at least 1",
            ));
        }
        if !(0.0..=1.0).contains(&init.dark_fraction) {
            return Err(SimulationError::invalid(
                "initialization.dark_fraction",
                "must lie in [0, 1]",
            ));
        }
        if let Some(t) = init.equilibration_temperature {
            validate_temperature(t).map_err(|_| {
                SimulationError::invalid(
                    "initialization.equilibration_temperature",
                    "must be a finite number ≥ 0",
                )
            })?;
        }
        if let Some(l) = init.equilibration_lambda_area {
            validate_lambda(l).map_err(|_| {
                SimulationError::invalid(
                    "initialization.equilibration_lambda_area",
                    "must be a finite number ≥ 0",
                )
            })?;
        }
        if let Some(m) = &init.equilibration_adhesion_matrix {
            m.validate_size(self.cell_types.len() + 1).map_err(|e| {
                SimulationError::invalid(
                    "initialization.equilibration_adhesion_matrix",
                    e.to_string(),
                )
            })?;
        }
        let types = self.types();
        if types.id(&init.equilibration_cell_type).is_none()
            && init.equilibration_cell_type != DEFAULT_EQUILIBRATION_TYPE
        {
            return Err(SimulationError::invalid(
                "initialization.equilibration_cell_type",
                format!(
                    "must be one of the cell types ({})",
                    types.names().join(", ")
                ),
            ));
        }
        if init.type_fractions.is_empty() {
            if types.len() > 2 && !init.is_given() {
                return Err(SimulationError::invalid(
                    "initialization.type_fractions",
                    "is required with more than two cell types",
                ));
            }
        } else {
            init.type_fractions
                .validate("initialization.type_fractions", true, &types)?;
            let sum: f64 = init.type_fractions.entries().iter().map(|(_, f)| f).sum();
            if (sum - 1.0).abs() > 1e-9 {
                return Err(SimulationError::invalid(
                    "initialization.type_fractions",
                    format!("must sum to 1 (they sum to {sum})"),
                ));
            }
        }
        if init.typing == CellTyping::ByPosition && types.len() != 2 {
            return Err(SimulationError::invalid(
                "initialization.typing",
                "`by_position` needs exactly two cell types",
            ));
        }
        if init.light_side.is_3d_only() && !self.is_3d() {
            return Err(SimulationError::invalid(
                "initialization.light_side",
                "`front` and `back` exist only on 3D lattices",
            ));
        }
        if !(0.0..=0.5).contains(&init.size_jitter) {
            return Err(SimulationError::invalid(
                "initialization.size_jitter",
                "must lie in [0, 0.5]",
            ));
        }
        if let Some(pif) = &init.pif {
            if pif.trim().is_empty() {
                return Err(SimulationError::invalid(
                    "initialization.pif",
                    "must name a file",
                ));
            }
            // The cells come from the file; it is checked when it is read.
            return Ok(());
        }
        if init.scatter.is_some() {
            // Checked with the other immune-cell blocks (`motility::validate`).
            return Ok(());
        }
        if let Some(u) = &init.uniform {
            let region = u.region.unwrap_or(Region {
                x: 0,
                y: 0,
                width: self.width,
                height: self.height,
                z: 0,
                depth: self.depth,
            });
            if self.is_3d() {
                self.validate_region_3d(region, "initialization.uniform.region")?;
            } else {
                self.validate_region(region)?;
            }
            if u.width == 0 {
                return Err(SimulationError::invalid(
                    "initialization.uniform.width",
                    "must be at least 1",
                ));
            }
            if u.types.is_empty() {
                return Err(SimulationError::invalid(
                    "initialization.uniform.types",
                    "must list at least one type",
                ));
            }
            for name in &u.types {
                if types.id(name).is_none() {
                    return Err(SimulationError::invalid(
                        "initialization.uniform.types",
                        format!("`{name}` is not one of ({})", types.names().join(", ")),
                    ));
                }
            }
            if u.cell_count(self.width, self.height, self.depth) == 0 {
                return Err(SimulationError::invalid(
                    "initialization.uniform",
                    "the region holds no cell of this width",
                ));
            }
            return Ok(());
        }
        if let Some(region) = init.region {
            return self.validate_region(region);
        }
        if self.is_3d() {
            return self.validate_region_3d(self.aggregate_rect(), "initialization.cell_count");
        }
        let side = self.aggregate_side();
        let rows = crate::initialization::row_count(init.cell_count);
        let max_per_row = init.cell_count.div_ceil(rows);
        if side < max_per_row || side < rows {
            return Err(SimulationError::invalid(
                "target_cell_area",
                "too small to tile the initial aggregate with rectangles of at least one site",
            ));
        }
        if side + 2 > self.width.min(self.height) {
            return Err(SimulationError::invalid(
                "initialization.cell_count",
                format!(
                    "the initial {side}×{side} aggregate does not fit in a {}×{} lattice with a medium margin",
                    self.width, self.height
                ),
            ));
        }
        Ok(())
    }
}

impl SimulationConfig {
    /// A 3D aggregate box must lie inside the lattice, with a medium margin when it is the
    /// default cube, and be large enough for one site per cell in every slab, row and
    /// column.
    fn validate_region_3d(&self, region: Region, field: &str) -> Result<()> {
        let n = self.initialization.cell_count;
        if region.width == 0 || region.height == 0 || region.depth == 0 {
            return Err(SimulationError::invalid(
                field,
                "width, height and depth must be at least 1",
            ));
        }
        let margin = if self.initialization.region.is_some() {
            0
        } else {
            1
        };
        let fits = |start: u32, len: u32, size: u32| {
            start >= margin && start as u64 + len as u64 + margin as u64 <= size as u64
        };
        if !(fits(region.x, region.width, self.width)
            && fits(region.y, region.height, self.height)
            && fits(region.z, region.depth, self.depth))
        {
            return Err(SimulationError::invalid(
                field,
                format!(
                    "the initial {}×{}×{} aggregate does not fit in the {}×{}×{} lattice{}",
                    region.width,
                    region.height,
                    region.depth,
                    self.width,
                    self.height,
                    self.depth,
                    if margin > 0 {
                        " with a medium margin"
                    } else {
                        ""
                    }
                ),
            ));
        }
        if !crate::initialization::box_tiling_fits(n, region) {
            return Err(SimulationError::invalid(
                field,
                format!("too small to tile {n} cells with boxes of at least one site"),
            ));
        }
        Ok(())
    }

    fn validate_region(&self, region: Region) -> Result<()> {
        let field = "initialization.region";
        if self.is_3d() {
            return self.validate_region_3d(region, field);
        }
        if region.depth > 1 || region.z > 0 {
            return Err(SimulationError::invalid(
                field,
                "z and depth apply only to 3D lattices",
            ));
        }
        if region.width == 0 || region.height == 0 {
            return Err(SimulationError::invalid(
                field,
                "width and height must be at least 1",
            ));
        }
        if region.x as u64 + region.width as u64 > self.width as u64
            || region.y as u64 + region.height as u64 > self.height as u64
        {
            return Err(SimulationError::invalid(
                field,
                "must lie inside the lattice",
            ));
        }
        let n = self.initialization.cell_count;
        let rows = crate::initialization::region_row_count(n, region);
        if n.div_ceil(rows) > region.width {
            return Err(SimulationError::invalid(
                field,
                format!("too small to tile {n} cells with rectangles of at least one site"),
            ));
        }
        Ok(())
    }
}

/// Validates a temperature value.
pub fn validate_temperature(temperature: f64) -> Result<()> {
    if !temperature.is_finite() || temperature < 0.0 {
        return Err(SimulationError::invalid(
            "temperature",
            "must be a finite number ≥ 0",
        ));
    }
    Ok(())
}

/// Validates an area-constraint strength.
pub fn validate_lambda(lambda: f64) -> Result<()> {
    if !lambda.is_finite() || lambda < 0.0 {
        return Err(SimulationError::invalid(
            "lambda_area",
            "must be a finite number ≥ 0",
        ));
    }
    Ok(())
}

impl ProtocolConfig {
    /// Checks the protocol.
    pub fn validate(&self) -> Result<()> {
        if self.simulation_mcs == 0 {
            return Err(SimulationError::invalid(
                "simulation_mcs",
                "must be at least 1",
            ));
        }
        if let Some(&t) = self.snapshot_mcs.iter().find(|&&t| t > self.simulation_mcs) {
            return Err(SimulationError::invalid(
                "snapshot_mcs",
                format!("snapshot time {t} exceeds simulation_mcs"),
            ));
        }
        if self.samples_per_decade == 0 && self.sample_interval_mcs == 0 {
            return Err(SimulationError::invalid(
                "samples_per_decade",
                "at least one of samples_per_decade and sample_interval_mcs must be positive",
            ));
        }
        Ok(())
    }

    /// Sorted, de-duplicated measurement times in MCS: 0, the logarithmic grid
    /// `round(10^(k / samples_per_decade))`, multiples of `sample_interval_mcs`, every
    /// snapshot time and `simulation_mcs`.
    pub fn sample_times(&self) -> Vec<u64> {
        let end = self.simulation_mcs;
        let mut times = vec![0, end];
        if self.samples_per_decade > 0 {
            let mut k = 0u32;
            loop {
                let t = 10f64
                    .powf(k as f64 / self.samples_per_decade as f64)
                    .round() as u64;
                if t > end {
                    break;
                }
                times.push(t);
                k += 1;
            }
        }
        if self.sample_interval_mcs > 0 {
            times.extend((0..=end).step_by(self.sample_interval_mcs as usize));
        }
        times.extend(self.snapshot_mcs.iter().copied().filter(|&t| t <= end));
        times.sort_unstable();
        times.dedup();
        times
    }
}

#[cfg(test)]
#[allow(clippy::field_reassign_with_default)]
mod tests {
    use super::*;

    #[test]
    fn defaults_validate() {
        SimulationConfig::default().validate().unwrap();
        ProtocolConfig::default().validate().unwrap();
    }

    #[test]
    fn attempts_per_mcs_scales_with_sites() {
        let c = SimulationConfig::default();
        assert_eq!(c.attempts_per_mcs(), 16 * 200 * 200);
    }

    #[test]
    fn rejects_invalid_values() {
        let base = SimulationConfig::default();
        type Mutation = Box<dyn Fn(&mut SimulationConfig)>;
        let cases: Vec<Mutation> = vec![
            Box::new(|c| c.temperature = -1.0),
            Box::new(|c| c.temperature = f64::NAN),
            Box::new(|c| c.lambda_area = f64::INFINITY),
            Box::new(|c| c.width = 2),
            Box::new(|c| c.target_cell_area = 0),
            Box::new(|c| c.attempts_per_site_per_mcs = 0),
            Box::new(|c| c.initialization.dark_fraction = 1.5),
            Box::new(|c| c.initialization.cell_count = 0),
            Box::new(|c| c.initialization.cell_count = 5000),
            Box::new(|c| c.initialization.equilibration_cell_type = "medium".to_owned()),
            Box::new(|c| c.initialization.size_jitter = 0.7),
            Box::new(|c| c.seed = MAX_SEED + 1),
            Box::new(|c| c.width = 400_000),
        ];
        for (i, mutate) in cases.iter().enumerate() {
            let mut c = base.clone();
            mutate(&mut c);
            assert!(c.validate().is_err(), "case {i} should be rejected");
        }
    }

    #[test]
    fn sample_times_are_sorted_unique_and_cover_snapshots() {
        let p = ProtocolConfig::default();
        let t = p.sample_times();
        assert_eq!(t.first(), Some(&0));
        assert_eq!(t.last(), Some(&10_000));
        assert!(t.windows(2).all(|w| w[0] < w[1]));
        for s in &p.snapshot_mcs {
            assert!(t.contains(s));
        }
        // 20 per decade over four decades, rounded and de-duplicated near t = 1.
        let in_window = t.iter().filter(|&&x| (5..=4000).contains(&x)).count();
        assert!(in_window > 50, "{in_window} samples between 5 and 4000 MCS");
    }

    #[test]
    fn protocol_validation() {
        let mut p = ProtocolConfig::default();
        p.snapshot_mcs.push(20_000);
        assert!(p.validate().is_err());
        let mut p = ProtocolConfig::default();
        p.samples_per_decade = 0;
        assert!(p.validate().is_err());
        p.sample_interval_mcs = 100;
        p.validate().unwrap();
    }
}
