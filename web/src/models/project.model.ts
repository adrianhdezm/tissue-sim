/** The project file: the TypeScript mirror of the Rust configuration and measurement types (serde JSON). */

export type Neighborhood = 'moore' | 'von_neumann';

export type BoundaryCondition = 'periodic' | 'non_periodic';

/** The lattice: a square grid, or CompuCell3D's 2D hexagonal one (six neighbours). */
export type LatticeKind = 'square' | 'hexagonal';

/** Boundary conditions per axis (the engine writes one value when all three agree). */
export interface AxisBoundaries {
  x: BoundaryCondition;
  y: BoundaryCondition;
  z: BoundaryCondition;
}

export type CellTypeName = 'medium' | 'dark' | 'light';

/** Mirror of `tissue_sim_core::SimulationConfig`. */
export interface SimulationConfig {
  width: number;
  height: number;
  /** Lattice layers; omitted or 1 is a 2D lattice, more makes it 3D. */
  depth?: number;
  boundary_condition: BoundaryCondition | AxisBoundaries;
  /** The lattice; omitted or `square` is the square grid. 2D only. */
  lattice?: LatticeKind;
  neighborhood: Neighborhood;
  /** Neighbour order of the bonds (1–4 in 2D, 1–5 in 3D); overrides `neighborhood`. */
  neighbor_order?: number;
  /** Neighbour order of copy proposals (at most the bond order). */
  proposal_neighbor_order?: number;
  /** Names of the cell types (default `dark`, `light`). */
  cell_types?: string[];
  seed: number;
  temperature: number;
  lambda_area: number;
  target_cell_area: number;
  /** Per-type target areas; omitted means `target_cell_area`. */
  target_cell_area_dark?: number;
  target_cell_area_light?: number;
  /** Rows/columns: medium, dark, light. */
  adhesion_matrix: number[][];
  attempts_per_site_per_mcs: number;
  /** Probability that an attempt proposes the medium spin (nucleation of vacancies). */
  medium_nucleation_probability?: number;
  initialization: {
    cell_count: number;
    dark_fraction: number;
    equilibration_mcs: number;
    equilibration_cell_type: CellTypeName;
    /** Equilibration overrides; omitted means the run's value. */
    equilibration_temperature?: number;
    equilibration_lambda_area?: number;
    equilibration_adhesion_matrix?: number[][];
    size_jitter: number;
    typing?: 'random' | 'by_position';
    light_side?: Side;
    /** Fraction of cells of each type (more than two types); overrides `dark_fraction`. */
    type_fractions?: Record<string, number>;
    /** Box tiled with the initial cells (`z`, `depth` in 3D); omitted means a centred square (cube). */
    region?: { x: number; y: number; z?: number; width: number; height: number; depth?: number };
    /** A CompuCell3D PIF file with the initial cells (command-line tool only). */
    pif?: string;
    /** A generated initial condition of rods and cubic cells. */
    scatter?: unknown;
  };
  /** Diffusing fields (biology extension); only what the form needs is typed. */
  fields?: { name: string; solver?: { kernel?: { order: number; coarse_grain: number }; explicit?: { steps_per_mcs: number } } }[];
  /** Multi-model morphogenesis extension (CompuCell); omitted for the plain model. */
  morphogenesis?: MorphogenesisConfig;
}

export type Side = 'top' | 'bottom' | 'left' | 'right' | 'front' | 'back';

/** A value per biological cell type. */
export interface TypeValues {
  dark?: number;
  light?: number;
}

/** Mirror of `tissue_sim_core::MorphogenesisConfig` (every block optional). */
export interface MorphogenesisConfig {
  proximal_side?: Side;
  domain?: { initial_length: number; growth_per_mcs?: number; start_mcs?: number };
  reaction_diffusion?: {
    grid_scale?: number;
    dx?: number;
    dt?: number;
    steps_per_mcs?: number;
    a?: number;
    b?: number;
    diffusion_activator?: number;
    diffusion_inhibitor?: number;
    /** `[from (sites from the proximal edge), γ]` pairs. */
    gamma?: [number, number][];
    initial_noise?: number;
    active_zone?: { length: number; apical_length?: number };
  };
  sam?: { secretion?: TypeValues; decay?: number };
  haptotaxis?: TypeValues;
  growth?: { doubling_mcs?: TypeValues; target_density?: number };
  differentiation?: { from?: CellTypeName; to?: CellTypeName; threshold?: number };
}

/** Continuous fields of the morphogenesis extension that the tissue view can show. */
export type FieldName = 'activator' | 'inhibitor' | 'sam';

/** Mirror of `tissue_sim_core::ProtocolConfig`. */
export interface ProtocolConfig {
  simulation_mcs: number;
  annealing_mcs: number;
  snapshot_mcs: number[];
  samples_per_decade: number;
  sample_interval_mcs: number;
}

/** Mirror of `tissue_sim_core::AnalysisConfig`. */
export interface AnalysisConfig {
  log_fits?: { range_mcs: [number, number]; columns: string[] };
  summary_mcs?: number[];
}

/** Mirror of `tissue_sim_core::Project`: the unit that is opened, saved and run. */
export interface Project {
  version: number;
  name: string;
  description?: string;
  reference?: string | null;
  simulation: SimulationConfig;
  protocol: ProtocolConfig;
  analysis?: AnalysisConfig;
}

/** Mirror of `tissue_sim_core::Measurements` (keys in CSV column order). */
export interface Measurements {
  mcs: number;
  attempts: number;
  accepted: number;
  acceptance_rate: number;
  annealing_mcs: number;
  temperature: number;
  lambda_area: number;
  energy_total: number;
  energy_adhesion: number;
  energy_area: number;
  active_cells: number;
  dark_cells: number;
  light_cells: number;
  disappeared_cells: number;
  mean_area: number;
  area_variance: number;
  mean_area_dark: number;
  mean_area_light: number;
  boundary_dark_dark: number;
  boundary_light_light: number;
  boundary_dark_light: number;
  boundary_dark_medium: number;
  boundary_light_medium: number;
  boundary_total: number;
  fraction_dark_dark: number;
  fraction_light_light: number;
  fraction_dark_light: number;
  fraction_dark_medium: number;
  fraction_light_medium: number;
  aggregate_area: number;
  aggregate_perimeter: number;
  interior_cells: number;
  mean_neighbors: number;
  neighbor_mu2: number;
  fragmented_cells: number;
  bonds_dark_dark: number;
  bonds_light_light: number;
  bonds_dark_light: number;
  bonds_dark_medium: number;
  bonds_light_medium: number;
  bonds_total: number;
  neighbor_mu3: number;
  neighbor_mu4: number;
  interior_cells_moore: number;
  mean_neighbors_moore: number;
  neighbor_mu2_moore: number;
  neighbor_mu3_moore: number;
  neighbor_mu4_moore: number;
}
