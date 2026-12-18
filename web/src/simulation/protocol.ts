/**
 * Typed message protocol between the main thread and the simulation worker, plus the
 * TypeScript mirror of the Rust configuration and measurement types (serde JSON).
 */

export type Neighborhood = 'moore' | 'von_neumann';
export type BoundaryCondition = 'periodic' | 'non_periodic';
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

/** Settings that only affect how the worker drives the engine (not saved in projects). */
export interface RunSettings {
  /** Target speed in MCS per wall-clock second; 0 = as fast as possible. */
  speedMcsPerSecond: number;
  /** Measure on a copy annealed for `protocol.annealing_mcs` at T = 0. */
  annealedStatistics: boolean;
}

/**
 * Lifecycle of a run: `initializing` builds the initial condition, `ready` waits at t = 0,
 * `running` ⇄ `paused`, and a run ends as `completed` (reached the protocol duration) or
 * `stopped` (ended by the user). An ended run cannot continue; starting again re-initialises.
 */
export type SimulationStatus =
  | 'loading'
  | 'initializing'
  | 'ready'
  | 'running'
  | 'paused'
  | 'stopped'
  | 'completed'
  | 'error';

// ---------------------------------------------------------------- commands (main → worker)

export type WorkerCommand =
  /** `pif`: the text of the PIF file named by `initialization.pif`, when it has one. */
  | { type: 'LOAD'; project: Project; settings: RunSettings; autoplay?: boolean; pif?: string }
  | { type: 'PLAY' }
  | { type: 'PAUSE' }
  | { type: 'STEP'; mcs: number }
  | { type: 'STOP' }
  | {
      type: 'UPDATE_PARAMETERS';
      temperature?: number;
      lambdaArea?: number;
      durationMcs?: number;
      settings?: Partial<RunSettings>;
    }
  | { type: 'SET_RECORD_INTERVAL'; intervalMcs: number }
  | { type: 'REQUEST_SNAPSHOT'; requestId: number; annealed: boolean }
  | { type: 'EXPORT_DATA'; requestId: number }
  | { type: 'PARSE_PROJECT'; requestId: number; text: string }
  | { type: 'SERIALIZE_PROJECT'; requestId: number; project: Project }
  | { type: 'CHECK_PROJECT'; requestId: number; project: Project; hasPif: boolean }
  | { type: 'CHECK_PIF'; requestId: number; simulation: SimulationConfig; text: string }
  | { type: 'FRAME_ACK' }
  /** 3D: which slices frames carry (clamped to the lattice). */
  | { type: 'SET_SLICE'; position: SlicePosition }
  /** 3D: the whole lattice, for the 3D view. */
  | { type: 'REQUEST_VOLUME'; requestId: number }
  | { type: 'DISPOSE' };

/** Slice positions in a 3D lattice: `z` picks the xy slice, `y` the xz and `x` the yz. */
export interface SlicePosition {
  x: number;
  y: number;
  z: number;
}

/**
 * The two side slices of a 3D frame (the frame's `lattice` is the xy slice at
 * `position.z`). Rows run along z: `xz` is width × depth, `yz` height × depth.
 */
export interface VolumeSlices {
  depth: number;
  position: SlicePosition;
  xz: Uint32Array;
  yz: Uint32Array;
  xzFields?: Partial<Record<FieldName, Float32Array>>;
  yzFields?: Partial<Record<FieldName, Float32Array>>;
}

/** The whole lattice of a 3D run, index `(z · height + y) · width + x`. */
export interface VolumePayload {
  requestId: number;
  lattice: Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
  depth: number;
  mcs: number;
}

// ---------------------------------------------------------------- responses (worker → main)

export interface FramePayload {
  /** Row-major cell ids (0 = medium). Transferred, not copied. */
  lattice: Uint32Array;
  /** Cell type code per id: 0 medium, 1 dark, 2 light. */
  cellTypes: Uint8Array;
  width: number;
  height: number;
  mcs: number;
  attempts: number;
  accepted: number;
  /** Copy attempts per wall-clock second over the recent window. */
  attemptsPerSecond: number;
  /** Wall-clock seconds spent computing since initialisation finished. */
  elapsedSeconds: number;
  /** Raw measurements of this frame, included at most a few times per second. */
  measurements: Measurements | null;
  initializing: boolean;
  /** FNV-1a digest of lattice, types and counters (identical across native and WASM). */
  stateHash: string;
  /** Morphogenesis fields sampled at every site (row-major); absent for plain projects. */
  fields?: Partial<Record<FieldName, Float32Array>>;
  /** 3D only: `lattice` and `fields` hold the xy slice; this holds the other two. */
  volume?: VolumeSlices;
}

/** A lattice state kept for replay and video export (taken at whole MCS). */
export interface RecordPayload {
  mcs: number;
  lattice: Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
}

export interface SnapshotPayload {
  requestId: number;
  annealed: boolean;
  annealingMcs: number;
  lattice: Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
  mcs: number;
  seed: number;
  measurements: Measurements;
  /** 3D only: the lattice holds every layer, and `sliceZ` is the xy slice on screen. */
  depth?: number;
  sliceZ?: number;
}

export interface ExportPayload {
  requestId: number;
  columns: string[];
  samples: Measurements[];
  project: Project;
  settings: RunSettings;
  engineVersion: string;
  annealingMcs: number;
  status: SimulationStatus;
  mcs: number;
}

export type WorkerResponse =
  | { type: 'ENGINE_READY'; engineVersion: string; defaultProject: Project; examples: Project[] }
  | {
      type: 'READY';
      engineVersion: string;
      width: number;
      height: number;
      /** 1 for a 2D lattice. */
      depth: number;
      /** Names of the cell types; code `k` (k ≥ 1) is the `k`-th name. */
      typeNames: string[];
      attemptsPerMcs: number;
      project: Project;
      columns: string[];
    }
  | { type: 'STATUS'; status: SimulationStatus; mcs: number }
  | { type: 'PROGRESS'; phase: 'loading' | 'equilibrating'; fraction: number }
  | ({ type: 'FRAME' } & FramePayload)
  | ({ type: 'RECORD' } & RecordPayload)
  | { type: 'MEASUREMENTS'; sample: Measurements; annealed: boolean }
  | { type: 'COMPLETED'; mcs: number }
  | ({ type: 'SNAPSHOT' } & SnapshotPayload)
  | ({ type: 'EXPORT' } & ExportPayload)
  | ({ type: 'VOLUME' } & VolumePayload)
  | { type: 'PROJECT'; requestId: number; project: Project }
  | { type: 'PROJECT_YAML'; requestId: number; yaml: string }
  | { type: 'PROJECT_ISSUES'; requestId: number; issues: string[] }
  | { type: 'PIF_CHECKED'; requestId: number; cells: number }
  | { type: 'ERROR'; message: string; command: WorkerCommand['type'] | null; requestId?: number };

/** Cell type codes as sent in `cellTypes`. */
export const CELL_TYPE = { medium: 0, dark: 1, light: 2 } as const;
