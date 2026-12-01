/**
 * Typed message protocol between the main thread and the simulation worker, plus the
 * TypeScript mirror of the Rust configuration and measurement types (serde JSON).
 */

export type Neighborhood = 'moore' | 'von_neumann';
export type BoundaryCondition = 'periodic' | 'non_periodic';
export type CellTypeName = 'medium' | 'dark' | 'light';

/** Mirror of `tissue_sim_core::SimulationConfig`. */
export interface SimulationConfig {
  width: number;
  height: number;
  boundary_condition: BoundaryCondition;
  neighborhood: Neighborhood;
  seed: number;
  temperature: number;
  lambda_area: number;
  target_cell_area: number;
  /** Rows/columns: medium, dark, light. */
  adhesion_matrix: number[][];
  attempts_per_site_per_mcs: number;
  initialization: {
    cell_count: number;
    dark_fraction: number;
    equilibration_mcs: number;
    equilibration_cell_type: CellTypeName;
    size_jitter: number;
  };
}

/** Mirror of `tissue_sim_core::ProtocolConfig`. */
export interface ProtocolConfig {
  simulation_mcs: number;
  annealing_mcs: number;
  snapshot_mcs: number[];
  samples_per_decade: number;
  sample_interval_mcs: number;
  fit_range_mcs: [number, number];
}

/** Mirror of `tissue_sim_core::ExperimentConfig`. */
export interface ExperimentConfig {
  name: string;
  description: string;
  simulation: SimulationConfig;
  protocol: ProtocolConfig;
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
}

export type Mode = 'reproduction' | 'exploration';

/** Settings that only affect how the worker drives the engine. */
export interface RunSettings {
  /** Stop (COMPLETED) when the clock reaches this many MCS. */
  maxMcs: number;
  /** Target speed in MCS per wall-clock second; 0 = as fast as possible. */
  speedMcsPerSecond: number;
  /** Measure on a copy annealed for `protocol.annealing_mcs` at T = 0 (paper convention). */
  annealedStatistics: boolean;
  mode: Mode;
}

export type SimulationStatus = 'loading' | 'initializing' | 'paused' | 'running' | 'completed' | 'error';

// ---------------------------------------------------------------- commands (main → worker)

export type WorkerCommand =
  | { type: 'INITIALIZE'; experiment: ExperimentConfig; settings: RunSettings }
  | { type: 'PLAY' }
  | { type: 'PAUSE' }
  | { type: 'STEP'; mcs: number }
  | { type: 'RESET'; experiment: ExperimentConfig; settings: RunSettings }
  | {
      type: 'UPDATE_PARAMETERS';
      temperature?: number;
      lambdaArea?: number;
      settings?: Partial<RunSettings>;
    }
  | { type: 'REQUEST_SNAPSHOT'; requestId: number; annealed: boolean }
  | { type: 'EXPORT_DATA'; requestId: number }
  | { type: 'FRAME_ACK' }
  | { type: 'DISPOSE' };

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
}

export interface ExportPayload {
  requestId: number;
  columns: string[];
  samples: Measurements[];
  experiment: ExperimentConfig;
  settings: RunSettings;
  engineVersion: string;
  annealingMcs: number;
}

export type WorkerResponse =
  | { type: 'PRESETS'; presets: ExperimentConfig[]; engineVersion: string }
  | {
      type: 'READY';
      engineVersion: string;
      width: number;
      height: number;
      attemptsPerMcs: number;
      experiment: ExperimentConfig;
      columns: string[];
    }
  | { type: 'STATUS'; status: SimulationStatus; mcs: number }
  | { type: 'PROGRESS'; phase: 'loading' | 'equilibrating'; fraction: number }
  | ({ type: 'FRAME' } & FramePayload)
  | { type: 'MEASUREMENTS'; sample: Measurements; annealed: boolean }
  | { type: 'COMPLETED'; mcs: number }
  | ({ type: 'SNAPSHOT' } & SnapshotPayload)
  | ({ type: 'EXPORT' } & ExportPayload)
  | { type: 'ERROR'; message: string; command: WorkerCommand['type'] | null };

/** Cell type codes as sent in `cellTypes`. */
export const CELL_TYPE = { medium: 0, dark: 1, light: 2 } as const;
