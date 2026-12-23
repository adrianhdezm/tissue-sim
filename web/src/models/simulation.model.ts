/** A run in the simulation worker: its status, settings and what it sends back. */

import type { FieldName, Measurements, Project } from './project.model';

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

export interface FramePayload {
  /** Row-major cell ids (0 = medium). Transferred, not copied. */
  lattice: Uint32Array;
  /** Cell type code per id: 0 medium, 1 dark, 2 light. */
  cellTypes: Uint8Array;
  width: number;
  height: number;
  /** A hexagonal lattice (`simulation.lattice: hexagonal`), which is drawn offset. */
  hex?: boolean;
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
  /** A hexagonal lattice (`simulation.lattice: hexagonal`), which is drawn offset. */
  hex?: boolean;
}

export interface SnapshotPayload {
  requestId: number;
  annealed: boolean;
  annealingMcs: number;
  lattice: Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
  /** A hexagonal lattice (`simulation.lattice: hexagonal`), which is drawn offset. */
  hex?: boolean;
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
