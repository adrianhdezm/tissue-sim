/**
 * Typed message protocol between the main thread and the simulation worker. The types it
 * carries are in models/project.model.ts and models/simulation.model.ts.
 */

import type { Measurements, Project, SimulationConfig } from '@/models/project.model';
import type { ExportPayload, FramePayload, RecordPayload, RunSettings, SimulationStatus, SlicePosition, SnapshotPayload, VolumePayload } from '@/models/simulation.model';

// ---------------------------------------------------------------- commands (main → worker)

export type WorkerCommand =
  /** `pif`: the text of the PIF file named by `initialization.pif`, when it has one. */
  | { type: 'LOAD'; project: Project; settings: RunSettings; autoplay?: boolean; pif?: string }
  | { type: 'PLAY' }
  | { type: 'PAUSE' }
  | { type: 'STEP'; mcs: number }
  | { type: 'STOP' }
  /** Drops the current simulation, even one still initialising (no project is open). */
  | { type: 'UNLOAD' }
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

// ---------------------------------------------------------------- responses (worker → main)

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
  /** The samples so far were dropped: the run measures `annealed` from now on (sent before t > 0 only). */
  | { type: 'SAMPLES_RESET'; annealed: boolean }
  /** The settings in effect, sent when a change of them was refused (just before its ERROR). */
  | { type: 'SETTINGS'; settings: RunSettings }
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
