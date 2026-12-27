import type { VolumeView } from '@/models/lattice.model';
import type { Measurements } from '@/models/project.model';
import type { RunSettings, SimulationStatus, SlicePosition } from '@/models/simulation.model';

import type { Action, AppState } from '@/state/app-state';
import { canReplay } from './run.selectors';

/** The run of the open project (only the open project runs). */
export interface RunSlice {
  projectId: string | null;
  status: SimulationStatus;
  mcs: number;
  /** Progress of building the initial condition, 0 – 1. */
  initFraction: number;
  /** Lattice states kept for replay. */
  recorded: { count: number; lastMcs: number; interval: number };
}

/** Per-frame figures for the run panel. */
export interface LiveSlice {
  energy: number | null;
  activeCells: number | null;
  darkCells: number | null;
  lightCells: number | null;
  meanArea: number | null;
  meanNeighbors: number | null;
  fragmentedCells: number | null;
  /** Accepted / attempted copies since the previous frame. */
  acceptance: number | null;
  attemptsPerSecond: number;
  elapsedSeconds: number;
  stateHash: string;
}

/** Protocol measurements of the current run. */
export interface MeasurementsSlice {
  samples: Measurements[];
  annealed: boolean;
}

/** Shape of the open run's lattice, and what of a 3D lattice is on screen. */
export interface LatticeSlice {
  width: number;
  height: number;
  /** 1 for a 2D lattice. */
  depth: number;
  /** Cell type names; code `k` (k ≥ 1) is the `k`-th name. */
  typeNames: string[];
  /** 3D: the slices shown (z: xy, y: xz, x: yz). */
  slice: SlicePosition;
  view: VolumeView;
  /** Type codes drawn as medium (3D views only). */
  hiddenTypes: number[];
}

/** Playback settings: they never change results. */
export interface PlaybackSlice extends RunSettings {
  stepMcs: number;
}

/** Replay of the recorded run: `null` while showing the live state. */
export interface ReplaySlice {
  index: number | null;
  mcs: number | null;
  playing: boolean;
}

export type RunAction =
  | { type: 'run/load'; projectId: string | null }
  | { type: 'run/status'; status: SimulationStatus; mcs: number }
  | { type: 'run/progress'; fraction: number }
  | { type: 'run/frame'; mcs: number; initializing: boolean; live: LiveSlice }
  | { type: 'run/sample'; sample: Measurements; annealed: boolean }
  | { type: 'run/samplesReset'; annealed: boolean }
  | { type: 'run/recorded'; count: number; lastMcs: number; interval: number }
  | { type: 'replay/show'; index: number; mcs: number }
  | { type: 'replay/playing'; playing: boolean }
  | { type: 'replay/exit' }
  | { type: 'playback/set'; settings: Partial<PlaybackSlice> }
  | { type: 'lattice/ready'; width: number; height: number; depth: number; typeNames: string[] }
  | { type: 'lattice/slice'; slice: SlicePosition }
  | { type: 'lattice/view'; view: VolumeView }
  | { type: 'lattice/hiddenTypes'; hiddenTypes: number[] };

export const EMPTY_LIVE: LiveSlice = {
  energy: null,
  activeCells: null,
  darkCells: null,
  lightCells: null,
  meanArea: null,
  meanNeighbors: null,
  fragmentedCells: null,
  acceptance: null,
  attemptsPerSecond: 0,
  elapsedSeconds: 0,
  stateHash: '',
};

export const EMPTY_RUN: RunSlice = {
  projectId: null,
  status: 'loading',
  mcs: 0,
  initFraction: 0,
  recorded: { count: 0, lastMcs: 0, interval: 1 },
};

export const LIVE_REPLAY: ReplaySlice = { index: null, mcs: null, playing: false };

export const EMPTY_LATTICE: LatticeSlice = {
  width: 0,
  height: 0,
  depth: 1,
  typeNames: ['dark', 'light'],
  slice: { x: 0, y: 0, z: 0 },
  view: 'slices',
  hiddenTypes: [],
};

export const INITIAL_MEASUREMENTS: MeasurementsSlice = { samples: [], annealed: true };
export const INITIAL_PLAYBACK: PlaybackSlice = { speedMcsPerSecond: 0, annealedStatistics: true, stepMcs: 1 };

export function runReducer(state: RunSlice, action: Action): RunSlice {
  switch (action.type) {
    case 'engine/failed':
      return { ...state, status: 'error' };
    case 'run/load':
      return { ...EMPTY_RUN, projectId: action.projectId, status: action.projectId ? 'initializing' : 'loading' };
    case 'run/status':
      return { ...state, status: action.status, mcs: action.mcs };
    case 'run/progress':
      return { ...state, initFraction: action.fraction };
    case 'run/frame':
      return action.initializing ? state : { ...state, mcs: action.mcs, initFraction: 1 };
    case 'run/recorded':
      return { ...state, recorded: { count: action.count, lastMcs: action.lastMcs, interval: action.interval } };
    default:
      return state;
  }
}

export function liveReducer(state: LiveSlice, action: Action): LiveSlice {
  switch (action.type) {
    case 'run/load':
      return EMPTY_LIVE;
    case 'run/frame':
      return action.live;
    default:
      return state;
  }
}

/** A new run measures as the playback settings say at its start. */
export function measurementsReducer(state: MeasurementsSlice, action: Action, root: AppState): MeasurementsSlice {
  switch (action.type) {
    case 'run/load':
      return { samples: [], annealed: root.playback.annealedStatistics };
    case 'run/sample':
      return { samples: [...state.samples, action.sample], annealed: action.annealed };
    case 'run/samplesReset':
      return { samples: [], annealed: action.annealed };
    default:
      return state;
  }
}

export function replayReducer(state: ReplaySlice, action: Action): ReplaySlice {
  switch (action.type) {
    case 'run/load':
      return LIVE_REPLAY;
    case 'run/status':
      return state.index !== null && !canReplay(action.status) ? LIVE_REPLAY : state;
    case 'replay/show':
      return { ...state, index: action.index, mcs: action.mcs };
    case 'replay/playing':
      return { ...state, playing: action.playing };
    case 'replay/exit':
      return LIVE_REPLAY;
    default:
      return state;
  }
}

export function playbackReducer(state: PlaybackSlice, action: Action): PlaybackSlice {
  return action.type === 'playback/set' ? { ...state, ...action.settings } : state;
}

export function latticeReducer(state: LatticeSlice, action: Action): LatticeSlice {
  switch (action.type) {
    case 'run/load':
      // The view choices of a 3D lattice carry over to the next run.
      return { ...EMPTY_LATTICE, view: state.view };
    case 'lattice/ready': {
      const { width, height, depth, typeNames } = action;
      // The same shape again (a run's first frame, then its READY) keeps the slices.
      if (state.width === width && state.height === height && state.depth === depth) {
        return { ...state, typeNames };
      }
      const slice = { x: Math.floor(width / 2), y: Math.floor(height / 2), z: Math.floor(depth / 2) };
      return { ...state, width, height, depth, typeNames, slice, hiddenTypes: [] };
    }
    case 'lattice/slice':
      return { ...state, slice: action.slice };
    case 'lattice/view':
      return { ...state, view: action.view };
    case 'lattice/hiddenTypes':
      return { ...state, hiddenTypes: action.hiddenTypes };
    default:
      return state;
  }
}
