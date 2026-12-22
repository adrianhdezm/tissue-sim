/**
 * Application state: one reducer, Redux style. Components dispatch actions; the engine
 * (src/engine) turns worker events into actions. The reducer is pure — ids, storage and
 * the simulation itself live outside it.
 */

import type { Measurements, Project, RunSettings, SimulationStatus, SlicePosition } from '@/simulation/protocol';
import type { ColorMode } from '@/visualization/palette';
import type { Library, StoredProject } from './library';

export type MainView = 'tissue' | 'charts';
export type TimeAxis = 'log' | 'linear';

export interface EngineSlice {
  phase: 'loading' | 'ready' | 'failed';
  version: string;
  defaultProject: Project | null;
  examples: Project[];
}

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

export interface ViewSlice {
  main: MainView;
  sidebarOpen: boolean;
  colorMode: ColorMode;
  outlines: boolean;
  axis: TimeAxis;
}

/** How a 3D lattice is shown: three orthogonal slices, or the 3D view of the cells. */
export type VolumeView = 'slices' | 'volume';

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

export type DialogSlice =
  | { kind: 'none' }
  | { kind: 'new'; startFrom: string | null }
  | { kind: 'config' }
  | { kind: 'yaml'; yaml: string }
  | { kind: 'delete'; id: string };

export interface NoticeSlice {
  error: string | null;
  /** Video export progress (0 – 1), `null` when no export runs. */
  videoProgress: number | null;
}

export interface AppState {
  engine: EngineSlice;
  library: Library;
  run: RunSlice;
  live: LiveSlice;
  measurements: MeasurementsSlice;
  view: ViewSlice;
  playback: PlaybackSlice;
  replay: ReplaySlice;
  dialog: DialogSlice;
  notice: NoticeSlice;
  lattice: LatticeSlice;
}

export type Action =
  | { type: 'engine/ready'; version: string; defaultProject: Project; examples: Project[]; library: Library }
  | { type: 'engine/failed'; message: string }
  | { type: 'library/add'; project: StoredProject }
  | { type: 'library/open'; id: string }
  | { type: 'library/updateMeta'; id: string; project: Project }
  | { type: 'library/remove'; id: string; nextActiveId: string | null }
  | { type: 'run/load'; projectId: string | null }
  | { type: 'run/status'; status: SimulationStatus; mcs: number }
  | { type: 'run/progress'; fraction: number }
  | { type: 'run/frame'; mcs: number; initializing: boolean; live: LiveSlice }
  | { type: 'run/sample'; sample: Measurements; annealed: boolean }
  | { type: 'run/recorded'; count: number; lastMcs: number; interval: number }
  | { type: 'replay/show'; index: number; mcs: number }
  | { type: 'replay/playing'; playing: boolean }
  | { type: 'replay/exit' }
  | { type: 'view/main'; main: MainView }
  | { type: 'view/toggleSidebar' }
  | { type: 'view/colorMode'; mode: ColorMode }
  | { type: 'view/outlines'; on: boolean }
  | { type: 'view/axis'; axis: TimeAxis }
  | { type: 'playback/set'; settings: Partial<PlaybackSlice> }
  | { type: 'dialog/open'; dialog: Exclude<DialogSlice, { kind: 'none' }> }
  | { type: 'dialog/close' }
  | { type: 'notice/error'; message: string | null }
  | { type: 'notice/video'; progress: number | null }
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

const EMPTY_RUN: RunSlice = {
  projectId: null,
  status: 'loading',
  mcs: 0,
  initFraction: 0,
  recorded: { count: 0, lastMcs: 0, interval: 1 },
};

const LIVE_REPLAY: ReplaySlice = { index: null, mcs: null, playing: false };

export const EMPTY_LATTICE: LatticeSlice = {
  width: 0,
  height: 0,
  depth: 1,
  typeNames: ['dark', 'light'],
  slice: { x: 0, y: 0, z: 0 },
  view: 'slices',
  hiddenTypes: [],
};

export function initialState(library: Library): AppState {
  return {
    engine: { phase: 'loading', version: '', defaultProject: null, examples: [] },
    library,
    run: EMPTY_RUN,
    live: EMPTY_LIVE,
    measurements: { samples: [], annealed: true },
    view: { main: 'tissue', sidebarOpen: true, colorMode: 'type', outlines: true, axis: 'log' },
    playback: { speedMcsPerSecond: 0, annealedStatistics: true, stepMcs: 1 },
    replay: LIVE_REPLAY,
    dialog: { kind: 'none' },
    notice: { error: null, videoProgress: null },
    lattice: EMPTY_LATTICE,
  };
}

/** Statuses in which the simulation does not advance and the recording can be replayed. */
export function canReplay(status: SimulationStatus): boolean {
  return status === 'ready' || status === 'paused' || status === 'stopped' || status === 'completed';
}

export function isEnded(status: SimulationStatus): boolean {
  return status === 'stopped' || status === 'completed';
}

export function reducer(state: AppState, action: Action): AppState {
  switch (action.type) {
    case 'engine/ready':
      return {
        ...state,
        engine: { phase: 'ready', version: action.version, defaultProject: action.defaultProject, examples: action.examples },
        library: action.library,
      };
    case 'engine/failed':
      return { ...state, engine: { ...state.engine, phase: 'failed' }, run: { ...state.run, status: 'error' }, notice: { ...state.notice, error: action.message } };

    case 'library/add':
      return { ...state, library: { ...state.library, projects: [...state.library.projects, action.project], activeId: action.project.id } };
    case 'library/open':
      if (!state.library.projects.some((p) => p.id === action.id)) {
        return state;
      }
      return { ...state, library: { ...state.library, activeId: action.id } };
    case 'library/updateMeta':
      return {
        ...state,
        library: {
          ...state.library,
          projects: state.library.projects.map((p) =>
            p.id === action.id
              ? // Only metadata may change: the model of an existing project is fixed.
                { ...p, project: { ...p.project, name: action.project.name, description: action.project.description, reference: action.project.reference } }
              : p,
          ),
        },
      };
    case 'library/remove': {
      const projects = state.library.projects.filter((p) => p.id !== action.id);
      const activeId = state.library.activeId === action.id ? action.nextActiveId : state.library.activeId;
      return { ...state, library: { ...state.library, projects, activeId }, dialog: { kind: 'none' } };
    }

    case 'run/load':
      return {
        ...state,
        run: { ...EMPTY_RUN, projectId: action.projectId, status: action.projectId ? 'initializing' : 'loading' },
        live: EMPTY_LIVE,
        measurements: { samples: [], annealed: state.playback.annealedStatistics },
        replay: LIVE_REPLAY,
        // The view choices of a 3D lattice carry over to the next run.
        lattice: { ...EMPTY_LATTICE, view: state.lattice.view },
      };
    case 'run/status': {
      const replay = state.replay.index !== null && !canReplay(action.status) ? LIVE_REPLAY : state.replay;
      return { ...state, run: { ...state.run, status: action.status, mcs: action.mcs }, replay };
    }
    case 'run/progress':
      return { ...state, run: { ...state.run, initFraction: action.fraction } };
    case 'run/frame':
      return {
        ...state,
        run: action.initializing ? state.run : { ...state.run, mcs: action.mcs, initFraction: 1 },
        live: action.live,
      };
    case 'run/sample':
      return { ...state, measurements: { samples: [...state.measurements.samples, action.sample], annealed: action.annealed } };
    case 'run/recorded':
      return { ...state, run: { ...state.run, recorded: { count: action.count, lastMcs: action.lastMcs, interval: action.interval } } };

    case 'replay/show':
      return { ...state, replay: { ...state.replay, index: action.index, mcs: action.mcs } };
    case 'replay/playing':
      return { ...state, replay: { ...state.replay, playing: action.playing } };
    case 'replay/exit':
      return state.replay === LIVE_REPLAY ? state : { ...state, replay: LIVE_REPLAY };

    case 'view/main':
      return { ...state, view: { ...state.view, main: action.main } };
    case 'view/toggleSidebar':
      return { ...state, view: { ...state.view, sidebarOpen: !state.view.sidebarOpen } };
    case 'view/colorMode':
      return { ...state, view: { ...state.view, colorMode: action.mode } };
    case 'view/outlines':
      return { ...state, view: { ...state.view, outlines: action.on } };
    case 'view/axis':
      return { ...state, view: { ...state.view, axis: action.axis } };

    case 'playback/set':
      return { ...state, playback: { ...state.playback, ...action.settings } };

    case 'dialog/open':
      return { ...state, dialog: action.dialog };
    case 'dialog/close':
      return state.dialog.kind === 'none' ? state : { ...state, dialog: { kind: 'none' } };

    case 'notice/error':
      return { ...state, notice: { ...state.notice, error: action.message } };
    case 'notice/video':
      return { ...state, notice: { ...state.notice, videoProgress: action.progress } };
    case 'lattice/ready': {
      const { width, height, depth, typeNames } = action;
      const l = state.lattice;
      // The same shape again (a run's first frame, then its READY) keeps the slices.
      if (l.width === width && l.height === height && l.depth === depth) {
        return { ...state, lattice: { ...l, typeNames } };
      }
      const slice = { x: Math.floor(width / 2), y: Math.floor(height / 2), z: Math.floor(depth / 2) };
      return { ...state, lattice: { ...l, width, height, depth, typeNames, slice, hiddenTypes: [] } };
    }
    case 'lattice/slice':
      return { ...state, lattice: { ...state.lattice, slice: action.slice } };
    case 'lattice/view':
      return { ...state, lattice: { ...state.lattice, view: action.view } };
    case 'lattice/hiddenTypes':
      return { ...state, lattice: { ...state.lattice, hiddenTypes: action.hiddenTypes } };
  }
}

/** The open project, if any. */
export function activeProject(library: Library): StoredProject | null {
  return library.projects.find((p) => p.id === library.activeId) ?? null;
}
