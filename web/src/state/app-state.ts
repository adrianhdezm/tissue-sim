/**
 * Application state: one reducer, Redux style, combined from one reducer per slice. Components
 * dispatch actions; the services turn worker events into actions. The reducers are pure: ids,
 * storage and the simulation itself live outside them.
 */

import { type EngineAction, type EngineSlice, INITIAL_ENGINE, engineReducer } from './engine/engine.reducer';
import type { Library } from '@/models/library.model';
import { type LibraryAction, libraryReducer } from './library/library.reducer';
import {
  EMPTY_LATTICE,
  EMPTY_LIVE,
  EMPTY_RUN,
  INITIAL_MEASUREMENTS,
  INITIAL_PLAYBACK,
  LIVE_REPLAY,
  type LatticeSlice,
  type LiveSlice,
  type MeasurementsSlice,
  type PlaybackSlice,
  type ReplaySlice,
  type RunAction,
  type RunSlice,
  latticeReducer,
  liveReducer,
  measurementsReducer,
  playbackReducer,
  replayReducer,
  runReducer,
} from './run/run.reducer';
import {
  type DialogSlice,
  INITIAL_NOTICE,
  INITIAL_VIEW,
  NO_DIALOG,
  type NoticeSlice,
  type ViewAction,
  type ViewSlice,
  dialogReducer,
  noticeReducer,
  viewReducer,
} from './view/view.reducer';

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

export type Action = EngineAction | LibraryAction | RunAction | ViewAction;

export function initialState(library: Library): AppState {
  return {
    engine: INITIAL_ENGINE,
    library,
    run: EMPTY_RUN,
    live: EMPTY_LIVE,
    measurements: INITIAL_MEASUREMENTS,
    view: INITIAL_VIEW,
    playback: INITIAL_PLAYBACK,
    replay: LIVE_REPLAY,
    dialog: NO_DIALOG,
    notice: INITIAL_NOTICE,
    lattice: EMPTY_LATTICE,
  };
}

/** Each slice reduces the action on its own; a slice it leaves alone keeps its identity, and so does the state. */
export function reducer(state: AppState, action: Action): AppState {
  const next: AppState = {
    engine: engineReducer(state.engine, action),
    library: libraryReducer(state.library, action),
    run: runReducer(state.run, action),
    live: liveReducer(state.live, action),
    measurements: measurementsReducer(state.measurements, action, state),
    view: viewReducer(state.view, action),
    playback: playbackReducer(state.playback, action),
    replay: replayReducer(state.replay, action),
    dialog: dialogReducer(state.dialog, action),
    notice: noticeReducer(state.notice, action),
    lattice: latticeReducer(state.lattice, action),
  };
  const changed = (Object.keys(next) as (keyof AppState)[]).some((key) => next[key] !== state[key]);
  return changed ? next : state;
}
