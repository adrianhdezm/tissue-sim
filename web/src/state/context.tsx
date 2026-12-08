/**
 * React side of the store: one `useReducer`, exposed through one context per state slice
 * so a component re-renders only when the slice it reads changes (the run panel updates
 * at frame rate; the charts only when a measurement arrives).
 *
 * Effects are limited to the two places where React meets the outside world: connecting the
 * engine's events to `dispatch`, and saving the project library to browser storage.
 */

import { type Context, type Dispatch, type ReactNode, createContext, use, useEffect, useReducer } from 'react';

import type { Engine } from '../engine/engine';
import { browserStore, loadLibrary, saveLibrary } from './library';
import { type Action, type AppState, initialState, reducer } from './store';

type SliceKey = keyof AppState;

const sliceContexts = {
  engine: createContext<AppState['engine'] | null>(null),
  library: createContext<AppState['library'] | null>(null),
  run: createContext<AppState['run'] | null>(null),
  live: createContext<AppState['live'] | null>(null),
  measurements: createContext<AppState['measurements'] | null>(null),
  view: createContext<AppState['view'] | null>(null),
  playback: createContext<AppState['playback'] | null>(null),
  replay: createContext<AppState['replay'] | null>(null),
  dialog: createContext<AppState['dialog'] | null>(null),
  notice: createContext<AppState['notice'] | null>(null),
  lattice: createContext<AppState['lattice'] | null>(null),
} satisfies { [K in SliceKey]: Context<AppState[K] | null> };

const DispatchContext = createContext<Dispatch<Action> | null>(null);
const EngineContext = createContext<Engine | null>(null);

function init(): AppState {
  return initialState(loadLibrary(browserStore()));
}

export function StoreProvider({ engine, children }: { engine: Engine; children: ReactNode }) {
  const [state, dispatch] = useReducer(reducer, undefined, init);

  // The engine reports worker events as actions.
  useEffect(() => engine.connect(dispatch), [engine]);
  // Projects persist in the browser.
  const { library } = state;
  useEffect(() => {
    saveLibrary(browserStore(), library);
  }, [library]);

  let tree = children;
  for (const key of Object.keys(sliceContexts) as SliceKey[]) {
    const SliceContext = sliceContexts[key] as Context<AppState[SliceKey] | null>;
    tree = <SliceContext value={state[key]}>{tree}</SliceContext>;
  }
  return (
    <EngineContext value={engine}>
      <DispatchContext value={dispatch}>{tree}</DispatchContext>
    </EngineContext>
  );
}

/** One slice of the application state (re-renders only when that slice changes). */
export function useSlice<K extends SliceKey>(key: K): AppState[K] {
  const value = use(sliceContexts[key] as Context<AppState[K] | null>);
  if (value === null) throw new Error('useSlice must be used inside <StoreProvider>.');
  return value;
}

export function useDispatch(): Dispatch<Action> {
  const dispatch = use(DispatchContext);
  if (!dispatch) throw new Error('useDispatch must be used inside <StoreProvider>.');
  return dispatch;
}

/** Commands that reach the simulation (open, run, replay, export…). */
export function useEngine(): Engine {
  const engine = use(EngineContext);
  if (!engine) throw new Error('useEngine must be used inside <StoreProvider>.');
  return engine;
}

/** Ref callback that hands the lattice canvas to the engine's renderer. */
export function useCanvas(): (canvas: HTMLCanvasElement | null) => (() => void) | undefined {
  return useEngine().attachCanvas;
}

/** Ref callback for a side slice canvas of a 3D lattice (xz or yz). */
export function useSideCanvas(axis: 'xz' | 'yz'): (canvas: HTMLCanvasElement | null) => (() => void) | undefined {
  return useEngine().attachSide[axis];
}

/** Ref callback for the canvas of the 3D view. */
export function useVolumeCanvas(): (canvas: HTMLCanvasElement | null) => (() => void) | undefined {
  return useEngine().attachVolumeCanvas;
}
