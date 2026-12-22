/**
 * React side of the store: one `useReducer`, exposed through one context per state slice
 * so a component re-renders only when the slice it reads changes (the run panel updates
 * at frame rate; the charts only when a measurement arrives).
 *
 * Effects are limited to the two places where React meets the outside world: connecting a
 * source of actions (the engine) to `dispatch`, and saving the project library to browser storage.
 */

import { type Context, type Dispatch, type ReactNode, createContext, use, useEffect, useReducer } from 'react';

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

function init(): AppState {
  return initialState(loadLibrary(browserStore()));
}

/** Connects a source of actions (the engine) to `dispatch`; returns the disconnect function. */
export type Connect = (dispatch: Dispatch<Action>) => () => void;

export function StoreProvider({ connect, children }: { connect: Connect; children: ReactNode }) {
  const [state, dispatch] = useReducer(reducer, undefined, init);

  // The engine reports worker events as actions.
  useEffect(() => connect(dispatch), [connect]);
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
  return <DispatchContext value={dispatch}>{tree}</DispatchContext>;
}

/** One slice of the application state (re-renders only when that slice changes). */
export function useSlice<K extends SliceKey>(key: K): AppState[K] {
  const value = use(sliceContexts[key] as Context<AppState[K] | null>);
  if (value === null) {
    throw new Error('useSlice must be used inside <StoreProvider>.');
  }
  return value;
}

export function useDispatch(): Dispatch<Action> {
  const dispatch = use(DispatchContext);
  if (!dispatch) {
    throw new Error('useDispatch must be used inside <StoreProvider>.');
  }
  return dispatch;
}
