/**
 * The state's contexts: one per slice, so a component re-renders only when the slice it reads
 * changes (the run panel updates at frame rate; the charts only when a measurement arrives).
 */

import { type Context, type Dispatch, createContext, use } from 'react';

import type { Action, AppState } from './app-state';

export type SliceKey = keyof AppState;

export const sliceContexts = {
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

export const DispatchContext = createContext<Dispatch<Action> | null>(null);

/** One slice of the application state (re-renders only when that slice changes). */
export function useSlice<K extends SliceKey>(key: K): AppState[K] {
  const value = use(sliceContexts[key] as Context<AppState[K] | null>);
  if (value === null) {
    throw new Error('useSlice must be used inside <AppStateProvider>.');
  }
  return value;
}

export function useDispatch(): Dispatch<Action> {
  const dispatch = use(DispatchContext);
  if (!dispatch) {
    throw new Error('useDispatch must be used inside <AppStateProvider>.');
  }
  return dispatch;
}
