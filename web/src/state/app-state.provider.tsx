/**
 * React side of the state: one `useReducer`, handed to the slice contexts.
 *
 * Effects are limited to the two places where React meets the outside world: connecting a
 * source of actions (the services) to `dispatch`, and saving the project library to browser storage.
 */

import { type Context, type Dispatch, type ReactNode, useEffect, useReducer } from 'react';

import { type Action, type AppState, initialState, reducer } from './app-state';
import { DispatchContext, type SliceKey, sliceContexts } from './app-state.context';
import { browserStore, loadLibrary, saveLibrary } from './library/library';

function init(): AppState {
  return initialState(loadLibrary(browserStore()));
}

/** Connects a source of actions (the services) to `dispatch`; returns the disconnect function. */
export type Connect = (dispatch: Dispatch<Action>) => () => void;

export function AppStateProvider({ connect, children }: { connect: Connect; children: ReactNode }) {
  const [state, dispatch] = useReducer(reducer, undefined, init);

  // The services report worker events as actions.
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
