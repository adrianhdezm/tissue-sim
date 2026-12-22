import type { Project } from '@/models/project.model';

import type { Action } from '@/state/app-state';
import type { Library } from '@/models/library.model';

/** The simulation engine: loading the WebAssembly build, then its version and the examples. */
export interface EngineSlice {
  phase: 'loading' | 'ready' | 'failed';
  version: string;
  defaultProject: Project | null;
  examples: Project[];
}

export type EngineAction =
  | { type: 'engine/ready'; version: string; defaultProject: Project; examples: Project[]; library: Library }
  | { type: 'engine/failed'; message: string };

export const INITIAL_ENGINE: EngineSlice = { phase: 'loading', version: '', defaultProject: null, examples: [] };

export function engineReducer(state: EngineSlice, action: Action): EngineSlice {
  switch (action.type) {
    case 'engine/ready':
      return { phase: 'ready', version: action.version, defaultProject: action.defaultProject, examples: action.examples };
    case 'engine/failed':
      return { ...state, phase: 'failed' };
    default:
      return state;
  }
}
