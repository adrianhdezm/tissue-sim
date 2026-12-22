import type { Project } from '@/models/project.model';

import type { Action } from '@/state/app-state';
import type { Library, StoredProject } from '@/models/library.model';

export type LibraryAction =
  | { type: 'library/add'; project: StoredProject }
  | { type: 'library/open'; id: string }
  | { type: 'library/updateMeta'; id: string; project: Project }
  | { type: 'library/remove'; id: string; nextActiveId: string | null };

export function libraryReducer(state: Library, action: Action): Library {
  switch (action.type) {
    case 'engine/ready':
      return action.library;
    case 'library/add':
      return { ...state, projects: [...state.projects, action.project], activeId: action.project.id };
    case 'library/open':
      if (!state.projects.some((p) => p.id === action.id)) {
        return state;
      }
      return { ...state, activeId: action.id };
    case 'library/updateMeta':
      return {
        ...state,
        projects: state.projects.map((p) =>
          p.id === action.id
            ? // Only metadata may change: the model of an existing project is fixed.
              { ...p, project: { ...p.project, name: action.project.name, description: action.project.description, reference: action.project.reference } }
            : p,
        ),
      };
    case 'library/remove': {
      const projects = state.projects.filter((p) => p.id !== action.id);
      const activeId = state.activeId === action.id ? action.nextActiveId : state.activeId;
      return { ...state, projects, activeId };
    }
    default:
      return state;
  }
}
