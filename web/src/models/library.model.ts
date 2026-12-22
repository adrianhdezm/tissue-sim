/** The projects kept in the browser. */

import type { Project } from './project.model';

export interface StoredProject {
  id: string;
  project: Project;
  /** The project this one was adapted from, if any. */
  parentId: string | null;
  createdAt: string;
  /** Key of the PIF file named by `initialization.pif`, in the PIF store (see services/pif.service.ts). */
  pif?: string;
}

export interface Library {
  projects: StoredProject[];
  activeId: string | null;
  /** Names of the example projects already offered, so that new ones are added once. */
  examples?: string[];
}
