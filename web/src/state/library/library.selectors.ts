import type { Library, StoredProject } from './library';

/** The open project, if any. */
export function activeProject(library: Library): StoredProject | null {
  return library.projects.find((p) => p.id === library.activeId) ?? null;
}
