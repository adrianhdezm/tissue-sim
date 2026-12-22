import type { Library, StoredProject } from '@/models/library.model';

/** The open project, if any. */
export function activeProject(library: Library): StoredProject | null {
  return library.projects.find((p) => p.id === library.activeId) ?? null;
}
