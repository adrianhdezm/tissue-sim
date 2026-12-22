/**
 * The project library: every project the user has, kept in the browser (localStorage).
 * A project is fixed once created; Adapt makes a new project that remembers its parent.
 */

import { slug } from '@/data/history';
import type { Project } from '@/simulation/protocol';

export interface StoredProject {
  id: string;
  project: Project;
  /** The project this one was adapted from, if any. */
  parentId: string | null;
  createdAt: string;
  /** Key of the PIF file named by `initialization.pif`, in the PIF store (see data/pif). */
  pif?: string;
}

export interface Library {
  projects: StoredProject[];
  activeId: string | null;
  /** Names of the example projects already offered, so that new ones are added once. */
  examples?: string[];
}

/** The examples shipped before the library recorded which ones it had offered. */
const FIRST_EXAMPLES = ['quick-demo', 'graner-glazier-1992-400-cells', 'graner-glazier-1992'];

export const STORAGE_KEY = 'tissuesim.library.v1';

/** Minimal storage interface (window.localStorage in the app, a map in tests). */
export interface KeyValueStore {
  getItem(key: string): string | null;
  setItem(key: string, value: string): void;
}

export function emptyLibrary(): Library {
  return { projects: [], activeId: null };
}

function isStoredProject(value: unknown): value is StoredProject {
  if (typeof value !== 'object' || value === null) {
    return false;
  }
  const v = value as { id?: unknown; project?: unknown };
  if (typeof v.id !== 'string' || typeof v.project !== 'object' || v.project === null) {
    return false;
  }
  return typeof (v.project as { name?: unknown }).name === 'string';
}

/** Reads the library; anything unreadable yields an empty library rather than an error. */
export function loadLibrary(store: KeyValueStore | null): Library {
  if (!store) {
    return emptyLibrary();
  }
  try {
    const raw = store.getItem(STORAGE_KEY);
    if (!raw) {
      return emptyLibrary();
    }
    const parsed = JSON.parse(raw) as Partial<Library>;
    const projects = Array.isArray(parsed.projects) ? parsed.projects.filter(isStoredProject) : [];
    const activeId = projects.some((p) => p.id === parsed.activeId) ? (parsed.activeId ?? null) : (projects[0]?.id ?? null);
    const examples = Array.isArray(parsed.examples) ? parsed.examples.filter((n): n is string => typeof n === 'string') : undefined;
    return examples ? { projects, activeId, examples } : { projects, activeId };
  } catch {
    return emptyLibrary();
  }
}

export function saveLibrary(store: KeyValueStore | null, library: Library): void {
  if (!store) {
    return;
  }
  try {
    store.setItem(STORAGE_KEY, JSON.stringify(library));
  } catch {
    // Storage full or unavailable: the library still works for this session.
  }
}

export function browserStore(): KeyValueStore | null {
  try {
    return typeof window !== 'undefined' ? window.localStorage : null;
  } catch {
    return null;
  }
}

/** A name not used by any project: `base`, `base-2`, `base-3`, … */
export function uniqueName(base: string, projects: readonly StoredProject[]): string {
  const taken = new Set(projects.map((p) => p.project.name));
  if (!taken.has(base)) {
    return base;
  }
  const stem = base.replace(/-\d+$/, '');
  for (let i = 2; ; i++) {
    const candidate = `${stem}-${i}`;
    if (!taken.has(candidate)) {
      return candidate;
    }
  }
}

export function newId(): string {
  return typeof crypto !== 'undefined' && 'randomUUID' in crypto
    ? crypto.randomUUID()
    : `p-${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 8)}`;
}

export function storedProject(project: Project, parentId: string | null = null, pif?: string): StoredProject {
  const stored: StoredProject = { id: newId(), project, parentId, createdAt: new Date().toISOString() };
  if (pif !== undefined && project.simulation.initialization.pif !== undefined) {
    stored.pif = pif;
  }
  return stored;
}

/**
 * The library the app starts with: the saved one, or — the first time — the example
 * projects shipped with the app, with the first one open. A saved library also gets the
 * examples added since it was last opened (once: a removed example stays removed).
 */
export function seedLibrary(saved: Library, examples: readonly Project[]): Library {
  const names = examples.map((p) => p.name);
  if (saved.projects.length === 0) {
    const projects = examples.map((p) => storedProject(structuredClone(p)));
    return { projects, activeId: projects[0]?.id ?? null, examples: names };
  }
  const offered = new Set(saved.examples ?? FIRST_EXAMPLES);
  const taken = new Set(saved.projects.map((p) => p.project.name));
  const added = examples.filter((p) => !offered.has(p.name) && !taken.has(p.name));
  if (added.length === 0 && saved.examples !== undefined) {
    return saved;
  }
  return {
    ...saved,
    projects: [...saved.projects, ...added.map((p) => storedProject(structuredClone(p)))],
    examples: [...new Set([...offered, ...names])],
  };
}

/** Short label for the collapsed sidebar: initials of the name's words, or its digits. */
export function initials(name: string): string {
  const words = slug(name).split('-').filter((w) => w !== '');
  const letters = words.filter((w) => !/^\d+$/.test(w)).map((w) => w[0]!.toUpperCase());
  const digits = words.filter((w) => /^\d+$/.test(w));
  const head = letters.slice(0, 2).join('');
  return (head + (digits.length > 1 ? digits.at(-1)! : '')).slice(0, 3) || name.slice(0, 2).toUpperCase();
}

/** Name for a new project adapted from `name`. */
export function adaptedName(name: string, library: Library): string {
  return uniqueName(/-\d+$/.test(name) ? name : `${name}-2`, library.projects);
}
