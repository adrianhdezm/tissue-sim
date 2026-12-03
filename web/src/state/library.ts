/**
 * The project library: every project the user has, kept in the browser (localStorage).
 * A project is fixed once created; Adapt makes a new project that remembers its parent.
 */

import { slug } from '../data/history';
import type { Project } from '../simulation/protocol';

export interface StoredProject {
  id: string;
  project: Project;
  /** The project this one was adapted from, if any. */
  parentId: string | null;
  createdAt: string;
}

export interface Library {
  projects: StoredProject[];
  activeId: string | null;
}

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
  if (typeof value !== 'object' || value === null) return false;
  const v = value as { id?: unknown; project?: unknown };
  if (typeof v.id !== 'string' || typeof v.project !== 'object' || v.project === null) return false;
  return typeof (v.project as { name?: unknown }).name === 'string';
}

/** Reads the library; anything unreadable yields an empty library rather than an error. */
export function loadLibrary(store: KeyValueStore | null): Library {
  if (!store) return emptyLibrary();
  try {
    const raw = store.getItem(STORAGE_KEY);
    if (!raw) return emptyLibrary();
    const parsed = JSON.parse(raw) as Partial<Library>;
    const projects = Array.isArray(parsed.projects) ? parsed.projects.filter(isStoredProject) : [];
    const activeId = projects.some((p) => p.id === parsed.activeId) ? (parsed.activeId ?? null) : (projects[0]?.id ?? null);
    return { projects, activeId };
  } catch {
    return emptyLibrary();
  }
}

export function saveLibrary(store: KeyValueStore | null, library: Library): void {
  if (!store) return;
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
  if (!taken.has(base)) return base;
  const stem = base.replace(/-\d+$/, '');
  for (let i = 2; ; i++) {
    const candidate = `${stem}-${i}`;
    if (!taken.has(candidate)) return candidate;
  }
}

export function newId(): string {
  return typeof crypto !== 'undefined' && 'randomUUID' in crypto
    ? crypto.randomUUID()
    : `p-${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 8)}`;
}

export function storedProject(project: Project, parentId: string | null = null): StoredProject {
  return { id: newId(), project, parentId, createdAt: new Date().toISOString() };
}

/**
 * The library the app starts with: the saved one, or — the first time — the example
 * projects shipped with the app, with the first one open.
 */
export function seedLibrary(saved: Library, examples: readonly Project[]): Library {
  if (saved.projects.length > 0) return saved;
  const projects = examples.map((p) => storedProject(structuredClone(p)));
  return { projects, activeId: projects[0]?.id ?? null };
}

/** Short label for the collapsed sidebar: initials of the name's words, or its digits. */
export function initials(name: string): string {
  const words = slug(name).split('-').filter((w) => w !== '');
  const letters = words.filter((w) => !/^\d+$/.test(w)).map((w) => w[0]!.toUpperCase());
  const digits = words.filter((w) => /^\d+$/.test(w));
  const head = letters.slice(0, 2).join('');
  return (head + (digits.length > 1 ? digits.at(-1)! : '')).slice(0, 3) || name.slice(0, 2).toUpperCase();
}
