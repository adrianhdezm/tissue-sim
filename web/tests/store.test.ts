import { describe, expect, it } from 'vitest';

import { STORAGE_KEY, type KeyValueStore, initials, loadLibrary, saveLibrary, seedLibrary, storedProject, uniqueName } from '../src/state/library/library';
import { EMPTY_LIVE } from '../src/state/run/run.reducer';
import { type AppState, initialState, reducer } from '../src/state/app-state';
import { activeProject } from '../src/state/library/library.selectors';
import { measurement, project } from './fakes';

function memoryStore(): KeyValueStore & { data: Map<string, string> } {
  const data = new Map<string, string>();
  return { data, getItem: (k) => data.get(k) ?? null, setItem: (k, v) => void data.set(k, v) };
}

function named(name: string) {
  return storedProject({ ...project(), name });
}

describe('project library', () => {
  it('is seeded with the examples the first time, then kept as saved', () => {
    const seeded = seedLibrary({ projects: [], activeId: null }, [project(), { ...project(), name: 'second' }]);
    expect(seeded.projects.map((p) => p.project.name)).toEqual(['test', 'second']);
    expect(seeded.activeId).toBe(seeded.projects[0]!.id);
    const store = memoryStore();
    saveLibrary(store, seeded);
    const loaded = loadLibrary(store);
    expect(loaded).toEqual(seeded);
    expect(seedLibrary(loaded, [project()])).toBe(loaded);
  });

  it('reads unreadable storage as an empty library', () => {
    const store = memoryStore();
    store.data.set(STORAGE_KEY, '{not json');
    expect(loadLibrary(store)).toEqual({ projects: [], activeId: null });
    store.data.set(STORAGE_KEY, JSON.stringify({ projects: [{ id: 1 }, named('ok')], activeId: 'gone' }));
    const loaded = loadLibrary(store);
    expect(loaded.projects.map((p) => p.project.name)).toEqual(['ok']);
    expect(loaded.activeId).toBe(loaded.projects[0]!.id);
    expect(loadLibrary(null)).toEqual({ projects: [], activeId: null });
  });

  it('names new projects uniquely', () => {
    const projects = [named('run'), named('run-2')];
    expect(uniqueName('fresh', projects)).toBe('fresh');
    expect(uniqueName('run', projects)).toBe('run-3');
    expect(uniqueName('run-2', projects)).toBe('run-3');
  });

  it('abbreviates names for the collapsed sidebar', () => {
    expect(initials('graner-glazier-1992')).toBe('GG');
    expect(initials('graner-glazier-1992-400-cells')).toBe('GG4');
    expect(initials('quick-demo')).toBe('QD');
  });
});

describe('reducer', () => {
  const state = (): AppState => {
    const a = named('a');
    const b = named('b');
    return initialState({ projects: [a, b], activeId: a.id });
  };

  it('adds, opens and removes projects', () => {
    let s = state();
    const c = named('c');
    s = reducer(s, { type: 'library/add', project: c });
    expect(activeProject(s.library)?.project.name).toBe('c');
    const [a] = s.library.projects;
    s = reducer(s, { type: 'library/open', id: a!.id });
    expect(s.library.activeId).toBe(a!.id);
    expect(reducer(s, { type: 'library/open', id: 'missing' })).toBe(s);
    s = reducer(s, { type: 'dialog/open', dialog: { kind: 'delete', id: a!.id } });
    s = reducer(s, { type: 'library/remove', id: a!.id, nextActiveId: c.id });
    expect(s.library.projects.map((p) => p.project.name)).toEqual(['b', 'c']);
    expect(s.library.activeId).toBe(c.id);
    expect(s.dialog.kind).toBe('none');
  });

  it('changes only the metadata of an existing project', () => {
    let s = state();
    const target = s.library.projects[0]!;
    const edited = structuredClone(target.project);
    edited.name = 'renamed';
    edited.reference = 'Someone (2020)';
    edited.simulation.temperature = 99;
    s = reducer(s, { type: 'library/updateMeta', id: target.id, project: edited });
    const after = s.library.projects[0]!.project;
    expect(after.name).toBe('renamed');
    expect(after.reference).toBe('Someone (2020)');
    expect(after.simulation.temperature).toBe(target.project.simulation.temperature);
  });

  it('starts every run from a clean slate', () => {
    let s = state();
    s = reducer(s, { type: 'run/sample', sample: measurement(1, 10, 1), annealed: true });
    s = reducer(s, { type: 'replay/show', index: 3, mcs: 3 });
    s = reducer(s, { type: 'run/load', projectId: 'x' });
    expect(s.run).toMatchObject({ projectId: 'x', status: 'initializing', mcs: 0 });
    expect(s.measurements.samples).toEqual([]);
    expect(s.live).toBe(EMPTY_LIVE);
    expect(s.replay.index).toBeNull();
  });

  it('leaves replay when the run advances again', () => {
    let s = reducer(state(), { type: 'run/status', status: 'paused', mcs: 10 });
    s = reducer(s, { type: 'replay/show', index: 2, mcs: 2 });
    expect(reducer(s, { type: 'run/status', status: 'stopped', mcs: 10 }).replay.mcs).toBe(2);
    expect(reducer(s, { type: 'run/status', status: 'running', mcs: 10 }).replay.mcs).toBeNull();
  });

  it('keeps unrelated slices identical, so their consumers do not re-render', () => {
    const s = state();
    const next = reducer(s, { type: 'run/frame', mcs: 5, initializing: false, live: EMPTY_LIVE });
    expect(next.library).toBe(s.library);
    expect(next.measurements).toBe(s.measurements);
    expect(next.view).toBe(s.view);
    expect(reducer(s, { type: 'dialog/close' })).toBe(s);
  });
});
