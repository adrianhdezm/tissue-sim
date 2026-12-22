import { describe, expect, it } from 'vitest';

import {
  MAX_SITES_WEB,
  adhesionFields,
  applyTexts,
  browserLattice,
  extraBlocks,
  fieldTexts,
  fieldsFor,
  fitToBrowser,
  latticeLabel,
  latticeRules,
} from '../src/project/fields';
import type { Project } from '../src/simulation/protocol';
import { memoryPifStore, pifKey } from '../src/data/pif';
import { SimulationRunner } from '../src/simulation/runner';
import { seedLibrary, storedProject } from '../src/state/library/library';
import { Harness, makeFactory, project, settings } from './fakes';

/** A project like the Shirinifard et al. (2009) tumour: 180³, six types, an oxygen kernel of coarse grain 3, a PIF file. */
function tumour(): Project {
  const p = project();
  const types = ['normal', 'hypoxic', 'necrotic', 'active_neovascular', 'vascular', 'inactive_neovascular'];
  Object.assign(p.simulation, {
    width: 180,
    height: 180,
    depth: 180,
    cell_types: types,
    adhesion_matrix: Array.from({ length: 7 }, (_, i) => Array.from({ length: 7 }, (_, j) => i + j)),
    fields: [
      { name: 'oxygen', solver: { kernel: { order: 35, coarse_grain: 3 } } },
      { name: 'vegf_short', solver: { explicit: { steps_per_mcs: 2 } } },
    ],
    volume_constraint: { lambda: { normal: 10 } },
    chemotaxis: [],
  });
  p.simulation.initialization.pif = 'TumorVasc3D_180x180x180.pif';
  return p;
}

describe('importing 3D projects', () => {
  it('labels lattices with their depth in 3D', () => {
    expect(latticeLabel({ width: 180, height: 180, depth: 180 })).toBe('180 × 180 × 180');
    expect(latticeLabel({ width: 120, height: 100 })).toBe('120 × 100');
    expect(latticeLabel({ width: 120, height: 100, depth: 1 })).toBe('120 × 100');
  });

  it('shows the adhesion of every pair of the project’s own cell types', () => {
    expect(adhesionFields(['dark', 'light']).map((f) => [f.id, f.label])).toEqual([
      ['j-11', 'J(dark, dark)'],
      ['j-12', 'J(dark, light)'],
      ['j-22', 'J(light, light)'],
      ['j-01', 'J(dark, medium)'],
      ['j-02', 'J(light, medium)'],
    ]);
    const p = tumour();
    const physics = fieldsFor(p).filter((f) => f.group === 'physics' && f.id.startsWith('j-'));
    expect(physics).toHaveLength(21 + 6);
    expect(physics[0]!.label).toBe('J(normal, normal)');
    const texts = fieldTexts(p);
    expect(texts['j-56']).toBe('11');
    expect(texts.depth).toBe('180');
  });

  it('hides the tiling fields when a PIF file gives the cells, and lists what the form does not edit', () => {
    const ids = fieldsFor(tumour()).map((f) => f.id);
    expect(ids).not.toContain('cells');
    expect(ids).toContain('seed');
    expect(fieldsFor(project()).map((f) => f.id)).toContain('cells');
    expect(extraBlocks(tumour())).toEqual(['diffusing fields (oxygen, vegf_short)', 'volume constraint by type', 'chemotaxis']);
    expect(extraBlocks(project())).toEqual([]);
  });

  it('checks the lattice against the imported kernel, not the defaults', () => {
    const p = tumour();
    expect(latticeRules(p)).toMatchObject({ multipleOf: 3, periodic: true });
    // The imported 180³ lattice fits the kernel and the browser.
    expect(applyTexts(p, fieldTexts(p)).ok).toBe(true);
    // A larger one fits the kernel but not the browser; the message suggests a size that fits both.
    const big = applyTexts(p, { ...fieldTexts(p), width: '240', height: '240', depth: '240' });
    expect(!big.ok && big.errors.depth).toMatch(/240 × 240 × 240 = 13,824,000 sites.*Try 192 × 192 × 192/);
    expect(!big.ok && big.errors.width).toBeUndefined();
    const odd = applyTexts(p, { ...fieldTexts(p), width: '128', height: '128', depth: '128' });
    expect(!odd.ok && odd.errors.width).toMatch(/multiple of 3 \(try 126\).*oxygen/);
    expect(!odd.ok && odd.errors.depth).toMatch(/multiple of 3/);
    const fits = applyTexts(p, { ...fieldTexts(p), width: '126', height: '126', depth: '126' });
    expect(fits.ok).toBe(true);
    const walls = applyTexts(p, { ...fieldTexts(p), width: '126', height: '126', depth: '126', boundary: 'non_periodic' });
    expect(!walls.ok && walls.errors.boundary).toMatch(/periodic/);
  });

  it('fits tiled projects to the browser, keeping the cell size and the kernel rules', () => {
    const p = tumour();
    expect(browserLattice(p)).toBeNull(); // 180³ fits
    Object.assign(p.simulation, { width: 240, height: 240, depth: 240 });
    expect(browserLattice(p)).toEqual({ width: 192, height: 192, depth: 192 });
    expect(fitToBrowser(p)).toBeNull(); // its cells come from a PIF file
    delete p.simulation.initialization.pif;
    p.simulation.initialization.cell_count = 1000;
    const fitted = fitToBrowser(p)!;
    const s = fitted.simulation;
    expect([s.width, s.height, s.depth]).toEqual([192, 192, 192]);
    expect(s.width * s.height * s.depth!).toBeLessThanOrEqual(MAX_SITES_WEB);
    expect(s.initialization.cell_count).toBe(Math.round(1000 * 0.8 ** 3));
    expect(fitted.description).toContain('Fitted to the browser from 240 × 240 × 240.');
    expect(fitToBrowser(fitted)).toBeNull();
  });
});

describe('example projects', () => {
  const named = (name: string): Project => ({ ...project(), name });
  const first = ['quick-demo', 'graner-glazier-1992-400-cells', 'graner-glazier-1992'].map(named);
  const now = [first[0]!, named('cell-sorting-3d'), ...first.slice(1)];

  it('adds new examples to a saved library once', () => {
    // A library saved before examples were recorded, with one example removed.
    const saved = { projects: [storedProject(first[0]!), storedProject(named('mine'))], activeId: null };
    const seeded = seedLibrary(saved, now);
    expect(seeded.projects.map((p) => p.project.name)).toEqual(['quick-demo', 'mine', 'cell-sorting-3d']);
    expect(seeded.examples).toEqual(['quick-demo', 'graner-glazier-1992-400-cells', 'graner-glazier-1992', 'cell-sorting-3d']);
    // Removing it later does not bring it back.
    const removed = { ...seeded, projects: seeded.projects.filter((p) => p.project.name !== 'cell-sorting-3d') };
    expect(seedLibrary(removed, now)).toBe(removed);
  });
});

describe('PIF files', () => {
  it('are kept once per content, by key', async () => {
    const store = memoryPifStore();
    const key = await store.put('1 normal 0 1 0 1 0 1\n');
    expect(key).toBe(await pifKey('1 normal 0 1 0 1 0 1\n'));
    expect(await store.put('1 normal 0 1 0 1 0 1\n')).toBe(key);
    expect(await store.get(key)).toBe('1 normal 0 1 0 1 0 1\n');
    await store.delete(key);
    expect(await store.get(key)).toBeNull();
  });

  it('are linked to the projects that name one', () => {
    expect(storedProject(tumour(), null, 'k').pif).toBe('k');
    expect(storedProject(project(), null, 'k').pif).toBeUndefined();
  });

  it('give the initial cells when a project is loaded with one', () => {
    const factory = makeFactory();
    const created: (string | undefined)[] = [];
    const create = factory.create.bind(factory);
    factory.create = (config, pif) => {
      created.push(pif);
      return create(config, pif);
    };
    const h = new Harness();
    const runner = new SimulationRunner(factory, h.post, h.clock, h.schedule);
    const p = project();
    p.simulation.initialization.pif = 'cells.pif';
    runner.handle({ type: 'LOAD', project: p, settings: settings() });
    expect(h.messages.some((m) => m.type === 'ERROR' && m.message.includes('add that file'))).toBe(true);
    runner.handle({ type: 'LOAD', project: p, settings: settings(), pif: '1 dark 0 1 0 1 0 0\n' });
    expect(created).toEqual(['1 dark 0 1 0 1 0 0\n']);
    // A project without `initialization.pif` ignores a stray text.
    runner.handle({ type: 'LOAD', project: project(), settings: settings(), pif: 'x' });
    expect(created).toEqual(['1 dark 0 1 0 1 0 0\n', undefined]);
  });
});
