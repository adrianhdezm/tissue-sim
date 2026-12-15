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
import { seedLibrary, storedProject } from '../src/state/library';
import { project } from './fakes';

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
    // The imported lattice fits the kernel but not the browser; the message suggests a size that fits both.
    const imported = applyTexts(p, fieldTexts(p));
    expect(!imported.ok && imported.errors.depth).toMatch(/180 × 180 × 180 = 5,832,000 sites.*Try 126 × 126 × 126/);
    expect(!imported.ok && imported.errors.width).toBeUndefined();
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
    expect(browserLattice(p)).toEqual({ width: 126, height: 126, depth: 126 });
    expect(fitToBrowser(p)).toBeNull(); // its cells come from a PIF file
    delete p.simulation.initialization.pif;
    p.simulation.initialization.cell_count = 1000;
    const fitted = fitToBrowser(p)!;
    const s = fitted.simulation;
    expect([s.width, s.height, s.depth]).toEqual([126, 126, 126]);
    expect(s.width * s.height * s.depth!).toBeLessThanOrEqual(MAX_SITES_WEB);
    expect(s.initialization.cell_count).toBe(Math.round(1000 * 0.7 ** 3));
    expect(fitted.description).toContain('Fitted to the browser from 180 × 180 × 180.');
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
