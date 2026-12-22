import { describe, expect, it } from 'vitest';

import { FIELDS, applyTexts, field, fieldTexts, parseField, sameModel } from '../src/helpers/field.helper';
import { project } from './fakes';

describe('project fields', () => {
  it('accepts valid values and rejects malformed ones', () => {
    expect(parseField(field('width'), '200')).toEqual({ ok: true, value: 200 });
    expect(parseField(field('width'), '2')).toMatchObject({ ok: false });
    expect(parseField(field('width'), '20.5')).toMatchObject({ ok: false, error: 'Enter a whole number.' });
    expect(parseField(field('width'), '')).toMatchObject({ ok: false, error: 'Required.' });
    expect(parseField(field('temperature'), 'abc')).toMatchObject({ ok: false });
    expect(parseField(field('temperature'), '-1')).toMatchObject({ ok: false });
    expect(parseField(field('dark-fraction'), '1.2')).toMatchObject({ ok: false });
    expect(parseField(field('boundary'), 'mobius')).toMatchObject({ ok: false });
  });

  it('validates project metadata and lists', () => {
    expect(parseField(field('name'), '  my run ')).toEqual({ ok: true, value: 'my run' });
    expect(parseField(field('name'), '   ')).toMatchObject({ ok: false, error: 'Required.' });
    expect(parseField(field('reference'), '')).toEqual({ ok: true, value: '' });
    expect(parseField(field('snapshots'), '100, 0 10,10')).toEqual({ ok: true, value: [0, 10, 100] });
    expect(parseField(field('snapshots'), '')).toEqual({ ok: true, value: [] });
    expect(parseField(field('snapshots'), '1, x')).toMatchObject({ ok: false });
    expect(parseField(field('snapshots'), '-4')).toMatchObject({ ok: false });
  });

  it('only metadata is editable on an existing project; everything else is the model', () => {
    const meta = FIELDS.filter((f) => f.scope === 'meta').map((f) => f.id);
    expect(meta).toEqual(['name', 'description', 'reference']);
    for (const f of FIELDS) {
      expect(['meta', 'model']).toContain(f.scope);
    }
    expect(FIELDS.some((f) => f.id === 'speed' || f.id === 'annealed')).toBe(false);
  });

  it('keeps the adhesion matrix symmetric', () => {
    const p = project();
    field('j-12').set(p, 9);
    expect(p.simulation.adhesion_matrix[1]![2]).toBe(9);
    expect(p.simulation.adhesion_matrix[2]![1]).toBe(9);
  });

  it('shortening the duration drops snapshot times beyond it', () => {
    const p = project();
    expect(p.protocol.snapshot_mcs).toEqual([0, 1, 50]);
    field('duration').set(p, 20);
    expect(p.protocol.simulation_mcs).toBe(20);
    expect(p.protocol.snapshot_mcs).toEqual([0, 1]);
  });

  it('removes empty optional metadata instead of storing blanks', () => {
    const p = project();
    field('reference').set(p, 'A. Author (2000)');
    expect(p.reference).toBe('A. Author (2000)');
    field('reference').set(p, '');
    expect('reference' in p).toBe(false);
    field('description').set(p, '');
    expect('description' in p).toBe(false);
  });
});

describe('form texts', () => {
  it('round-trips a project through its texts without changing it', () => {
    const p = project();
    const result = applyTexts(p, fieldTexts(p));
    expect(result.ok).toBe(true);
    if (result.ok) {
      expect(result.project).toEqual(p);
    }
  });

  it('applies edits to a copy and reports every invalid field', () => {
    const p = project();
    const ok = applyTexts(p, { temperature: '6', seed: '99' });
    expect(ok.ok && ok.project.simulation.temperature).toBe(6);
    expect(p.simulation.temperature).not.toBe(6);
    const bad = applyTexts(p, { width: '2', temperature: 'hot' });
    expect(bad.ok).toBe(false);
    if (!bad.ok) {
      expect(Object.keys(bad.errors).sort()).toEqual(['temperature', 'width']);
    }
  });

  it('compares models while ignoring metadata', () => {
    const a = project();
    const renamed = { ...structuredClone(a), name: 'other', description: 'x' };
    expect(sameModel(a, renamed)).toBe(true);
    const reseeded = structuredClone(a);
    reseeded.simulation.seed += 1;
    expect(sameModel(a, reseeded)).toBe(false);
  });
});
