import { describe, expect, it } from 'vitest';
import { FIELDS, type FormState, parseField, savedInProject } from '../src/ui/parameters';
import { project, settings } from './fakes';

const field = (id: string) => FIELDS.find((f) => f.id === id)!;
const state = (): FormState => ({ project: project(), settings: settings() });

describe('parameter validation', () => {
  it('accepts valid values and rejects malformed ones', () => {
    expect(parseField(field('width'), '200')).toEqual({ ok: true, value: 200 });
    expect(parseField(field('width'), '2')).toMatchObject({ ok: false });
    expect(parseField(field('width'), '20.5')).toMatchObject({ ok: false, error: 'Enter a whole number.' });
    expect(parseField(field('width'), '')).toMatchObject({ ok: false, error: 'Required.' });
    expect(parseField(field('temperature'), 'abc')).toMatchObject({ ok: false });
    expect(parseField(field('temperature'), '-1')).toMatchObject({ ok: false });
    expect(parseField(field('dark-fraction'), '1.2')).toMatchObject({ ok: false });
    expect(parseField(field('boundary'), 'mobius')).toMatchObject({ ok: false });
    expect(parseField(field('annealed'), false)).toEqual({ ok: true, value: false });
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

  it('every field declares a scope; viewer settings are not part of the project', () => {
    for (const f of FIELDS) expect(['live', 'reset', 'meta']).toContain(f.scope);
    expect(field('temperature').scope).toBe('live');
    expect(field('duration').scope).toBe('live');
    expect(field('seed').scope).toBe('reset');
    expect(field('name').scope).toBe('meta');
    expect(savedInProject(field('speed'))).toBe(false);
    expect(savedInProject(field('temperature'))).toBe(true);
  });

  it('keeps the adhesion matrix symmetric', () => {
    const s = state();
    field('j-12').set(s, 9);
    expect(s.project.simulation.adhesion_matrix[1]![2]).toBe(9);
    expect(s.project.simulation.adhesion_matrix[2]![1]).toBe(9);
  });

  it('shortening the duration drops snapshot times beyond it', () => {
    const s = state();
    expect(s.project.protocol.snapshot_mcs).toEqual([0, 1, 50]);
    field('duration').set(s, 20);
    expect(s.project.protocol.simulation_mcs).toBe(20);
    expect(s.project.protocol.snapshot_mcs).toEqual([0, 1]);
  });

  it('removes empty optional metadata instead of storing blanks', () => {
    const s = state();
    field('reference').set(s, 'A. Author (2000)');
    expect(s.project.reference).toBe('A. Author (2000)');
    field('reference').set(s, '');
    expect('reference' in s.project).toBe(false);
    field('description').set(s, '');
    expect('description' in s.project).toBe(false);
  });
});
