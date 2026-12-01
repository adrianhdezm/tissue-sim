import { describe, expect, it } from 'vitest';
import { FIELDS, parseField, protocolDeviations, restorePaperParameters, type FormState } from '../src/ui/parameters';
import { experiment, settings } from './fakes';

const field = (id: string) => FIELDS.find((f) => f.id === id)!;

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

  it('every field declares provenance and scope', () => {
    for (const f of FIELDS) {
      expect(['paper', 'implementation', 'run']).toContain(f.provenance);
      expect(['live', 'reset']).toContain(f.scope);
    }
    expect(field('temperature').provenance).toBe('paper');
    expect(field('temperature').scope).toBe('live');
    expect(field('seed').provenance).toBe('implementation');
  });

  it('keeps the adhesion matrix symmetric', () => {
    const state: FormState = { presetName: 'test', experiment: experiment(), settings: settings() };
    field('j-12').set(state, 9);
    expect(state.experiment.simulation.adhesion_matrix[1]![2]).toBe(9);
    expect(state.experiment.simulation.adhesion_matrix[2]![1]).toBe(9);
  });

  it('identifies and restores protocol deviations', () => {
    const reference = experiment();
    const state: FormState = { presetName: 'test', experiment: experiment(), settings: settings() };
    field('temperature').set(state, 4);
    field('seed').set(state, 99);
    expect(protocolDeviations(state, reference)).toEqual(['Temperature T']);
    restorePaperParameters(state, reference);
    expect(protocolDeviations(state, reference)).toEqual([]);
    expect(state.experiment.simulation.seed).toBe(99);
  });
});
