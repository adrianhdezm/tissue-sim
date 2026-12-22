import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';

import { describe, expect, it } from 'vitest';

import { agreement, parseMeasurementsCsv } from '../src/helpers/reference.helper';

const csv = readFileSync(
  fileURLToPath(new URL('../../docs/case-studies/graner-glazier-1992/data/measurements_annealed_seed42.csv', import.meta.url)),
  'utf8',
);

describe('case-study reference', () => {
  it('parses the published measurements as numbers, in order', () => {
    const samples = parseMeasurementsCsv(csv);
    expect(samples.length).toBeGreaterThan(50);
    expect(samples[0]!.mcs).toBe(0);
    expect(samples.at(-1)!.mcs).toBe(10000);
    expect(typeof samples[1]!.fraction_dark_light).toBe('number');
    for (let i = 1; i < samples.length; i++) {
      expect(samples[i]!.mcs).toBeGreaterThan(samples[i - 1]!.mcs);
    }
  });

  it('compares a run with the case study at the sample times both have', () => {
    const reference = parseMeasurementsCsv(csv);
    const same = reference.slice(0, 10).map((s) => ({ ...s }));
    expect(agreement(same, reference)).toEqual({ compared: 10, identical: 10, maxDifference: 0 });
    const shifted = same.map((s) => ({ ...s, fraction_dark_light: s.fraction_dark_light + 0.01 }));
    const result = agreement(shifted, reference);
    expect(result.identical).toBe(0);
    expect(result.maxDifference).toBeCloseTo(0.01, 9);
    expect(agreement([{ ...same[1]!, mcs: 0.5 }], reference).compared).toBe(0);
  });
});
