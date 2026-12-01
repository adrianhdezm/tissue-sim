import { describe, expect, it } from 'vitest';
import { intervalAcceptance, toCsv } from '../src/data/history';
import { PLOTS, visiblePoints } from '../src/visualization/plots';
import { measurement } from './fakes';

describe('CSV export', () => {
  it('writes one row per sample with the engine column order', () => {
    const samples = [measurement(0, 0, 0), measurement(1, 1000, 100)];
    const csv = toCsv(['mcs', 'attempts', 'accepted'], samples);
    expect(csv).toBe('mcs,attempts,accepted\n0,0,0\n1,1000,100\n');
  });
});

describe('plot series', () => {
  it('drops t = 0 on a logarithmic axis but keeps it on a linear one', () => {
    const trace = { name: 'x', x: [0, 1, 10], y: [3, 2, 1], color: '#000' };
    expect(visiblePoints(trace, 'log').x).toEqual([1, 10]);
    expect(visiblePoints(trace, 'log').y).toEqual([2, 1]);
    expect(visiblePoints(trace, 'linear').x).toEqual([0, 1, 10]);
  });

  it('computes acceptance per sampling interval from cumulative counters', () => {
    const s = [measurement(0, 0, 0), measurement(1, 1000, 100), measurement(2, 2000, 150)];
    expect(intervalAcceptance(s)).toEqual([
      { mcs: 1, rate: 0.1 },
      { mcs: 2, rate: 0.05 },
    ]);
  });

  it('plots only measured values', () => {
    const s = [measurement(1, 10, 1), measurement(2, 20, 2)];
    const internal = PLOTS.find((p) => p.id === 'internal')!;
    const traces = internal.traces(s);
    expect(traces.map((t) => t.name)).toEqual(['dark–light', 'dark–dark', 'light–light']);
    expect(traces[0]!.x).toEqual([1, 2]);
    expect(traces[0]!.y).toEqual([0.2, 0.2]);
  });
});
