import { describe, expect, it } from 'vitest';
import { intervalAcceptance } from '../src/helpers/chart.helper';
import { toCsv } from '../src/helpers/export.helper';
import { CHARTS, chartsFor, timelinePosition, timelineTime, visiblePoints } from '../src/helpers/chart.helper';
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
    const points = [
      { x: 0, y: 3 },
      { x: 1, y: 2 },
      { x: 10, y: 1 },
    ];
    expect(visiblePoints(points, 'log')).toEqual([
      { x: 1, y: 2 },
      { x: 10, y: 1 },
    ]);
    expect(visiblePoints(points, 'linear')).toEqual(points);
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
    const internal = CHARTS.find((c) => c.id === 'internal')!;
    expect(internal.series.map((t) => t.label)).toEqual(['dark–light', 'dark–dark', 'light–light']);
    expect(chartsFor(['normal', 'vascular', 'necrotic']).find((c) => c.id === 'internal')!.series.map((t) => t.label)).toEqual([
      'normal–vascular',
      'normal–necrotic',
      'vascular–necrotic',
      'normal–normal',
      'vascular–vascular',
      'necrotic–necrotic',
    ]);
    // Columns a project does not measure are skipped, not plotted as gaps.
    expect(chartsFor(['a', 'b']).find((c) => c.id === 'internal')!.series[0]!.points(s)).toEqual([]);
    expect(internal.series[0]!.points(s)).toEqual([
      { x: 1, y: 0.2 },
      { x: 2, y: 0.2 },
    ]);
  });

  it('maps time to the timeline and back, on log and linear axes', () => {
    expect(timelinePosition(0, 10000)).toBe(0);
    expect(timelinePosition(10000, 10000)).toBe(1);
    expect(timelinePosition(99, 9999)).toBeCloseTo(0.5);
    expect(timelinePosition(2500, 10000, 'linear')).toBe(0.25);
    for (const t of [0, 3, 99, 1234, 10000]) {
      expect(timelineTime(timelinePosition(t, 10000), 10000)).toBeCloseTo(t, 6);
    }
  });
});
