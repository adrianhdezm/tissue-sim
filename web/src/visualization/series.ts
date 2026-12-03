/**
 * What the charts show: each chart is a set of series read straight from the engine's
 * measurements. Every point is a measurement; nothing is interpolated or synthesised.
 */

import { intervalAcceptance } from '../data/history';
import type { Measurements } from '../simulation/protocol';

export type TimeAxis = 'log' | 'linear';

export interface Point {
  x: number;
  y: number;
}

export interface Series {
  key: string;
  label: string;
  /** CSS colour (theme variable). */
  color: string;
  dashed?: boolean;
  points: (samples: readonly Measurements[]) => Point[];
}

export interface ChartSpec {
  id: string;
  title: string;
  description: string;
  yLabel: string;
  /** Format of y values in tooltips. */
  format: 'int' | 'fraction' | 'decimal' | 'percent';
  series: Series[];
}

const DARK = 'var(--chart-dark)';
const LIGHT = 'var(--chart-light)';
const HETERO = 'var(--chart-hetero)';
const NEUTRAL = 'var(--chart-neutral)';
const TEAL = 'var(--chart-teal)';

function column(key: keyof Measurements): (samples: readonly Measurements[]) => Point[] {
  return (samples) => samples.map((s) => ({ x: s.mcs, y: s[key] }));
}

export const CHARTS: readonly ChartSpec[] = [
  {
    id: 'internal',
    title: 'Cell sorting',
    description: 'Cell–cell boundaries, as a fraction of total boundary length',
    yLabel: 'fraction',
    format: 'fraction',
    series: [
      { key: 'dl', label: 'dark–light', color: HETERO, points: column('fraction_dark_light') },
      { key: 'dd', label: 'dark–dark', color: DARK, points: column('fraction_dark_dark') },
      { key: 'll', label: 'light–light', color: LIGHT, points: column('fraction_light_light') },
    ],
  },
  {
    id: 'energy',
    title: 'Hamiltonian',
    description: 'Total energy and its two terms',
    yLabel: 'H',
    format: 'int',
    series: [
      { key: 'total', label: 'total', color: NEUTRAL, points: column('energy_total') },
      { key: 'adhesion', label: 'adhesion', color: DARK, dashed: true, points: column('energy_adhesion') },
      { key: 'area', label: 'area', color: LIGHT, dashed: true, points: column('energy_area') },
    ],
  },
  {
    id: 'external',
    title: 'Edge boundaries',
    description: 'Cell–medium boundaries, as a fraction of total boundary length',
    yLabel: 'fraction',
    format: 'fraction',
    series: [
      { key: 'dm', label: 'dark–medium', color: DARK, points: column('fraction_dark_medium') },
      { key: 'lm', label: 'light–medium', color: LIGHT, points: column('fraction_light_medium') },
    ],
  },
  {
    id: 'area',
    title: 'Mean cell area',
    description: 'Sites per active cell',
    yLabel: 'sites',
    format: 'decimal',
    series: [
      { key: 'all', label: 'all cells', color: NEUTRAL, points: column('mean_area') },
      { key: 'dark', label: 'dark', color: DARK, dashed: true, points: column('mean_area_dark') },
      { key: 'light', label: 'light', color: LIGHT, dashed: true, points: column('mean_area_light') },
    ],
  },
  {
    id: 'acceptance',
    title: 'Acceptance rate',
    description: 'Accepted / attempted copies per sampling interval',
    yLabel: 'rate',
    format: 'percent',
    series: [
      {
        key: 'rate',
        label: 'acceptance',
        color: TEAL,
        points: (samples) => intervalAcceptance(samples).map((p) => ({ x: p.mcs, y: p.rate })),
      },
    ],
  },
];

/** Drops points that cannot be drawn on the chosen axis (t = 0 on a log axis). */
export function visiblePoints(points: readonly Point[], axis: TimeAxis): Point[] {
  return axis === 'linear' ? [...points] : points.filter((p) => p.x > 0);
}

/** Position of time `mcs` on a timeline of `duration` MCS, 0 – 1 (log or linear). */
export function timelinePosition(mcs: number, duration: number, axis: TimeAxis = 'log'): number {
  if (duration <= 0) return 0;
  const t = Math.min(Math.max(mcs, 0), duration);
  return axis === 'log' ? Math.log10(1 + t) / Math.log10(1 + duration) : t / duration;
}

/** Inverse of `timelinePosition`. */
export function timelineTime(position: number, duration: number, axis: TimeAxis = 'log'): number {
  const p = Math.min(Math.max(position, 0), 1);
  return axis === 'log' ? Math.pow(1 + duration, p) - 1 : p * duration;
}
