/**
 * What the charts show: each chart is a set of series read straight from the engine's
 * measurements. Every point is a measurement; nothing is interpolated or synthesised.
 */

import { intervalAcceptance } from '@/data/history';
import type { Measurements } from '@/simulation/protocol';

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

/** A measurement column by name (per-type columns are named after the project's types). */
export function measured(sample: Measurements, key: string): number | undefined {
  const v = (sample as unknown as Record<string, unknown>)[key];
  return typeof v === 'number' ? v : undefined;
}

function column(key: string): (samples: readonly Measurements[]) => Point[] {
  return (samples) => samples.flatMap((s) => {
    const y = measured(s, key);
    return y === undefined ? [] : [{ x: s.mcs, y }];
  });
}

/** Colours of the cell types in charts: the first two as dark and light cells, then others. */
const TYPE_COLORS = [DARK, LIGHT, TEAL, 'var(--chart-reference)', NEUTRAL, HETERO];

/** A label for a type name (`active_neovascular` → `active neovascular`). */
function typeText(name: string): string {
  return name.replaceAll('_', ' ');
}

/** A boundary category between two types (or a type and the medium): its column and label. */
export interface BoundaryPair {
  key: string;
  label: string;
  kind: 'homotypic' | 'heterotypic' | 'medium';
  color: string;
}

/**
 * The boundary categories of a project's types, as the engine measures them: homotypic
 * pairs, heterotypic pairs `a < b`, then each type with the medium. Columns are
 * `fraction_<a>_<b>`.
 */
export function boundaryPairs(types: readonly string[]): BoundaryPair[] {
  const color = (k: number) => TYPE_COLORS[k % TYPE_COLORS.length]!;
  const pairs: BoundaryPair[] = types.map((t, k) => ({ key: `fraction_${t}_${t}`, label: `${typeText(t)}–${typeText(t)}`, kind: 'homotypic', color: color(k) }));
  types.forEach((a, i) => {
    types.slice(i + 1).forEach((b) => {
      pairs.push({ key: `fraction_${a}_${b}`, label: `${typeText(a)}–${typeText(b)}`, kind: 'heterotypic', color: HETERO });
    });
  });
  types.forEach((t, k) => pairs.push({ key: `fraction_${t}_medium`, label: `${typeText(t)}–medium`, kind: 'medium', color: color(k) }));
  return pairs;
}

/** At most this many series per chart (projects with many types have many pairs). */
const MAX_SERIES = 8;

/** The charts for a project's cell types (`dark`, `light` by default). */
export function chartsFor(types: readonly string[]): ChartSpec[] {
  const pairs = boundaryPairs(types);
  const series = (p: BoundaryPair): Series => ({ key: p.key, label: p.label, color: p.color, points: column(p.key) });
  // Cell sorting: heterotypic pairs first (the sorting signal), then homotypic ones.
  const internal = [...pairs.filter((p) => p.kind === 'heterotypic'), ...pairs.filter((p) => p.kind === 'homotypic')].slice(0, MAX_SERIES);
  const external = pairs.filter((p) => p.kind === 'medium').slice(0, MAX_SERIES);
  return [
    {
      id: 'internal',
      title: 'Cell sorting',
      description: 'Cell–cell boundaries, as a fraction of total boundary length',
      yLabel: 'fraction',
      format: 'fraction',
      series: internal.map(series),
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
      series: external.map(series),
    },
    {
      id: 'area',
      title: 'Mean cell area',
      description: 'Sites per active cell',
      yLabel: 'sites',
      format: 'decimal',
      series: [
        { key: 'all', label: 'all cells', color: NEUTRAL, points: column('mean_area') },
        ...types.slice(0, MAX_SERIES - 1).map((t, k) => ({
          key: t,
          label: typeText(t),
          color: TYPE_COLORS[k % TYPE_COLORS.length]!,
          dashed: true,
          points: column(`mean_area_${t}`),
        })),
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
}

export const CHARTS: readonly ChartSpec[] = chartsFor(['dark', 'light']);

/** Drops points that cannot be drawn on the chosen axis (t = 0 on a log axis). */
export function visiblePoints(points: readonly Point[], axis: TimeAxis): Point[] {
  return axis === 'linear' ? [...points] : points.filter((p) => p.x > 0);
}

/** Position of time `mcs` on a timeline of `duration` MCS, 0 – 1 (log or linear). */
export function timelinePosition(mcs: number, duration: number, axis: TimeAxis = 'log'): number {
  if (duration <= 0) {
    return 0;
  }
  const t = Math.min(Math.max(mcs, 0), duration);
  return axis === 'log' ? Math.log10(1 + t) / Math.log10(1 + duration) : t / duration;
}

/** Inverse of `timelinePosition`. */
export function timelineTime(position: number, duration: number, axis: TimeAxis = 'log'): number {
  const p = Math.min(Math.max(position, 0), 1);
  return axis === 'log' ? Math.pow(1 + duration, p) - 1 : p * duration;
}
