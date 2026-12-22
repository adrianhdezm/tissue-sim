/** The charts of a run: series, their specs and the time axis. */

import type { Measurements } from './project.model';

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

/** A boundary category between two types (or a type and the medium): its column and label. */
export interface BoundaryPair {
  key: string;
  label: string;
  kind: 'homotypic' | 'heterotypic' | 'medium';
  color: string;
}
