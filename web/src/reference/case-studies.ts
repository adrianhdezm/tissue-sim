/**
 * Published case-study measurements (docs/case-studies), shown as reference curves in the
 * charts so a run of the same model can be compared with the CLI results it reproduces.
 * The files are bundled as-is; nothing here is computed or edited.
 */

import { modelOf } from '@/project/fields';
import type { Measurements, Project } from '@/simulation/protocol';

const FILES = import.meta.glob<string>('../../../docs/case-studies/*/data/measurements_annealed_seed*.csv', {
  query: '?raw',
  import: 'default',
  eager: true,
});

export interface Reference {
  /** Name of the example project the case study ran. */
  project: string;
  seed: number;
  label: string;
  samples: Measurements[];
}

/** Parses a measurements CSV written by the engine (header row, numeric columns). */
export function parseMeasurementsCsv(text: string): Measurements[] {
  const lines = text.trim().split(/\r?\n/);
  const header = (lines.shift() ?? '').split(',');
  return lines
    .filter((line) => line.trim() !== '')
    .map((line) => {
      const values = line.split(',');
      const row: Record<string, number> = {};
      header.forEach((column, i) => {
        row[column] = Number(values[i]);
      });
      return row as unknown as Measurements;
    });
}

export const REFERENCES: readonly Reference[] = Object.entries(FILES).flatMap(([path, text]) => {
  const match = /case-studies\/([^/]+)\/data\/measurements_annealed_seed(\d+)\.csv$/.exec(path);
  if (!match) {
    return [];
  }
  const seed = Number(match[2]);
  return [{ project: match[1]!, seed, label: `Case study · seed ${seed}`, samples: parseMeasurementsCsv(text) }];
});

/** Model of a project with the seed left out (any seed of the same model is comparable). */
function modelKey(project: Project): string {
  const { simulation, protocol } = modelOf(project);
  return JSON.stringify({ simulation: { ...simulation, seed: 0 }, protocol });
}

/**
 * The case-study reference for `project`: published when the project runs the same model
 * (seed aside) as the example project the case study used.
 */
export function referenceFor(project: Project | null, examples: readonly Project[]): Reference | null {
  if (!project) {
    return null;
  }
  const key = modelKey(project);
  for (const reference of REFERENCES) {
    const example = examples.find((p) => p.name === reference.project);
    if (example && modelKey(example) === key) {
      return reference;
    }
  }
  return null;
}

/** Columns compared with a case study: the boundary fractions the paper reports. */
export const COMPARED_COLUMNS = [
  'fraction_dark_light',
  'fraction_dark_dark',
  'fraction_light_light',
  'fraction_dark_medium',
  'fraction_light_medium',
] as const;

export interface Agreement {
  /** Samples of the run taken at a time the case study also sampled. */
  compared: number;
  /** Of those, samples whose compared columns equal the case study's (to 1e-9). */
  identical: number;
  /** Largest absolute difference of a compared column. */
  maxDifference: number;
}

/** How a run's measurements compare with a case study, at the times both sampled. */
export function agreement(samples: readonly Measurements[], reference: readonly Measurements[]): Agreement {
  const byTime = new Map(reference.map((s) => [s.mcs, s]));
  let compared = 0;
  let identical = 0;
  let maxDifference = 0;
  for (const sample of samples) {
    const ref = byTime.get(sample.mcs);
    if (!ref) {
      continue;
    }
    compared++;
    let worst = 0;
    for (const column of COMPARED_COLUMNS) {
      worst = Math.max(worst, Math.abs(sample[column] - ref[column]));
    }
    if (worst <= 1e-9) {
      identical++;
    }
    maxDifference = Math.max(maxDifference, worst);
  }
  return { compared, identical, maxDifference };
}
