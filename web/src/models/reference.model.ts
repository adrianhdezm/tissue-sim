/** The published case studies a run is compared with. */

import type { Measurements } from './project.model';

export interface Reference {
  /** Name of the example project the case study ran. */
  project: string;
  seed: number;
  label: string;
  samples: Measurements[];
}

export interface Agreement {
  /** Samples of the run taken at a time the case study also sampled. */
  compared: number;
  /** Of those, samples whose compared columns equal the case study's (to 1e-9). */
  identical: number;
  /** Largest absolute difference of a compared column. */
  maxDifference: number;
}
