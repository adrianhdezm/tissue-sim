/**
 * Test doubles for the runner and controller. The fake engine only counts attempts so the
 * scheduling logic can be tested deterministically; it is never used by the application.
 */

import type { Engine, EngineFactory } from '../src/simulation/runner';
import type { WorkerResponse } from '../src/simulation/protocol';
import type { Measurements, Project, ProtocolConfig } from '../src/models/project.model';
import type { RunSettings } from '../src/models/simulation.model';

export const APM = 1000; // attempts per MCS of the fake engine

export function measurement(mcs: number, attempts: number, accepted: number): Measurements {
  const zero = {
    mcs, attempts, accepted, acceptance_rate: attempts ? accepted / attempts : 0, annealing_mcs: 0,
    temperature: 10, lambda_area: 1, energy_total: 0, energy_adhesion: 0, energy_area: 0,
    active_cells: 4, dark_cells: 2, light_cells: 2, disappeared_cells: 0, mean_area: 40,
    area_variance: 0, mean_area_dark: 40, mean_area_light: 40, boundary_dark_dark: 1,
    boundary_light_light: 1, boundary_dark_light: 1, boundary_dark_medium: 1,
    boundary_light_medium: 1, boundary_total: 5, fraction_dark_dark: 0.2,
    fraction_light_light: 0.2, fraction_dark_light: 0.2, fraction_dark_medium: 0.2,
    fraction_light_medium: 0.2, aggregate_area: 160, aggregate_perimeter: 2, interior_cells: 0,
    mean_neighbors: 0, neighbor_mu2: 0, fragmented_cells: 0, bonds_dark_dark: 3,
    bonds_light_light: 3, bonds_dark_light: 3, bonds_dark_medium: 3, bonds_light_medium: 3,
    bonds_total: 15, neighbor_mu3: 0, neighbor_mu4: 0, interior_cells_moore: 0,
    mean_neighbors_moore: 0, neighbor_mu2_moore: 0, neighbor_mu3_moore: 0, neighbor_mu4_moore: 0,
  };
  return zero;
}

export class FakeEngine implements Engine {
  attemptsDone = 0;
  initRemaining: number;
  temperature = 10;
  lambda = 1;
  freed = false;
  annealCalls = 0;
  constructor(initAttempts = 3 * APM) {
    this.initRemaining = initAttempts;
  }
  advanceInitialization(max: number): boolean {
    this.initRemaining = Math.max(0, this.initRemaining - max);
    return this.initRemaining === 0;
  }
  initializationProgress(): number {
    return 1 - this.initRemaining / (3 * APM);
  }
  isReady(): boolean {
    return this.initRemaining === 0;
  }
  runAttempts(n: number): void {
    if (!this.isReady()) {
      throw new Error('not ready');
    }
    if (!Number.isInteger(n) || n < 0) {
      throw new Error(`bad attempts ${n}`);
    }
    this.attemptsDone += n;
  }
  runUntilMcs(mcs: number): void {
    this.attemptsDone = Math.max(this.attemptsDone, mcs * APM);
  }
  getLattice(): Uint32Array {
    return new Uint32Array([0, 1, 2, 0]);
  }
  getCellTypes(): Uint8Array {
    return new Uint8Array([0, 1, 2]);
  }
  getMeasurements(): Measurements {
    return measurement(this.mcs(), this.attemptsDone, Math.floor(this.attemptsDone / 10));
  }
  annealedState(mcs: number) {
    this.annealCalls++;
    const m = this.getMeasurements();
    return { lattice: this.getLattice(), cellTypes: this.getCellTypes(), measurements: { ...m, annealing_mcs: mcs } };
  }
  setTemperature(v: number): void {
    if (!(v >= 0)) {
      throw new Error('invalid parameter `temperature`');
    }
    this.temperature = v;
  }
  setAreaConstraint(v: number): void {
    this.lambda = v;
  }
  width(): number { return 2; }
  height(): number { return 2; }
  mcs(): number { return this.attemptsDone / APM; }
  attempts(): number { return this.attemptsDone; }
  accepted(): number { return Math.floor(this.attemptsDone / 10); }
  attemptsPerMcs(): number { return APM; }
  stateHash(): string { return this.attemptsDone.toString(16).padStart(16, '0'); }
  free(): void { this.freed = true; }
}

/** A 3 × 2 × 2 lattice: site `s` holds cell `s % 4` (types 0, 1, 2, 1). */
export class FakeEngine3D extends FakeEngine {
  override getLattice(): Uint32Array {
    return Uint32Array.from({ length: 12 }, (_, s) => s % 4);
  }
  override getCellTypes(): Uint8Array {
    return new Uint8Array([0, 1, 2, 1]);
  }
  override width(): number { return 3; }
  override height(): number { return 2; }
  depth(): number { return 2; }
  typeNames(): string[] { return ['condensing', 'non_condensing']; }
  getSlice(axis: number, at: number): Uint32Array {
    const l = this.getLattice();
    const out: number[] = [];
    const id = (x: number, y: number, z: number): number => l[(z * 2 + y) * 3 + x]!;
    if (axis === 2) {
      for (let y = 0; y < 2; y++) {
        for (let x = 0; x < 3; x++) {
          out.push(id(x, y, at));
        }
      }
    } else if (axis === 1) {
      for (let z = 0; z < 2; z++) {
        for (let x = 0; x < 3; x++) {
          out.push(id(x, at, z));
        }
      }
    } else {
      for (let z = 0; z < 2; z++) {
        for (let y = 0; y < 2; y++) {
          out.push(id(at, y, z));
        }
      }
    }
    return Uint32Array.from(out);
  }
}

/** Sample times: 0, 1..10, then every 10 MCS (stand-in for the Rust schedule). */
export function fakeSampleTimes(p: ProtocolConfig): number[] {
  const t = [0];
  for (let i = 1; i <= p.simulation_mcs; i++) {
    if (i <= 10 || i % 10 === 0) {
      t.push(i);
    }
  }
  return t;
}

export function makeFactory(engines: FakeEngine[] = []): EngineFactory & { engines: FakeEngine[] } {
  return {
    engines,
    create: (config) => {
      if (config.width < 3) {
        throw new Error('invalid parameter `width/height`: lattice must be at least 3×3');
      }
      const e = (config.depth ?? 1) > 1 ? new FakeEngine3D() : new FakeEngine();
      engines.push(e);
      return e;
    },
    sampleTimes: fakeSampleTimes,
    validateProject: (p, hasPif) => {
      if (p.name.trim() === '') {
        throw new Error('invalid parameter `name`: must not be empty');
      }
      if (p.simulation.initialization.pif !== undefined && !hasPif) {
        throw new Error('initialization.pif: add that file to the import');
      }
    },
    parseProject: (text) => {
      const p = JSON.parse(text) as Project;
      if (!p.name) {
        throw new Error('could not parse project: missing field `name`');
      }
      return p;
    },
    projectToYaml: (p) => `# TissueSim project\nname: ${p.name}\n`,
    browserIssues: (p, hasPif) => (p.simulation.initialization.pif !== undefined && !hasPif ? ['initialization.pif: add that file'] : []),
    checkPif: (_config, text) => text.split('\n').filter((l) => l.trim() !== '').length,
    version: '0.1.0-test',
    columns: Object.keys(measurement(0, 0, 0)),
  };
}

export function project(durationMcs = 50): Project {
  return {
    version: 1,
    name: 'test',
    simulation: {
      width: 10, height: 10, boundary_condition: 'periodic', neighborhood: 'moore', seed: 1,
      temperature: 10, lambda_area: 1, target_cell_area: 40,
      adhesion_matrix: [[0, 16, 16], [16, 2, 11], [16, 11, 14]],
      attempts_per_site_per_mcs: 16,
      initialization: { cell_count: 4, dark_fraction: 0.5, equilibration_mcs: 3, equilibration_cell_type: 'dark', size_jitter: 0.25 },
    },
    protocol: { simulation_mcs: durationMcs, annealing_mcs: 2, snapshot_mcs: [0, 1, 50].filter((t) => t <= durationMcs), samples_per_decade: 20, sample_interval_mcs: 0 },
  };
}

export function settings(over: Partial<RunSettings> = {}): RunSettings {
  return { speedMcsPerSecond: 0, annealedStatistics: true, ...over };
}

/** Manual clock + scheduler. */
export class Harness {
  now = 0;
  queue: { at: number; fn: () => void }[] = [];
  messages: WorkerResponse[] = [];
  post = (m: WorkerResponse): void => {
    this.messages.push(m);
  };
  clock = (): number => this.now;
  schedule = (fn: () => void, ms: number): void => {
    this.queue.push({ at: this.now + ms, fn });
  };
  /** Runs queued callbacks (advancing the clock by `stepMs` per callback) up to `limit`. */
  run(limit = 1000, stepMs = 5): void {
    for (let i = 0; i < limit && this.queue.length > 0; i++) {
      this.queue.sort((a, b) => a.at - b.at);
      const next = this.queue.shift()!;
      this.now = Math.max(this.now, next.at) + stepMs;
      next.fn();
    }
  }
  of<T extends WorkerResponse['type']>(type: T): Extract<WorkerResponse, { type: T }>[] {
    return this.messages.filter((m): m is Extract<WorkerResponse, { type: T }> => m.type === type);
  }
  clear(): void {
    this.messages = [];
  }
}
