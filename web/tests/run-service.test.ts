import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { Action } from '../src/state/app-state';
import type { PifStore } from '../src/services/pif.service';
import { createServices } from '../src/services/services';
import { SimulationController, type WorkerLike } from '../src/simulation/controller';
import type { WorkerCommand, WorkerResponse } from '../src/simulation/protocol';
import { storedProject } from '../src/state/library/library';
import { measurement, project } from './fakes';

class FakeWorker implements WorkerLike {
  sent: WorkerCommand[] = [];
  terminated = false;
  onmessage: ((event: MessageEvent<WorkerResponse>) => void) | null = null;
  onerror: ((event: ErrorEvent) => void) | null = null;
  postMessage(message: WorkerCommand): void {
    this.sent.push(message);
  }
  terminate(): void {
    this.terminated = true;
  }
  emit(message: WorkerResponse): void {
    this.onmessage?.({ data: message } as MessageEvent<WorkerResponse>);
  }
}

const noPifs: PifStore = {
  put: () => Promise.resolve('key'),
  get: () => Promise.resolve(null),
  delete: () => Promise.resolve(),
};

function frame(mcs: number): WorkerResponse {
  return {
    type: 'FRAME',
    lattice: new Uint32Array(4),
    cellTypes: new Uint8Array(1),
    width: 2,
    height: 2,
    mcs,
    attempts: mcs * 100,
    accepted: mcs * 10,
    attemptsPerSecond: 0,
    elapsedSeconds: 0,
    measurements: null,
    initializing: false,
    stateHash: 'ab',
  };
}

function setup() {
  const worker = new FakeWorker();
  const services = createServices(new SimulationController(worker), noPifs);
  const actions: Action[] = [];
  services.connect((action) => actions.push(action));
  const stored = storedProject(project(50));
  return { worker, services, actions, stored };
}

beforeEach(() => {
  vi.stubGlobal('requestAnimationFrame', (cb: FrameRequestCallback) => {
    cb(0);
    return 1;
  });
  vi.stubGlobal('cancelAnimationFrame', () => undefined);
});

afterEach(() => {
  vi.unstubAllGlobals();
});

describe('RunService', () => {
  it('closing unloads the engine and ignores what the worker sent before', () => {
    const { worker, services, actions, stored } = setup();
    services.run.load(stored, false);
    services.run.close();
    expect(worker.sent.at(-1)?.type).toBe('UNLOAD');
    actions.length = 0;
    worker.emit(frame(3));
    worker.emit({ type: 'RECORD', mcs: 3, lattice: new Uint32Array(4), cellTypes: new Uint8Array(1), width: 2, height: 2 });
    worker.emit({ type: 'MEASUREMENTS', sample: measurement(3, 300, 30), annealed: true });
    worker.emit({ type: 'SAMPLES_RESET', annealed: false });
    expect(actions.map((a) => a.type)).toEqual([]);
    expect(services.replay.recording.length).toBe(0);
    expect(services.run.liveFrame).toBeNull();
  });

  it('a stale loading status from the unload does not cover a project opened right after', () => {
    const { worker, services, actions, stored } = setup();
    services.run.load(stored, false);
    services.run.close();
    services.run.load(stored, false);
    actions.length = 0;
    worker.emit({ type: 'STATUS', status: 'loading', mcs: 0 });
    expect(actions).toEqual([]);
    worker.emit({ type: 'STATUS', status: 'initializing', mcs: 0 });
    expect(actions).toEqual([{ type: 'run/status', status: 'initializing', mcs: 0 }]);
  });

  it('a refused settings change is rolled back to what the worker runs with', () => {
    const { worker, services, actions, stored } = setup();
    services.run.load(stored, false);
    services.run.setPlayback({ annealedStatistics: false });
    worker.emit({ type: 'SETTINGS', settings: { speedMcsPerSecond: 0, annealedStatistics: true } });
    expect(actions.at(-1)).toEqual({ type: 'playback/set', settings: { speedMcsPerSecond: 0, annealedStatistics: true } });
    services.run.restart();
    const load = worker.sent.filter((c) => c.type === 'LOAD').at(-1);
    expect(load?.type === 'LOAD' && load.settings.annealedStatistics).toBe(true);
  });
});
