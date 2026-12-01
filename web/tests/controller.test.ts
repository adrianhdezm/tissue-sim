import { describe, expect, it } from 'vitest';
import { SimulationController, type WorkerLike } from '../src/simulation/controller';
import type { WorkerCommand, WorkerResponse } from '../src/simulation/protocol';
import { experiment, measurement, settings } from './fakes';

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

describe('SimulationController', () => {
  it('sends typed commands', () => {
    const w = new FakeWorker();
    const c = new SimulationController(w);
    c.initialize(experiment(), settings());
    c.play();
    c.step(5);
    c.pause();
    c.updateParameters({ temperature: 3 });
    expect(w.sent.map((m) => m.type)).toEqual(['INITIALIZE', 'PLAY', 'STEP', 'PAUSE', 'UPDATE_PARAMETERS']);
    expect(w.sent[2]).toEqual({ type: 'STEP', mcs: 5 });
  });

  it('resolves export requests by id and dispatches events', async () => {
    const w = new FakeWorker();
    const c = new SimulationController(w);
    const seen: string[] = [];
    c.on('measurement', (m) => seen.push(`m${m.mcs}`));
    c.on('status', (s) => seen.push(s));
    const pending = c.exportData();
    const req = w.sent.at(-1) as Extract<WorkerCommand, { type: 'EXPORT_DATA' }>;
    w.emit({ type: 'MEASUREMENTS', sample: measurement(3, 3000, 300), annealed: true });
    w.emit({ type: 'STATUS', status: 'paused', mcs: 3 });
    w.emit({
      type: 'EXPORT', requestId: req.requestId, columns: ['mcs'], samples: [], experiment: experiment(),
      settings: settings(), engineVersion: 'x', annealingMcs: 2,
    });
    const payload = await pending;
    expect(payload.annealingMcs).toBe(2);
    expect(seen).toEqual(['m3', 'paused']);
  });

  it('surfaces worker errors and rejects failed requests', async () => {
    const w = new FakeWorker();
    const c = new SimulationController(w);
    const errors: string[] = [];
    c.on('error', (msg) => errors.push(msg));
    const pending = c.requestSnapshot(true);
    w.emit({ type: 'ERROR', message: 'The simulation is still being initialised.', command: 'REQUEST_SNAPSHOT' });
    await expect(pending).rejects.toThrow(/initialised/);
    w.onerror?.({ message: 'boom', preventDefault: () => undefined } as ErrorEvent);
    expect(errors).toEqual(['The simulation is still being initialised.', 'Simulation worker failed: boom']);
  });

  it('dispose terminates the worker and rejects pending requests', async () => {
    const w = new FakeWorker();
    const c = new SimulationController(w);
    const pending = c.exportData();
    c.dispose();
    await expect(pending).rejects.toThrow(/disposed/);
    expect(w.terminated).toBe(true);
    expect(w.sent.at(-1)?.type).toBe('DISPOSE');
  });
});
