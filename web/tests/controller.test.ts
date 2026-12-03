import { describe, expect, it } from 'vitest';
import { SimulationController, type WorkerLike } from '../src/simulation/controller';
import type { WorkerCommand, WorkerResponse } from '../src/simulation/protocol';
import { measurement, project, settings } from './fakes';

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
    c.load(project(), settings(), true);
    c.play();
    c.step(5);
    c.pause();
    c.stop();
    c.updateParameters({ temperature: 3 });
    c.setRecordInterval(4);
    expect(w.sent.map((m) => m.type)).toEqual(['LOAD', 'PLAY', 'STEP', 'PAUSE', 'STOP', 'UPDATE_PARAMETERS', 'SET_RECORD_INTERVAL']);
    expect(w.sent[0]).toMatchObject({ type: 'LOAD', autoplay: true });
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
      type: 'EXPORT', requestId: req.requestId, columns: ['mcs'], samples: [], project: project(),
      settings: settings(), engineVersion: 'x', annealingMcs: 2, status: 'paused', mcs: 3,
    });
    const payload = await pending;
    expect(payload.annealingMcs).toBe(2);
    expect(seen).toEqual(['m3', 'paused']);
  });

  it('rejects a failed request without raising a general error', async () => {
    const w = new FakeWorker();
    const c = new SimulationController(w);
    const errors: string[] = [];
    c.on('error', (msg) => errors.push(msg));
    const pending = c.requestSnapshot(true);
    const req = w.sent.at(-1) as Extract<WorkerCommand, { type: 'REQUEST_SNAPSHOT' }>;
    w.emit({ type: 'ERROR', message: 'The simulation is still being initialised.', command: 'REQUEST_SNAPSHOT', requestId: req.requestId });
    await expect(pending).rejects.toThrow(/initialised/);
    w.emit({ type: 'ERROR', message: 'Stepping too far', command: 'STEP' });
    w.onerror?.({ message: 'boom', preventDefault: () => undefined } as ErrorEvent);
    expect(errors).toEqual(['Stepping too far', 'Simulation worker failed: boom']);
  });

  it('round-trips project files through the engine', async () => {
    const w = new FakeWorker();
    const c = new SimulationController(w);
    const parsed = c.parseProject('name: x');
    const p = w.sent.at(-1) as Extract<WorkerCommand, { type: 'PARSE_PROJECT' }>;
    expect(p.text).toBe('name: x');
    w.emit({ type: 'PROJECT', requestId: p.requestId, project: project() });
    expect((await parsed).name).toBe('test');
    const saved = c.serializeProject(project());
    const s = w.sent.at(-1) as Extract<WorkerCommand, { type: 'SERIALIZE_PROJECT' }>;
    w.emit({ type: 'PROJECT_YAML', requestId: s.requestId, yaml: 'name: test\n' });
    expect(await saved).toBe('name: test\n');
  });

  it('dispatches engine, record and ready events', () => {
    const w = new FakeWorker();
    const c = new SimulationController(w);
    const seen: string[] = [];
    c.on('engine', (info) => seen.push(`engine:${info.examples.length}`));
    c.on('record', (r) => seen.push(`record:${r.mcs}`));
    w.emit({ type: 'ENGINE_READY', engineVersion: '1', defaultProject: project(), examples: [project(), project()] });
    w.emit({ type: 'RECORD', mcs: 4, lattice: new Uint32Array(4), cellTypes: new Uint8Array(2), width: 2, height: 2 });
    expect(seen).toEqual(['engine:2', 'record:4']);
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
