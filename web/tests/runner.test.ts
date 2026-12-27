import { describe, expect, it } from 'vitest';
import type { RunSettings } from '../src/models/simulation.model';
import { SimulationRunner } from '../src/simulation/runner';
import { APM, Harness, makeFactory, project, settings } from './fakes';

function setup(over: Partial<RunSettings> = {}, durationMcs = 50) {
  const h = new Harness();
  const factory = makeFactory();
  const runner = new SimulationRunner(factory, h.post, h.clock, h.schedule);
  runner.handle({ type: 'LOAD', project: project(durationMcs), settings: settings(over) });
  h.run();
  // Acknowledge frames as the UI does.
  const ackAll = () => {
    for (let i = 0; i < 2000 && (h.queue.length > 0 || pendingAck()); i++) {
      if (pendingAck()) {
        runner.handle({ type: 'FRAME_ACK' });
      }
      h.run(1);
    }
  };
  let acked = 0;
  const pendingAck = () => {
    const frames = h.of('FRAME').length;
    if (frames > acked) {
      acked = frames;
      return true;
    }
    return false;
  };
  return { h, runner, engine: () => factory.engines.at(-1)!, factory, ackAll };
}

describe('SimulationRunner', () => {
  it('initialises in batches, then reports READY with a t = 0 sample and record', () => {
    const { h, runner, engine } = setup();
    expect(h.of('PROGRESS').length).toBeGreaterThan(0);
    expect(h.of('READY')).toHaveLength(1);
    expect(h.of('READY')[0]!.project.name).toBe('test');
    expect(engine().isReady()).toBe(true);
    expect(runner.currentStatus()).toBe('ready');
    expect(runner.samples().map((s) => s.mcs)).toEqual([0]);
    expect(h.of('RECORD').map((r) => r.mcs)).toEqual([0]);
    expect(h.of('FRAME').length).toBeGreaterThan(0);
  });

  it('play advances the engine and samples exactly at protocol times', () => {
    const { h, runner, engine, ackAll } = setup();
    runner.handle({ type: 'PLAY' });
    ackAll();
    expect(runner.currentStatus()).toBe('completed');
    expect(engine().mcs()).toBe(50);
    expect(h.of('COMPLETED')).toHaveLength(1);
    const times = runner.samples().map((s) => s.mcs);
    expect(times).toEqual([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 30, 40, 50]);
    // Statistics are taken from an annealed copy by default.
    expect(runner.samples().every((s) => s.annealing_mcs === 2)).toBe(true);
  });

  it('records a replay frame at every whole MCS by default', () => {
    const { h, runner, ackAll } = setup({}, 12);
    runner.handle({ type: 'PLAY' });
    ackAll();
    expect(h.of('RECORD').map((r) => r.mcs)).toEqual([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]);
  });

  it('follows a coarser recording interval', () => {
    const { h, runner, ackAll } = setup({}, 20);
    runner.handle({ type: 'SET_RECORD_INTERVAL', intervalMcs: 4 });
    runner.handle({ type: 'PLAY' });
    ackAll();
    expect(h.of('RECORD').map((r) => r.mcs)).toEqual([0, 4, 8, 12, 16, 20]);
    runner.handle({ type: 'SET_RECORD_INTERVAL', intervalMcs: 0 });
    expect(h.of('ERROR').at(-1)?.command).toBe('SET_RECORD_INTERVAL');
  });

  it('autoplay starts the run as soon as the initial condition is ready', () => {
    const h = new Harness();
    const runner = new SimulationRunner(makeFactory(), h.post, h.clock, h.schedule);
    runner.handle({ type: 'LOAD', project: project(5), settings: settings(), autoplay: true });
    for (let i = 0; i < 500 && h.queue.length > 0; i++) {
      runner.handle({ type: 'FRAME_ACK' });
      h.run(1);
    }
    expect(h.of('STATUS').map((s) => s.status)).toEqual(['initializing', 'ready', 'running', 'completed']);
  });

  it('pause stops advancement and continue resumes it', () => {
    const { h, runner, engine, ackAll } = setup();
    runner.handle({ type: 'PLAY' });
    h.run(1);
    runner.handle({ type: 'PAUSE' });
    const attempts = engine().attempts();
    h.run(100);
    expect(engine().attempts()).toBe(attempts);
    expect(runner.currentStatus()).toBe('paused');
    runner.handle({ type: 'PLAY' });
    ackAll();
    expect(runner.currentStatus()).toBe('completed');
  });

  it('stop ends the run: the state stays exportable but cannot continue', () => {
    const { h, runner, engine, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 3 });
    ackAll();
    runner.handle({ type: 'PLAY' });
    h.run(1);
    runner.handle({ type: 'STOP' });
    expect(runner.currentStatus()).toBe('stopped');
    const attempts = engine().attempts();
    h.run(100);
    expect(engine().attempts()).toBe(attempts);
    // The final state is recorded for replay.
    expect(h.of('RECORD').at(-1)!.mcs).toBe(engine().mcs());
    runner.handle({ type: 'PLAY' });
    runner.handle({ type: 'STEP', mcs: 1 });
    expect(h.of('ERROR').map((e) => e.message)).toEqual([
      expect.stringMatching(/ended/),
      expect.stringMatching(/ended/),
    ]);
    runner.handle({ type: 'EXPORT_DATA', requestId: 1 });
    expect(h.of('EXPORT')[0]).toMatchObject({ status: 'stopped' });
    runner.handle({ type: 'REQUEST_SNAPSHOT', requestId: 2, annealed: false });
    expect(h.of('SNAPSHOT')).toHaveLength(1);
  });

  it('step advances exactly the requested number of MCS', () => {
    const { runner, engine, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 3 });
    ackAll();
    expect(engine().mcs()).toBe(3);
    expect(runner.currentStatus()).toBe('paused');
    runner.handle({ type: 'STEP', mcs: 12 });
    ackAll();
    expect(engine().mcs()).toBe(15);
  });

  it('rejects invalid steps and steps past the duration', () => {
    const { h, runner } = setup();
    runner.handle({ type: 'STEP', mcs: 0 });
    runner.handle({ type: 'STEP', mcs: 1.5 });
    runner.handle({ type: 'STEP', mcs: 60 });
    expect(h.of('ERROR').map((e) => e.command)).toEqual(['STEP', 'STEP', 'STEP']);
  });

  it('applies backpressure: no second streaming frame until the first is acknowledged', () => {
    const { h, runner } = setup();
    runner.handle({ type: 'SET_RECORD_INTERVAL', intervalMcs: 1000 });
    runner.handle({ type: 'FRAME_ACK' });
    h.clear();
    runner.handle({ type: 'PLAY' });
    h.run(6, 50); // several ticks, well before completion
    expect(runner.currentStatus()).toBe('running');
    expect(h.of('FRAME')).toHaveLength(1);
    runner.handle({ type: 'FRAME_ACK' });
    h.run(1, 50);
    expect(h.of('FRAME')).toHaveLength(2);
  });

  it('sends the final frame of a transition before its status message', () => {
    const { h, runner, ackAll } = setup();
    h.clear();
    runner.handle({ type: 'STEP', mcs: 5 });
    // Do not acknowledge anything: the transition frame must still be delivered.
    h.run(200, 5);
    const lastFrame = h.messages.map((m, i) => ({ m, i })).filter(({ m }) => m.type === 'FRAME').at(-1)!;
    const paused = h.messages.findIndex((m) => m.type === 'STATUS' && m.status === 'paused');
    expect(lastFrame.i).toBeLessThan(paused);
    expect((lastFrame.m as { mcs: number }).mcs).toBe(5);
    ackAll();
  });

  it('reports completion; extending the duration makes the run resumable', () => {
    const { h, runner, ackAll } = setup({}, 5);
    runner.handle({ type: 'PLAY' });
    ackAll();
    expect(runner.currentStatus()).toBe('completed');
    runner.handle({ type: 'UPDATE_PARAMETERS', durationMcs: 8 });
    expect(runner.currentStatus()).toBe('paused');
    runner.handle({ type: 'PLAY' });
    ackAll();
    expect(runner.currentStatus()).toBe('completed');
    expect(h.of('COMPLETED').map((c) => c.mcs)).toEqual([5, 8]);
  });

  it('keeps the current simulation when a new project is invalid', () => {
    const { h, runner, engine } = setup();
    const before = engine();
    const bad = project();
    bad.simulation.width = 1;
    runner.handle({ type: 'LOAD', project: bad, settings: settings() });
    expect(h.of('ERROR').at(-1)).toMatchObject({ command: 'LOAD' });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/width/);
    const unnamed = project();
    unnamed.name = ' ';
    runner.handle({ type: 'LOAD', project: unnamed, settings: settings() });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/name/);
    expect(before.freed).toBe(false);
    expect(engine()).toBe(before);
  });

  it('loading again replaces the engine and clears the history', () => {
    const { h, runner, factory, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 4 });
    ackAll();
    h.clear();
    runner.handle({ type: 'LOAD', project: project(), settings: settings() });
    h.run();
    expect(factory.engines).toHaveLength(2);
    expect(factory.engines[0]!.freed).toBe(true);
    expect(runner.samples().map((s) => s.mcs)).toEqual([0]);
    expect(h.of('RECORD').map((r) => r.mcs)).toEqual([0]);
  });

  it('forwards live parameter changes and validates them in the engine', () => {
    const { h, runner, engine } = setup();
    runner.handle({ type: 'UPDATE_PARAMETERS', temperature: 4, lambdaArea: 2 });
    expect(engine().temperature).toBe(4);
    expect(engine().lambda).toBe(2);
    runner.handle({ type: 'UPDATE_PARAMETERS', temperature: -1 });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/temperature/);
    runner.handle({ type: 'UPDATE_PARAMETERS', durationMcs: -3 });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/Duration/);
    runner.handle({ type: 'UPDATE_PARAMETERS', settings: { speedMcsPerSecond: -1 } });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/Speed/);
  });

  it('uses raw statistics when annealing is switched off', () => {
    const { runner, engine, ackAll } = setup({ annealedStatistics: false });
    runner.handle({ type: 'STEP', mcs: 2 });
    ackAll();
    expect(engine().annealCalls).toBe(0);
    expect(runner.samples().every((s) => s.annealing_mcs === 0)).toBe(true);
  });

  it('switching annealed statistics before the run advances measures t = 0 again', () => {
    const { h, runner } = setup();
    expect(runner.samples().map((s) => s.annealing_mcs)).toEqual([2]);
    runner.handle({ type: 'UPDATE_PARAMETERS', settings: { annealedStatistics: false } });
    expect(h.of('SAMPLES_RESET').at(-1)?.annealed).toBe(false);
    expect(runner.samples().map((s) => [s.mcs, s.annealing_mcs])).toEqual([[0, 0]]);
    expect(h.messages.map((m) => m.type === 'MEASUREMENTS').lastIndexOf(true)).toBeGreaterThan(h.messages.map((m) => m.type === 'SAMPLES_RESET').lastIndexOf(true));
  });

  it('refuses to switch annealed statistics once the run has advanced', () => {
    const { h, runner, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 2 });
    ackAll();
    runner.handle({ type: 'UPDATE_PARAMETERS', settings: { annealedStatistics: false } });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/fixed once the run has advanced/);
    expect(h.of('SETTINGS').at(-1)?.settings.annealedStatistics).toBe(true);
    expect(h.of('SAMPLES_RESET')).toHaveLength(0);
    runner.handle({ type: 'STEP', mcs: 1 });
    ackAll();
    expect(runner.samples().every((s) => s.annealing_mcs === 2)).toBe(true);
  });

  it('unload drops a simulation that is still initialising', () => {
    const h = new Harness();
    const factory = makeFactory();
    const runner = new SimulationRunner(factory, h.post, h.clock, h.schedule);
    runner.handle({ type: 'LOAD', project: project(50), settings: settings() });
    runner.handle({ type: 'UNLOAD' });
    h.run();
    expect(factory.engines.at(-1)!.freed).toBe(true);
    expect(h.of('READY')).toHaveLength(0);
    expect(h.of('ERROR')).toHaveLength(0);
    expect(h.of('STATUS').at(-1)?.status).toBe('loading');
    expect(runner.currentStatus()).toBe('loading');
  });

  it('a failing tick reports the error status, at the time reached, before the error', () => {
    const { h, runner, engine, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 3 });
    ackAll();
    engine().runAttempts = () => {
      throw new Error('engine exploded');
    };
    runner.handle({ type: 'PLAY' });
    h.run(5);
    const status = h.messages.map((m) => m.type === 'STATUS' && m.status === 'error').lastIndexOf(true);
    const error = h.messages.map((m) => m.type === 'ERROR').lastIndexOf(true);
    expect(status).toBeGreaterThanOrEqual(0);
    expect(error).toBeGreaterThan(status);
    expect(h.of('STATUS').at(-1)?.mcs).toBe(3);
    expect(runner.currentStatus()).toBe('error');
  });

  it('throttles to the requested speed', () => {
    const { h, runner, engine } = setup({ speedMcsPerSecond: 10 });
    runner.handle({ type: 'PLAY' });
    const start = h.now;
    for (let i = 0; i < 400 && h.now - start < 1000; i++) {
      runner.handle({ type: 'FRAME_ACK' });
      h.run(1, 5);
    }
    // ≈ 10 MCS after one simulated second (allowing one batch of slack).
    expect(engine().mcs()).toBeGreaterThanOrEqual(9);
    expect(engine().mcs()).toBeLessThanOrEqual(11);
  });

  it('exports the measurement history with its project', () => {
    const { h, runner, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 2 });
    ackAll();
    runner.handle({ type: 'EXPORT_DATA', requestId: 7 });
    const ex = h.of('EXPORT')[0]!;
    expect(ex.requestId).toBe(7);
    expect(ex.samples.map((s) => s.mcs)).toEqual([0, 1, 2]);
    expect(ex.annealingMcs).toBe(2);
    expect(ex.project.simulation.seed).toBe(1);
    expect(ex.mcs).toBe(2);
  });

  it('parses and serialises projects, reporting errors against the request', () => {
    const h = new Harness();
    const runner = new SimulationRunner(makeFactory(), h.post, h.clock, h.schedule);
    runner.handle({ type: 'PARSE_PROJECT', requestId: 4, text: JSON.stringify(project()) });
    expect(h.of('PROJECT')[0]).toMatchObject({ requestId: 4, project: { name: 'test' } });
    runner.handle({ type: 'PARSE_PROJECT', requestId: 5, text: '{}' });
    expect(h.of('ERROR')[0]).toMatchObject({ requestId: 5, command: 'PARSE_PROJECT' });
    runner.handle({ type: 'SERIALIZE_PROJECT', requestId: 6, project: project() });
    expect(h.of('PROJECT_YAML')[0]?.yaml).toMatch(/^# TissueSim project/);
  });

  it('refuses commands before initialisation', () => {
    const h = new Harness();
    const runner = new SimulationRunner(makeFactory(), h.post, h.clock, h.schedule);
    runner.handle({ type: 'PLAY' });
    expect(h.of('ERROR')[0]?.message).toMatch(/No simulation/);
  });

  it('snapshot requests return the annealed lattice', () => {
    const { h, runner } = setup();
    runner.handle({ type: 'REQUEST_SNAPSHOT', requestId: 3, annealed: true });
    const s = h.of('SNAPSHOT')[0]!;
    expect(s.annealingMcs).toBe(2);
    expect(Array.from(s.lattice)).toEqual([0, 1, 2, 0]);
    expect(s.measurements.annealing_mcs).toBe(2);
  });

  it('measures attempts in whole MCS units of the engine', () => {
    const { runner, engine, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 1 });
    ackAll();
    expect(engine().attempts()).toBe(APM);
  });
});
