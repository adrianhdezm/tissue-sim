import { describe, expect, it } from 'vitest';
import { SimulationRunner } from '../src/simulation/runner';
import { APM, Harness, experiment, makeFactory, settings } from './fakes';

function setup(over = {}) {
  const h = new Harness();
  const factory = makeFactory();
  const runner = new SimulationRunner(factory, h.post, h.clock, h.schedule);
  runner.handle({ type: 'INITIALIZE', experiment: experiment(), settings: settings(over) });
  h.run();
  // Acknowledge frames as the UI does.
  const ackAll = () => {
    for (let i = 0; i < 2000 && (h.queue.length > 0 || pendingAck()); i++) {
      if (pendingAck()) runner.handle({ type: 'FRAME_ACK' });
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
  it('initialises in batches, then reports READY with a t = 0 sample', () => {
    const { h, runner, engine } = setup();
    expect(h.of('PROGRESS').length).toBeGreaterThan(0);
    expect(h.of('READY')).toHaveLength(1);
    expect(engine().isReady()).toBe(true);
    expect(runner.currentStatus()).toBe('paused');
    expect(runner.samples().map((s) => s.mcs)).toEqual([0]);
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
    // Paper convention: statistics from an annealed copy.
    expect(runner.samples().every((s) => s.annealing_mcs === 2)).toBe(true);
  });

  it('pause stops advancement', () => {
    const { h, runner, engine } = setup();
    runner.handle({ type: 'PLAY' });
    h.run(1);
    runner.handle({ type: 'PAUSE' });
    const attempts = engine().attempts();
    h.run(100);
    expect(engine().attempts()).toBe(attempts);
    expect(runner.currentStatus()).toBe('paused');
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

  it('rejects invalid steps and steps past the maximum', () => {
    const { h, runner } = setup();
    runner.handle({ type: 'STEP', mcs: 0 });
    runner.handle({ type: 'STEP', mcs: 1.5 });
    runner.handle({ type: 'STEP', mcs: 60 });
    expect(h.of('ERROR').map((e) => e.command)).toEqual(['STEP', 'STEP', 'STEP']);
  });

  it('applies backpressure: no second streaming frame until the first is acknowledged', () => {
    const { h, runner } = setup({ maxMcs: 50 });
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

  it('reports completion and refuses to play past the maximum', () => {
    const { h, runner, ackAll } = setup({ maxMcs: 5 });
    runner.handle({ type: 'PLAY' });
    ackAll();
    expect(runner.currentStatus()).toBe('completed');
    runner.handle({ type: 'PLAY' });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/maximum/);
    // Raising the maximum makes the run resumable.
    runner.handle({ type: 'UPDATE_PARAMETERS', settings: { maxMcs: 8 } });
    expect(runner.currentStatus()).toBe('paused');
  });

  it('keeps the current simulation when a reset configuration is invalid', () => {
    const { h, runner, engine } = setup();
    const before = engine();
    const bad = experiment();
    bad.simulation.width = 1;
    runner.handle({ type: 'RESET', experiment: bad, settings: settings() });
    expect(h.of('ERROR').at(-1)).toMatchObject({ command: 'RESET' });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/width/);
    expect(before.freed).toBe(false);
    expect(engine()).toBe(before);
  });

  it('reset replaces the engine and clears the history', () => {
    const { h, runner, factory, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 4 });
    ackAll();
    runner.handle({ type: 'RESET', experiment: experiment(), settings: settings() });
    h.run();
    expect(factory.engines).toHaveLength(2);
    expect(factory.engines[0]!.freed).toBe(true);
    expect(runner.samples().map((s) => s.mcs)).toEqual([0]);
  });

  it('forwards live parameter changes and validates them in the engine', () => {
    const { h, runner, engine } = setup();
    runner.handle({ type: 'UPDATE_PARAMETERS', temperature: 4, lambdaArea: 2 });
    expect(engine().temperature).toBe(4);
    expect(engine().lambda).toBe(2);
    runner.handle({ type: 'UPDATE_PARAMETERS', temperature: -1 });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/temperature/);
    runner.handle({ type: 'UPDATE_PARAMETERS', settings: { maxMcs: -3 } });
    expect(h.of('ERROR').at(-1)?.message).toMatch(/Max MCS/);
  });

  it('uses raw statistics when annealing is switched off', () => {
    const { runner, engine, ackAll } = setup({ annealedStatistics: false });
    runner.handle({ type: 'STEP', mcs: 2 });
    ackAll();
    expect(engine().annealCalls).toBe(0);
    expect(runner.samples().every((s) => s.annealing_mcs === 0)).toBe(true);
  });

  it('throttles to the requested speed', () => {
    const { h, runner, engine } = setup({ speedMcsPerSecond: 10, maxMcs: 50 });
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

  it('exports the measurement history with its configuration', () => {
    const { h, runner, ackAll } = setup();
    runner.handle({ type: 'STEP', mcs: 2 });
    ackAll();
    runner.handle({ type: 'EXPORT_DATA', requestId: 7 });
    const ex = h.of('EXPORT')[0]!;
    expect(ex.requestId).toBe(7);
    expect(ex.samples.map((s) => s.mcs)).toEqual([0, 1, 2]);
    expect(ex.annealingMcs).toBe(2);
    expect(ex.experiment.simulation.seed).toBe(1);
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
