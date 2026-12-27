/**
 * Worker-side driver of the WebAssembly engine.
 *
 * All Monte Carlo work happens in the Rust engine; this class only decides *how much* of it
 * to run per scheduler tick so that the worker stays responsive to PAUSE / STOP / LOAD /
 * UPDATE_PARAMETERS messages, takes measurements exactly at the protocol sample times,
 * records lattice states for replay at whole MCS, and never floods the main thread with
 * display frames (one frame in flight until FRAME_ACK).
 */

import type { WorkerCommand, WorkerResponse } from './protocol';
import type { FieldName, Measurements, Project, ProtocolConfig, SimulationConfig } from '@/models/project.model';
import type { RunSettings, SimulationStatus, SlicePosition, VolumeSlices } from '@/models/simulation.model';

/** Subset of the wasm `TissueSimulation` class used by the runner. */
export interface Engine {
  advanceInitialization(maxAttempts: number): boolean;
  initializationProgress(): number;
  isReady(): boolean;
  runAttempts(attempts: number): void;
  runUntilMcs(mcs: number): void;
  getLattice(): Uint32Array;
  getCellTypes(): Uint8Array;
  getMeasurements(): Measurements;
  annealedState(mcs: number): { lattice: Uint32Array; cellTypes: Uint8Array; measurements: Measurements };
  setTemperature(value: number): void;
  setAreaConstraint(value: number): void;
  width(): number;
  height(): number;
  mcs(): number;
  attempts(): number;
  accepted(): number;
  attemptsPerMcs(): number;
  stateHash(): string;
  /** Morphogenesis fields (absent from engines without the extension). */
  fieldNames?(): string[];
  getField?(name: string): Float32Array | undefined;
  /** 3D lattices (absent from engines without them, which are 2D). */
  depth?(): number;
  /** Cell ids of the slice perpendicular to `axis` (0 = x, 1 = y, 2 = z) at `at`. */
  getSlice?(axis: number, at: number): Uint32Array;
  getFieldSlice?(name: string, axis: number, at: number): Float32Array | undefined;
  typeNames?(): string[];
  free(): void;
}

/** Creates engines and exposes engine-level helpers (all backed by Rust in production). */
export interface EngineFactory {
  /** An engine for `config`; with `pif`, its initial cells come from that PIF text. */
  create(config: SimulationConfig, pif?: string): Engine;
  sampleTimes(protocol: ProtocolConfig): number[];
  /** Throws with a descriptive message if the project is invalid or the browser cannot run it. */
  validateProject(project: Project, hasPif: boolean): void;
  /** Parses a YAML/JSON project document into a complete, validated project. */
  parseProject(text: string): Project;
  /** Serialises a project as a complete YAML document. */
  projectToYaml(project: Project): string;
  /** Validates a project; returns why it cannot run in the browser (empty when it can). */
  browserIssues(project: Project, hasPif: boolean): string[];
  /** Reads a PIF text for a configuration; returns its number of cells (throws on a bad file). */
  checkPif(config: SimulationConfig, text: string): number;
  readonly version: string;
  readonly columns: string[];
}

export type Post = (message: WorkerResponse, transfer?: Transferable[]) => void;
export type Scheduler = (callback: () => void, delayMs: number) => void;

/** Target wall-clock duration of one batch of engine work. */
export const TICK_MS = 24;
/** Minimum interval between frames. */
export const FRAME_INTERVAL_MS = 33;
/** Minimum interval between raw measurements attached to frames. */
export const FRAME_MEASUREMENT_INTERVAL_MS = 250;
/** Largest run length accepted from the UI. */
export const MAX_DURATION_MCS = 1e9;

export class SimulationRunner {
  private engine: Engine | null = null;
  private project: Project | null = null;
  private settings: RunSettings | null = null;
  private status: SimulationStatus = 'loading';
  private autoplay = false;
  private sampleTimes: number[] = [];
  private nextSample = 0;
  private history: Measurements[] = [];
  private stopAtMcs: number | null = null;
  private tickScheduled = false;
  private generation = 0;

  private recordInterval = 1;
  private nextRecordMcs = 0;
  private lastRecordedMcs = -1;

  private awaitingAck = false;
  private lastFrameAt = -Infinity;
  private lastFrameMeasurementAt = -Infinity;
  /**
   * Wall-clock cost of the last frame and of the last frame measurement. On large 3D
   * lattices (millions of sites) both take long, so they are spaced out to keep the
   * simulation itself at least ~80% of the worker's time.
   */
  private frameCostMs = 0;
  private measurementCostMs = 0;
  private lastStateHash = '';

  private attemptsPerMs = 2000;
  private elapsedMs = 0;
  private runStartClock = 0;
  private runStartAttempts = 0;
  private rateWindow: { t: number; attempts: number }[] = [];

  /** 3D: the slices frames carry. */
  private depth = 1;
  private slice: SlicePosition = { x: 0, y: 0, z: 0 };

  constructor(
    private readonly factory: EngineFactory,
    private readonly post: Post,
    private readonly clock: () => number = () => performance.now(),
    private readonly schedule: Scheduler = (cb, ms) => setTimeout(cb, ms),
  ) {}

  /** Processes one command; failures are reported as ERROR responses. */
  handle(command: WorkerCommand): void {
    try {
      this.dispatch(command);
    } catch (error) {
      const requestId = 'requestId' in command ? command.requestId : undefined;
      this.post({ type: 'ERROR', message: errorMessage(error), command: command.type, ...(requestId !== undefined ? { requestId } : {}) });
    }
  }

  /** Measurement history (for tests and export). */
  samples(): readonly Measurements[] {
    return this.history;
  }

  currentStatus(): SimulationStatus {
    return this.status;
  }

  private dispatch(command: WorkerCommand): void {
    switch (command.type) {
      case 'LOAD':
        this.load(command.project, command.settings, command.autoplay ?? false, command.pif);
        return;
      case 'PLAY':
        this.play();
        return;
      case 'PAUSE':
        this.pause();
        return;
      case 'STEP':
        this.step(command.mcs);
        return;
      case 'STOP':
        this.stop();
        return;
      case 'UNLOAD':
        this.unload();
        return;
      case 'UPDATE_PARAMETERS':
        this.updateParameters(command);
        return;
      case 'SET_RECORD_INTERVAL':
        this.setRecordInterval(command.intervalMcs);
        return;
      case 'REQUEST_SNAPSHOT':
        this.snapshot(command.requestId, command.annealed);
        return;
      case 'EXPORT_DATA':
        this.exportData(command.requestId);
        return;
      case 'PARSE_PROJECT':
        this.post({ type: 'PROJECT', requestId: command.requestId, project: this.factory.parseProject(command.text) });
        return;
      case 'SERIALIZE_PROJECT':
        this.post({ type: 'PROJECT_YAML', requestId: command.requestId, yaml: this.factory.projectToYaml(command.project) });
        return;
      case 'CHECK_PROJECT':
        this.post({ type: 'PROJECT_ISSUES', requestId: command.requestId, issues: this.factory.browserIssues(command.project, command.hasPif) });
        return;
      case 'CHECK_PIF':
        this.post({ type: 'PIF_CHECKED', requestId: command.requestId, cells: this.factory.checkPif(command.simulation, command.text) });
        return;
      case 'FRAME_ACK':
        this.awaitingAck = false;
        return;
      case 'SET_SLICE':
        this.setSlice(command.position);
        return;
      case 'REQUEST_VOLUME':
        this.volume(command.requestId);
        return;
      case 'DISPOSE':
        this.generation++;
        this.engine?.free();
        this.engine = null;
        this.status = 'loading';
        return;
    }
  }

  /** (Re)initialises from `project`; with `autoplay` the run starts once it is ready. */
  private load(project: Project, settings: RunSettings, autoplay: boolean, pif?: string): void {
    validateSettings(settings);
    this.factory.validateProject(project, pif !== undefined);
    // Build the new engine first so that a configuration error leaves the old one intact.
    const engine = this.factory.create(project.simulation, project.simulation.initialization.pif !== undefined ? pif : undefined);
    this.engine?.free();
    this.engine = engine;
    this.generation++;
    this.project = structuredClone(project);
    this.settings = { ...settings };
    this.autoplay = autoplay;
    this.history = [];
    this.stopAtMcs = null;
    this.elapsedMs = 0;
    this.rateWindow = [];
    this.awaitingAck = false;
    this.frameCostMs = 0;
    this.measurementCostMs = 0;
    this.lastStateHash = '';
    this.recordInterval = 1;
    this.nextRecordMcs = 0;
    this.lastRecordedMcs = -1;
    this.depth = engine.depth?.() ?? 1;
    this.slice = {
      x: Math.floor(engine.width() / 2),
      y: Math.floor(engine.height() / 2),
      z: Math.floor(this.depth / 2),
    };
    this.computeSampleTimes();
    this.setStatus('initializing');
    this.post({ type: 'PROGRESS', phase: 'equilibrating', fraction: engine.initializationProgress() });
    this.requestFrame(true);
    this.scheduleTick(0);
  }

  private duration(): number {
    return this.project!.protocol.simulation_mcs;
  }

  private computeSampleTimes(): void {
    if (!this.project) {
      return;
    }
    const end = this.duration();
    const protocol: ProtocolConfig = {
      ...this.project.protocol,
      snapshot_mcs: this.project.protocol.snapshot_mcs.filter((t) => t <= end),
    };
    this.sampleTimes = this.factory.sampleTimes(protocol);
    const now = this.engine?.isReady() ? this.engine.mcs() : 0;
    const taken = new Set(this.history.map((m) => m.mcs));
    this.nextSample = this.sampleTimes.findIndex((t) => t > now || (t === now && !taken.has(t)));
    if (this.nextSample < 0) {
      this.nextSample = this.sampleTimes.length;
    }
  }

  private play(): void {
    const engine = this.requireReady();
    this.requireOpen();
    if (this.status === 'running') {
      return;
    }
    if (engine.mcs() >= this.duration()) {
      throw new Error(`The run already reached its duration of ${this.duration()} MCS; extend the duration or start again.`);
    }
    this.stopAtMcs = null;
    this.beginRunning();
  }

  private pause(): void {
    this.stopAtMcs = null;
    if (this.status === 'initializing') {
      this.autoplay = false;
      return;
    }
    if (this.status === 'running') {
      this.requestFrame(true);
      this.setStatus('paused');
    }
  }

  private step(mcs: number): void {
    if (!Number.isInteger(mcs) || mcs < 1) {
      throw new Error('Step size must be a positive integer number of MCS.');
    }
    const engine = this.requireReady();
    this.requireOpen();
    const target = Math.floor(engine.mcs() + 1e-9) + mcs;
    if (target > this.duration()) {
      throw new Error(`Stepping to ${target} MCS would exceed the run duration of ${this.duration()} MCS.`);
    }
    this.stopAtMcs = target;
    this.beginRunning();
  }

  /** Ends the run. The final state stays available for snapshots and export. */
  private stop(): void {
    this.requireReady();
    if (this.status === 'stopped' || this.status === 'completed') {
      return;
    }
    this.stopAtMcs = null;
    this.autoplay = false;
    this.recordFinal();
    this.requestFrame(true);
    this.setStatus('stopped');
  }

  /** Drops the engine, whatever its state: no project is open any more. */
  private unload(): void {
    this.generation++;
    this.engine?.free();
    this.engine = null;
    this.project = null;
    this.autoplay = false;
    this.stopAtMcs = null;
    this.history = [];
    this.sampleTimes = [];
    this.nextSample = 0;
    this.awaitingAck = false;
    this.setStatus('loading');
  }

  private requireOpen(): void {
    if (this.status === 'stopped' || this.status === 'completed') {
      throw new Error('This run has ended. Start a new run to simulate again.');
    }
  }

  private beginRunning(): void {
    const engine = this.requireReady();
    this.runStartClock = this.clock();
    this.runStartAttempts = engine.attempts();
    this.setStatus('running');
    this.scheduleTick(0);
  }

  private updateParameters(command: Extract<WorkerCommand, { type: 'UPDATE_PARAMETERS' }>): void {
    const engine = this.engine;
    if (command.temperature !== undefined) {
      this.requireReady().setTemperature(command.temperature);
      this.project!.simulation.temperature = command.temperature;
    }
    if (command.lambdaArea !== undefined) {
      this.requireReady().setAreaConstraint(command.lambdaArea);
      this.project!.simulation.lambda_area = command.lambdaArea;
    }
    if (command.durationMcs !== undefined && this.project) {
      const d = command.durationMcs;
      if (!Number.isInteger(d) || d < 1 || d > MAX_DURATION_MCS) {
        throw new Error('Duration must be an integer between 1 and 10⁹ MCS.');
      }
      const protocol = this.project.protocol;
      protocol.simulation_mcs = d;
      protocol.snapshot_mcs = protocol.snapshot_mcs.filter((t) => t <= d);
      this.computeSampleTimes();
      if (this.status === 'completed' && engine && engine.mcs() < d) {
        this.setStatus('paused');
      }
    }
    if (command.settings) {
      this.updateSettings(command.settings);
    }
  }

  private updateSettings(update: Partial<RunSettings>): void {
    const engine = this.engine;
    if (this.settings) {
      const next = { ...this.settings, ...update };
      validateSettings(next);
      const statisticsChanged = next.annealedStatistics !== this.settings.annealedStatistics;
      // One run measures one way: the history must never mix raw and annealed samples.
      if (statisticsChanged && engine?.isReady() && engine.attempts() > 0) {
        this.post({ type: 'SETTINGS', settings: { ...this.settings } });
        throw new Error('Annealed statistics are fixed once the run has advanced; start the run again to change them.');
      }
      this.settings = next;
      if (statisticsChanged && engine?.isReady() && this.history.length > 0) {
        this.history = [];
        this.post({ type: 'SAMPLES_RESET', annealed: next.annealedStatistics });
        this.computeSampleTimes();
        this.takeDueSamples();
      }
      // Restart the speed throttle window.
      if (engine?.isReady()) {
        this.runStartClock = this.clock();
        this.runStartAttempts = engine.attempts();
      }
    }
  }

  private setRecordInterval(interval: number): void {
    if (!Number.isInteger(interval) || interval < 1) {
      throw new Error('Recording interval must be a positive integer number of MCS.');
    }
    this.recordInterval = interval;
    const after = Math.max(this.lastRecordedMcs, -1);
    this.nextRecordMcs = (Math.floor(after / interval) + 1) * interval;
  }

  /** Moves the slices of a 3D run and sends a frame showing them. */
  private setSlice(position: SlicePosition): void {
    const engine = this.engine;
    if (!engine || this.depth === 1) {
      return;
    }
    const clamp = (v: number, n: number): number => (Number.isFinite(v) ? Math.min(n - 1, Math.max(0, Math.round(v))) : 0);
    this.slice = {
      x: clamp(position.x, engine.width()),
      y: clamp(position.y, engine.height()),
      z: clamp(position.z, this.depth),
    };
    this.requestFrame(true);
  }

  private volume(requestId: number): void {
    const engine = this.engine;
    if (!engine) {
      throw new Error('No simulation has been initialised.');
    }
    const lattice = engine.getLattice();
    const cellTypes = engine.getCellTypes();
    this.post(
      {
        type: 'VOLUME',
        requestId,
        lattice,
        cellTypes,
        width: engine.width(),
        height: engine.height(),
        depth: this.depth,
        mcs: engine.isReady() ? engine.mcs() : 0,
      },
      [lattice.buffer, cellTypes.buffer],
    );
  }

  /** Cell ids shown as the main picture: the lattice in 2D, the xy slice in 3D. */
  private picture(engine: Engine): Uint32Array {
    return this.depth > 1 && engine.getSlice ? engine.getSlice(2, this.slice.z) : engine.getLattice();
  }

  private snapshot(requestId: number, annealed: boolean): void {
    const engine = this.requireReady();
    const annealingMcs = annealed ? this.project!.protocol.annealing_mcs : 0;
    const state = annealed
      ? engine.annealedState(annealingMcs)
      : { lattice: engine.getLattice(), cellTypes: engine.getCellTypes(), measurements: engine.getMeasurements() };
    this.post(
      {
        type: 'SNAPSHOT',
        requestId,
        annealed,
        annealingMcs,
        lattice: state.lattice,
        cellTypes: state.cellTypes,
        width: engine.width(),
        height: engine.height(),
        mcs: engine.mcs(),
        seed: this.project!.simulation.seed,
        measurements: state.measurements,
        ...(this.depth > 1 ? { depth: this.depth, sliceZ: this.slice.z } : {}),
      },
      [state.lattice.buffer, state.cellTypes.buffer],
    );
  }

  private exportData(requestId: number): void {
    if (!this.project || !this.settings) {
      throw new Error('Nothing to export yet.');
    }
    this.post({
      type: 'EXPORT',
      requestId,
      columns: this.factory.columns,
      samples: [...this.history],
      project: structuredClone(this.project),
      settings: { ...this.settings },
      engineVersion: this.factory.version,
      annealingMcs: this.settings.annealedStatistics ? this.project.protocol.annealing_mcs : 0,
      status: this.status,
      mcs: this.engine?.isReady() ? this.engine.mcs() : 0,
    });
  }

  private requireReady(): Engine {
    if (!this.engine) {
      throw new Error('No simulation has been initialised.');
    }
    if (!this.engine.isReady()) {
      throw new Error('The simulation is still being initialised.');
    }
    return this.engine;
  }

  private setStatus(status: SimulationStatus): void {
    this.status = status;
    this.post({ type: 'STATUS', status, mcs: this.engine?.isReady() ? this.engine.mcs() : 0 });
  }

  private scheduleTick(delayMs: number): void {
    if (this.tickScheduled) {
      return;
    }
    this.tickScheduled = true;
    const generation = this.generation;
    this.schedule(() => {
      this.tickScheduled = false;
      if (generation !== this.generation) {
        // A reload happened while this tick was queued; the new run schedules its own.
        if (this.status === 'initializing' || this.status === 'running') {
          this.scheduleTick(0);
        }
        return;
      }
      try {
        this.tick();
      } catch (error) {
        this.fail(error);
      }
    }, delayMs);
  }

  /** A tick failed: the UI is told the status (at the last time it can read), then why. */
  private fail(error: unknown): void {
    let mcs = 0;
    try {
      mcs = this.engine?.isReady() ? this.engine.mcs() : 0;
    } catch {
      // The engine itself is broken; report t = 0.
    }
    this.status = 'error';
    this.post({ type: 'STATUS', status: 'error', mcs });
    this.post({ type: 'ERROR', message: errorMessage(error), command: null });
  }

  private tick(): void {
    if (this.status === 'initializing') {
      this.initializationTick();
    } else if (this.status === 'running') {
      this.runningTick();
    }
  }

  private budget(): number {
    return Math.max(10_000, Math.round(this.attemptsPerMs * TICK_MS));
  }

  private learnThroughput(attempts: number, ms: number): void {
    if (attempts >= 10_000 && ms > 0.5) {
      const measured = attempts / ms;
      this.attemptsPerMs = 0.7 * this.attemptsPerMs + 0.3 * measured;
    }
  }

  private initializationTick(): void {
    const engine = this.engine!;
    const batch = this.budget();
    const t0 = this.clock();
    const done = engine.advanceInitialization(batch);
    this.learnThroughput(batch, this.clock() - t0);
    this.post({ type: 'PROGRESS', phase: 'equilibrating', fraction: engine.initializationProgress() });
    if (!done) {
      this.requestFrame(false);
      this.scheduleTick(0);
      return;
    }
    this.post({
      type: 'READY',
      engineVersion: this.factory.version,
      width: engine.width(),
      height: engine.height(),
      depth: this.depth,
      typeNames: engine.typeNames?.() ?? ['dark', 'light'],
      attemptsPerMcs: engine.attemptsPerMcs(),
      project: structuredClone(this.project!),
      columns: this.factory.columns,
    });
    this.takeDueSamples();
    this.takeDueRecords();
    this.requestFrame(true);
    this.setStatus('ready');
    if (this.autoplay) {
      this.autoplay = false;
      this.beginRunning();
    }
  }

  private runningTick(): void {
    const engine = this.engine!;
    const settings = this.settings!;
    const apm = engine.attemptsPerMcs();
    const now = this.clock();
    const duration = this.duration();
    let budget = this.budget();
    if (settings.speedMcsPerSecond > 0 && this.stopAtMcs === null) {
      const allowed =
        (settings.speedMcsPerSecond * apm * (now - this.runStartClock)) / 1000 -
        (engine.attempts() - this.runStartAttempts);
      if (allowed < 1) {
        this.requestFrame(false);
        this.scheduleTick(8);
        return;
      }
      budget = Math.min(budget, Math.floor(allowed));
    }
    const boundaryMcs = Math.min(
      this.sampleTimes[this.nextSample] ?? Infinity,
      this.nextRecordMcs,
      this.stopAtMcs ?? Infinity,
      duration,
    );
    const remaining = boundaryMcs * apm - engine.attempts();
    const n = Math.max(0, Math.min(budget, remaining));
    const t0 = this.clock();
    if (n > 0) {
      engine.runAttempts(n);
    }
    const dt = this.clock() - t0;
    this.learnThroughput(n, dt);
    this.elapsedMs += dt;
    this.rateWindow.push({ t: this.clock(), attempts: engine.attempts() });
    while (this.rateWindow.length > 2 && this.rateWindow[0]!.t < this.clock() - 1000) {
      this.rateWindow.shift();
    }

    this.takeDueSamples();
    this.takeDueRecords();
    const mcs = engine.mcs();
    // Transitions post their final frame *before* the status message, so the UI never
    // shows a new status next to an older frame (messages are delivered in order).
    if (mcs >= duration) {
      this.stopAtMcs = null;
      this.recordFinal();
      this.requestFrame(true);
      this.setStatus('completed');
      this.post({ type: 'COMPLETED', mcs });
      return;
    }
    if (this.stopAtMcs !== null && mcs >= this.stopAtMcs) {
      this.stopAtMcs = null;
      this.requestFrame(true);
      this.setStatus('paused');
      return;
    }
    this.requestFrame(false);
    this.scheduleTick(0);
  }

  /** Records every sample time the clock has reached. */
  private takeDueSamples(): void {
    const engine = this.engine!;
    const mcs = engine.mcs();
    while (this.nextSample < this.sampleTimes.length && this.sampleTimes[this.nextSample]! <= mcs + 1e-9) {
      const annealed = this.settings!.annealedStatistics;
      const sample = annealed
        ? engine.annealedState(this.project!.protocol.annealing_mcs).measurements
        : engine.getMeasurements();
      this.history.push(sample);
      this.post({ type: 'MEASUREMENTS', sample, annealed });
      this.nextSample++;
    }
  }

  /** Sends a replay frame when the clock sits on the next recording time. */
  private takeDueRecords(): void {
    const engine = this.engine!;
    const mcs = engine.mcs();
    if (mcs + 1e-9 < this.nextRecordMcs) {
      return;
    }
    this.postRecord();
    this.nextRecordMcs = (Math.floor(mcs / this.recordInterval) + 1) * this.recordInterval;
  }

  /** Records the state at the end of a run if it is not on the recording grid. */
  private recordFinal(): void {
    if (this.engine && this.engine.mcs() > this.lastRecordedMcs) {
      this.postRecord();
    }
  }

  private postRecord(): void {
    const engine = this.engine!;
    const lattice = this.picture(engine);
    const cellTypes = engine.getCellTypes();
    const mcs = engine.mcs();
    this.lastRecordedMcs = mcs;
    this.post({ type: 'RECORD', mcs, lattice, cellTypes, width: engine.width(), height: engine.height() }, [
      lattice.buffer,
      cellTypes.buffer,
    ]);
  }

  /**
   * Streaming frames (`force = false`) are rate-limited and wait for FRAME_ACK, so at most
   * one is in flight. Forced frames mark state transitions (ready, pause, step end,
   * completion, stop, reload); they are rare and always sent, so the last frame the UI
   * receives matches the state it is told about.
   */
  private requestFrame(force: boolean): void {
    const engine = this.engine;
    if (!engine) {
      return;
    }
    const now = this.clock();
    if (!force && (this.awaitingAck || now - this.lastFrameAt < Math.max(FRAME_INTERVAL_MS, 4 * this.frameCostMs))) {
      return;
    }
    this.awaitingAck = true;
    this.lastFrameAt = now;
    const lattice = this.picture(engine);
    const cellTypes = engine.getCellTypes();
    const ready = engine.isReady();
    let measurements: Measurements | null = null;
    if (ready && (force || now - this.lastFrameMeasurementAt >= Math.max(FRAME_MEASUREMENT_INTERVAL_MS, 10 * this.measurementCostMs))) {
      const t0 = this.clock();
      measurements = engine.getMeasurements();
      // The state hash reads the whole lattice too: refresh it with the measurements.
      this.lastStateHash = engine.stateHash();
      this.measurementCostMs = this.clock() - t0;
      this.lastFrameMeasurementAt = now;
    } else if (!ready || this.lastStateHash === '') {
      this.lastStateHash = engine.stateHash();
    }
    const fields: Partial<Record<FieldName, Float32Array>> = {};
    const transfer: Transferable[] = [lattice.buffer, cellTypes.buffer];
    const names = engine.fieldNames?.() ?? [];
    const sliced = this.depth > 1 && engine.getSlice !== undefined;
    for (const name of names) {
      const values = sliced ? engine.getFieldSlice?.(name, 2, this.slice.z) : engine.getField?.(name);
      if (values) {
        fields[name as FieldName] = values;
        transfer.push(values.buffer);
      }
    }
    const hasFields = transfer.length > 2;
    let volume: VolumeSlices | undefined;
    if (sliced) {
      const side = (axis: number, at: number): Partial<Record<FieldName, Float32Array>> | undefined => {
        const out: Partial<Record<FieldName, Float32Array>> = {};
        for (const name of names) {
          const values = engine.getFieldSlice?.(name, axis, at);
          if (values) {
            out[name as FieldName] = values;
            transfer.push(values.buffer);
          }
        }
        return Object.keys(out).length > 0 ? out : undefined;
      };
      const xz = engine.getSlice!(1, this.slice.y);
      const yz = engine.getSlice!(0, this.slice.x);
      transfer.push(xz.buffer, yz.buffer);
      const xzFields = side(1, this.slice.y);
      const yzFields = side(0, this.slice.x);
      volume = {
        depth: this.depth,
        position: { ...this.slice },
        xz,
        yz,
        ...(xzFields ? { xzFields } : {}),
        ...(yzFields ? { yzFields } : {}),
      };
    }
    const window = this.rateWindow;
    const first = window[0];
    const last = window[window.length - 1];
    const rate =
      this.status === 'running' && first && last && last.t > first.t
        ? ((last.attempts - first.attempts) / (last.t - first.t)) * 1000
        : 0;
    this.post(
      {
        type: 'FRAME',
        lattice,
        cellTypes,
        width: engine.width(),
        height: engine.height(),
        mcs: ready ? engine.mcs() : 0,
        attempts: ready ? engine.attempts() : 0,
        accepted: ready ? engine.accepted() : 0,
        attemptsPerSecond: rate,
        elapsedSeconds: this.elapsedMs / 1000,
        measurements,
        initializing: !ready,
        stateHash: this.lastStateHash,
        ...(hasFields ? { fields } : {}),
        ...(volume ? { volume } : {}),
      },
      transfer,
    );
    this.frameCostMs = this.clock() - now;
  }
}

export function validateSettings(settings: RunSettings): void {
  if (!Number.isFinite(settings.speedMcsPerSecond) || settings.speedMcsPerSecond < 0) {
    throw new Error('Speed must be a non-negative number of MCS per second (0 = unlimited).');
  }
}

export function errorMessage(error: unknown): string {
  if (error instanceof Error) {
    return error.message;
  }
  if (typeof error === 'string') {
    return error;
  }
  return 'Unknown error';
}
