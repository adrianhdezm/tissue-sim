import type { PifStore } from '@/services/pif.service';
import type { SimulationController } from '@/simulation/controller';
import type { FramePayload, RunSettings, SimulationStatus } from '@/models/simulation.model';
import type { Measurements, Project } from '@/models/project.model';
import { browserStore, loadLibrary, seedLibrary } from '@/state/library/library';
import type { StoredProject } from '@/models/library.model';
import { activeProject } from '@/state/library/library.selectors';
import type { LiveSlice, PlaybackSlice } from '@/state/run/run.reducer';
import { canReplay } from '@/state/run/run.selectors';

import type { ActionSink } from './action-sink';
import type { ReplayService } from './replay.service';
import type { ViewService } from './view.service';

function liveFigures(frame: FramePayload, acceptance: number | null, previous: LiveSlice | null): LiveSlice {
  const m: Measurements | null = frame.measurements;
  return {
    // Frames carry measurements a few times per second; keep the last ones in between.
    energy: m?.energy_total ?? previous?.energy ?? null,
    activeCells: m?.active_cells ?? previous?.activeCells ?? null,
    darkCells: m?.dark_cells ?? previous?.darkCells ?? null,
    lightCells: m?.light_cells ?? previous?.lightCells ?? null,
    meanArea: m?.mean_area ?? previous?.meanArea ?? null,
    meanNeighbors: m?.mean_neighbors ?? previous?.meanNeighbors ?? null,
    fragmentedCells: m?.fragmented_cells ?? previous?.fragmentedCells ?? null,
    acceptance: acceptance ?? previous?.acceptance ?? null,
    attemptsPerSecond: frame.attemptsPerSecond,
    elapsedSeconds: frame.elapsedSeconds,
    stateHash: frame.stateHash,
  };
}

/**
 * The run of the open project: the simulation worker's events become actions, and the run
 * controls become worker commands.
 */
export class RunService {
  private runStatus: SimulationStatus = 'loading';
  private runMcs = 0;
  private open: StoredProject | null = null;
  private settings: RunSettings = { speedMcsPerSecond: 0, annealedStatistics: true };
  private version = '';
  private lastLive: FramePayload | null = null;
  private lastFigures: LiveSlice | null = null;
  private lastCounts: { attempts: number; accepted: number } | null = null;

  constructor(
    private readonly controller: SimulationController,
    private readonly pifs: PifStore,
    private readonly sink: ActionSink,
    private readonly view: ViewService,
    private readonly replay: ReplayService,
  ) {
    this.listen();
  }

  get status(): SimulationStatus {
    return this.runStatus;
  }

  /** The open project, as it was loaded (with later metadata changes). */
  get current(): StoredProject | null {
    return this.open;
  }

  get engineVersion(): string {
    return this.version;
  }

  /** The last frame of the live run. */
  get liveFrame(): FramePayload | null {
    return this.lastLive;
  }

  /** Builds the initial condition of `stored`; only the open project runs. */
  load(stored: StoredProject, autoplay: boolean): void {
    this.replay.clear();
    this.open = stored;
    this.lastLive = null;
    this.lastFigures = null;
    this.lastCounts = null;
    this.view.reset();
    this.sink.dispatch({ type: 'notice/error', message: null });
    this.sink.dispatch({ type: 'run/load', projectId: stored.id });
    const sim = stored.project.simulation;
    this.sink.dispatch({ type: 'lattice/ready', width: sim.width, height: sim.height, depth: sim.depth ?? 1, typeNames: sim.cell_types ?? ['dark', 'light'] });
    const key = sim.initialization.pif !== undefined ? stored.pif : undefined;
    if (key === undefined) {
      this.controller.load(stored.project, this.settings, autoplay);
      return;
    }
    // The PIF text comes from IndexedDB; a project opened meanwhile wins.
    void this.pifs.get(key).then(
      (text) => {
        if (this.open !== stored) {
          return;
        }
        if (text === null) {
          this.sink.dispatch({
            type: 'notice/error',
            message: `The PIF file ${sim.initialization.pif ?? ''} of this project is no longer stored in this browser; import the project again with it.`,
          });
          return;
        }
        this.controller.load(stored.project, this.settings, autoplay, text);
      },
      (e: unknown) => {
        if (this.open === stored) {
          this.sink.report('Could not read the PIF file')(e);
        }
      },
    );
  }

  /** No project is open any more: the run stops and the canvas empties. */
  close(): void {
    this.open = null;
    // Unload rather than stop: a run still building its initial condition cannot be stopped,
    // and would otherwise come back as `ready` for a project that is gone.
    this.controller.unload();
    this.replay.clear();
    this.lastLive = null;
    this.lastFigures = null;
    this.lastCounts = null;
    this.view.clearLattice();
    this.sink.dispatch({ type: 'run/load', projectId: null });
  }

  /** Keeps the open project's metadata in step with the library. */
  renamed(id: string, project: Project): void {
    if (this.open?.id === id) {
      this.open = { ...this.open, project: { ...this.open.project, name: project.name, description: project.description, reference: project.reference } };
    }
  }

  play(): void {
    this.replay.exitReplay();
    this.controller.play();
  }

  pause(): void {
    this.controller.pause();
  }

  /** Space bar: run ⇄ pause. */
  togglePlay(): void {
    if (this.runStatus === 'running') {
      this.pause();
    } else if (this.runStatus === 'ready' || this.runStatus === 'paused') {
      this.play();
    }
  }

  step(mcs: number): void {
    this.replay.exitReplay();
    this.controller.step(mcs);
  }

  stop(): void {
    this.controller.stop();
  }

  /** Runs the open project again from t = 0 (same seed, same trajectory). */
  restart(): void {
    if (this.open) {
      this.load(this.open, false);
    }
  }

  setPlayback(settings: Partial<PlaybackSlice>): void {
    const { stepMcs: _stepMcs, ...run } = settings;
    this.settings = { ...this.settings, ...run };
    if (Object.keys(run).length > 0) {
      this.controller.updateParameters({ settings: run });
    }
    this.sink.dispatch({ type: 'playback/set', settings });
  }

  dispose(): void {
    this.replay.stopPlayback();
    this.controller.dispose();
  }

  private listen(): void {
    const c = this.controller;
    c.on('engine', (info) => {
      this.version = info.engineVersion;
      const library = seedLibrary(loadLibrary(browserStore()), info.examples);
      this.sink.dispatch({ type: 'engine/ready', version: info.engineVersion, defaultProject: info.defaultProject, examples: info.examples, library });
      const active = activeProject(library);
      if (active) {
        this.load(active, false);
      } else {
        this.sink.dispatch({ type: 'run/load', projectId: null });
      }
    });
    c.on('status', (status, mcs) => {
      // `loading` comes only from UNLOAD; when a project was opened right after, it is stale.
      if (status === 'loading' && this.open !== null) {
        return;
      }
      this.runStatus = status;
      this.runMcs = mcs;
      if (!canReplay(status)) {
        this.replay.exitReplay();
      }
      this.sink.dispatch({ type: 'run/status', status, mcs });
    });
    c.on('ready', (info) => {
      this.sink.dispatch({ type: 'lattice/ready', width: info.width, height: info.height, depth: info.depth, typeNames: info.typeNames });
    });
    c.on('progress', (phase, fraction) => {
      if (phase === 'equilibrating') {
        this.sink.dispatch({ type: 'run/progress', fraction });
      }
    });
    // With no project open, messages the worker sent before UNLOAD must not bring the closed run back.
    c.on('frame', (frame) => {
      if (this.open !== null) {
        this.onFrame(frame);
      }
    });
    c.on('record', (record) => {
      if (this.open !== null) {
        this.replay.record(record);
      }
    });
    c.on('measurement', (sample, annealed) => {
      if (this.open !== null) {
        this.sink.dispatch({ type: 'run/sample', sample, annealed });
      }
    });
    c.on('samplesReset', (annealed) => {
      if (this.open !== null) {
        this.sink.dispatch({ type: 'run/samplesReset', annealed });
      }
    });
    c.on('settings', (settings) => {
      // The worker refused a change: show the settings it runs with.
      this.settings = settings;
      this.sink.dispatch({ type: 'playback/set', settings });
    });
    c.on('completed', (mcs) => {
      this.runStatus = 'completed';
      this.sink.dispatch({ type: 'run/status', status: 'completed', mcs });
    });
    c.on('error', (message, command) => {
      this.sink.dispatch({ type: 'notice/error', message: command === 'LOAD' ? `Invalid project — ${message}` : message });
      // A failed tick has already sent its `error` status, with the time it reached.
      if (command === null && this.runStatus !== 'error') {
        this.runStatus = 'error';
        this.sink.dispatch(this.version ? { type: 'run/status', status: 'error', mcs: this.runMcs } : { type: 'engine/failed', message });
      }
    });
  }

  private onFrame(frame: FramePayload): void {
    this.lastLive = frame;
    let acceptance: number | null = null;
    if (this.lastCounts && frame.attempts > this.lastCounts.attempts) {
      acceptance = (frame.accepted - this.lastCounts.accepted) / (frame.attempts - this.lastCounts.attempts);
    }
    this.lastCounts = { attempts: frame.attempts, accepted: frame.accepted };
    this.lastFigures = liveFigures(frame, acceptance, frame.attempts === 0 ? null : this.lastFigures);
    if (!this.replay.replaying) {
      this.view.showFrame(frame);
    }
    this.view.showSides(frame);
    this.sink.dispatch({ type: 'run/frame', mcs: frame.mcs, initializing: frame.initializing, live: this.lastFigures });
    // Acknowledge after the browser has painted, so frames never queue up.
    requestAnimationFrame(() => {
      this.controller.ackFrame();
    });
  }
}
