/**
 * The engine connects the React state to everything that is not React: the simulation
 * worker (via SimulationController), the replay recording, the canvas renderer, and file
 * exports. It plays the role of Redux middleware: components call its commands, it talks to
 * the worker, and every outcome comes back into the reducer as an action.
 */

import { download, exportMetadata, slug, toCsv } from '@/data/history';
import { type PifStore, browserPifStore } from '@/data/pif';
import { createZip } from '@/data/zip';
import { Recording } from '@/replay/recording';
import { exportVideo, supportedVideoType } from '@/replay/video';
import { SimulationController } from '@/simulation/controller';
import type {
  FramePayload,
  Measurements,
  Project,
  RunSettings,
  SimulationConfig,
  SimulationStatus,
  SlicePosition,
  SnapshotPayload,
} from '@/simulation/protocol';
import { type Library, type StoredProject, browserStore, loadLibrary, seedLibrary, storedProject, uniqueName } from '@/state/library/library';
import { type Action } from '@/state/app-state';
import { type LiveSlice, type PlaybackSlice, type VolumeView } from '@/state/run/run.reducer';
import { activeProject } from '@/state/library/library.selectors';
import { canReplay } from '@/state/run/run.selectors';
import type { ColorMode } from '@/visualization/palette';
import { type LatticeFrame, LatticeRenderer, framePng } from '@/visualization/renderer';
import { VolumeRenderer } from '@/visualization/volume';

/** The side slices of a 3D lattice: xz (width × depth) and yz (height × depth). */
export type SideAxis = 'xz' | 'yz';

/** Least time between two volume transfers while the 3D view is open. */
const VOLUME_INTERVAL_MS = 400;

export type Dispatch = (action: Action) => void;

const APP_VERSION = typeof __APP_VERSION__ === 'string' ? __APP_VERSION__ : '0.0.0';
const REPLAY_FPS = 30;

/** The file name of a PIF path (`a/b.pif` → `b.pif`). */
export function pifFileName(path: string): string {
  return path.split(/[\\/]/).pop() || 'initial.pif';
}

function errorText(e: unknown): string {
  return e instanceof Error ? e.message : String(e);
}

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

/** The xy slice on screen of a snapshot (the snapshot itself in 2D). */
function xySlice(snapshot: SnapshotPayload): LatticeFrame {
  if (!snapshot.depth) {
    return snapshot;
  }
  const plane = snapshot.width * snapshot.height;
  const z = snapshot.sliceZ ?? 0;
  return { ...snapshot, lattice: snapshot.lattice.subarray(z * plane, (z + 1) * plane) };
}

export class Engine {
  private readonly controller: SimulationController;
  private readonly pifs: PifStore;
  private readonly recording: Recording;
  private renderer: LatticeRenderer | null = null;
  private dispatchFn: Dispatch | null = null;
  private readonly queued: Action[] = [];

  private status: SimulationStatus = 'loading';
  private current: StoredProject | null = null;
  private settings: RunSettings = { speedMcsPerSecond: 0, annealedStatistics: true };
  private colorMode: ColorMode = 'type';
  private outlines = true;
  private engineVersion = '';

  private lastLive: FramePayload | null = null;
  private lastFigures: LiveSlice | null = null;
  private lastCounts: { attempts: number; accepted: number } | null = null;
  private recordedQueued = false;

  private replayIndex: number | null = null;
  private replayRaf = 0;
  private videoAbort: AbortController | null = null;

  // 3D lattices: side slices, the 3D view, and what they show.
  private readonly sideRenderers: Record<SideAxis, LatticeRenderer | null> = { xz: null, yz: null };
  private readonly sideFrames: Record<SideAxis, LatticeFrame | null> = { xz: null, yz: null };
  private volumeRenderer: VolumeRenderer | null = null;
  private volumeView: VolumeView = 'slices';
  private hiddenTypes: number[] = [];
  private volumeInFlight = false;
  private lastVolumeAt = -Infinity;

  constructor(controller: SimulationController = new SimulationController(), pifs: PifStore = browserPifStore()) {
    this.controller = controller;
    this.pifs = pifs;
    this.recording = new Recording({
      onIntervalChange: (interval) => {
        controller.setRecordInterval(interval);
      },
    });
    this.listen();
  }

  // ------------------------------------------------------------------ React bridge

  /** Connects the reducer's dispatch; returns the disconnect function. */
  connect(dispatch: Dispatch): () => void {
    this.dispatchFn = dispatch;
    for (const action of this.queued.splice(0)) {
      dispatch(action);
    }
    return () => {
      if (this.dispatchFn === dispatch) {
        this.dispatchFn = null;
      }
    };
  }

  private dispatch(action: Action): void {
    if (this.dispatchFn) {
      this.dispatchFn(action);
    } else {
      this.queued.push(action);
    }
  }

  /** Ref callback for the lattice canvas (React 19 ref cleanup). */
  readonly attachCanvas = (canvas: HTMLCanvasElement | null): (() => void) | undefined => {
    if (!canvas) {
      return undefined;
    }
    const renderer = new LatticeRenderer(canvas);
    renderer.setMode(this.colorMode);
    renderer.setOutlines(this.outlines);
    if (this.hiddenTypes.length > 0) {
      renderer.setHiddenTypes(this.hiddenTypes);
    }
    const shown = this.replayIndex !== null ? this.recording.frames[this.replayIndex] : this.lastLive;
    if (shown) {
      renderer.setFrame(shown);
    }
    this.renderer = renderer;
    return () => {
      renderer.dispose();
      if (this.renderer === renderer) {
        this.renderer = null;
      }
    };
  };

  /** Ref callbacks for the side slice canvases of a 3D lattice (stable identities). */
  readonly attachSide: Record<SideAxis, (canvas: HTMLCanvasElement | null) => (() => void) | undefined> = {
    xz: this.sideAttacher('xz'),
    yz: this.sideAttacher('yz'),
  };

  private sideAttacher(axis: SideAxis): (canvas: HTMLCanvasElement | null) => (() => void) | undefined {
    return (canvas) => {
      if (!canvas) {
        return undefined;
      }
      const renderer = new LatticeRenderer(canvas);
      renderer.setMode(this.colorMode);
      renderer.setOutlines(this.outlines);
      renderer.setHiddenTypes(this.hiddenTypes);
      const frame = this.sideFrames[axis];
      if (frame) {
        renderer.setFrame(frame);
      }
      this.sideRenderers[axis] = renderer;
      return () => {
        renderer.dispose();
        if (this.sideRenderers[axis] === renderer) {
          this.sideRenderers[axis] = null;
        }
      };
    };
  }

  /** Ref callback for the canvas of the 3D view. */
  readonly attachVolumeCanvas = (canvas: HTMLCanvasElement | null): (() => void) | undefined => {
    if (!canvas) {
      return undefined;
    }
    const renderer = new VolumeRenderer(canvas);
    renderer.setMode(this.colorMode);
    renderer.setHiddenTypes(this.hiddenTypes);
    this.volumeRenderer = renderer;
    this.lastVolumeAt = -Infinity;
    this.refreshVolume();
    return () => {
      renderer.dispose();
      if (this.volumeRenderer === renderer) {
        this.volumeRenderer = null;
      }
    };
  };

  dispose(): void {
    this.stopReplayPlayback();
    this.videoAbort?.abort();
    this.controller.dispose();
  }

  // ------------------------------------------------------------------ worker events

  private listen(): void {
    const c = this.controller;
    c.on('engine', (info) => {
      this.engineVersion = info.engineVersion;
      const library = seedLibrary(loadLibrary(browserStore()), info.examples);
      this.dispatch({ type: 'engine/ready', version: info.engineVersion, defaultProject: info.defaultProject, examples: info.examples, library });
      const active = activeProject(library);
      if (active) {
        this.load(active, false);
      } else {
        this.dispatch({ type: 'run/load', projectId: null });
      }
    });
    c.on('status', (status, mcs) => {
      this.status = status;
      if (!canReplay(status)) {
        this.exitReplay();
      }
      this.dispatch({ type: 'run/status', status, mcs });
    });
    c.on('ready', (info) => {
      this.dispatch({ type: 'lattice/ready', width: info.width, height: info.height, depth: info.depth, typeNames: info.typeNames });
    });
    c.on('progress', (phase, fraction) => {
      if (phase === 'equilibrating') {
        this.dispatch({ type: 'run/progress', fraction });
      }
    });
    c.on('frame', (frame) => {
      this.onFrame(frame);
    });
    c.on('record', (record) => {
      this.recording.add(record);
      this.queueRecorded();
    });
    c.on('measurement', (sample, annealed) => {
      this.dispatch({ type: 'run/sample', sample, annealed });
    });
    c.on('completed', (mcs) => {
      this.status = 'completed';
      this.dispatch({ type: 'run/status', status: 'completed', mcs });
    });
    c.on('error', (message, command) => {
      this.dispatch({ type: 'notice/error', message: command === 'LOAD' ? `Invalid project — ${message}` : message });
      if (command === null) {
        this.status = 'error';
        this.dispatch(this.engineVersion ? { type: 'run/status', status: 'error', mcs: 0 } : { type: 'engine/failed', message });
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
    if (this.replayIndex === null) {
      this.renderer?.setFrame(frame);
    }
    if (frame.volume) {
      const { xz, yz, depth, xzFields, yzFields } = frame.volume;
      const side = (axis: SideAxis, lattice: Uint32Array, width: number, fields: LatticeFrame['fields']): void => {
        const f: LatticeFrame = { lattice, cellTypes: frame.cellTypes, width, height: depth, ...(fields ? { fields } : {}) };
        this.sideFrames[axis] = f;
        this.sideRenderers[axis]?.setFrame(f);
      };
      side('xz', xz, frame.width, xzFields);
      side('yz', yz, frame.height, yzFields);
      this.refreshVolume();
    }
    this.dispatch({ type: 'run/frame', mcs: frame.mcs, initializing: frame.initializing, live: this.lastFigures });
    // Acknowledge after the browser has painted, so frames never queue up.
    requestAnimationFrame(() => {
      this.controller.ackFrame();
    });
  }

  /** Asks the worker for the whole lattice while the 3D view is open (one at a time). */
  private refreshVolume(): void {
    if (!this.volumeRenderer || this.volumeInFlight) {
      return;
    }
    const now = performance.now();
    if (now - this.lastVolumeAt < VOLUME_INTERVAL_MS) {
      return;
    }
    this.volumeInFlight = true;
    this.lastVolumeAt = now;
    this.controller
      .requestVolume()
      .then((volume) => {
        this.volumeRenderer?.setFrame(volume);
      })
      .catch(() => {
        // No run yet (the view opens before the engine is ready): the next frame retries.
      })
      .finally(() => {
        this.volumeInFlight = false;
      });
  }

  /** Recording updates come every MCS; tell React at most once per animation frame. */
  private queueRecorded(): void {
    if (this.recordedQueued) {
      return;
    }
    this.recordedQueued = true;
    requestAnimationFrame(() => {
      this.recordedQueued = false;
      const last = this.recording.frames[this.recording.length - 1];
      this.dispatch({ type: 'run/recorded', count: this.recording.length, lastMcs: last?.mcs ?? 0, interval: this.recording.interval });
    });
  }

  // ------------------------------------------------------------------ projects

  /** Builds the initial condition of `stored`; only the open project runs. */
  private load(stored: StoredProject, autoplay: boolean): void {
    this.exitReplay();
    this.current = stored;
    this.recording.clear();
    this.lastLive = null;
    this.lastFigures = null;
    this.lastCounts = null;
    this.renderer?.clear();
    this.sideFrames.xz = null;
    this.sideFrames.yz = null;
    this.sideRenderers.xz?.clear();
    this.sideRenderers.yz?.clear();
    this.hiddenTypes = [];
    this.applyHiddenTypes();
    this.dispatch({ type: 'notice/error', message: null });
    this.dispatch({ type: 'run/load', projectId: stored.id });
    const sim = stored.project.simulation;
    this.dispatch({ type: 'lattice/ready', width: sim.width, height: sim.height, depth: sim.depth ?? 1, typeNames: sim.cell_types ?? ['dark', 'light'] });
    const key = sim.initialization.pif !== undefined ? stored.pif : undefined;
    if (key === undefined) {
      this.controller.load(stored.project, this.settings, autoplay);
      return;
    }
    // The PIF text comes from IndexedDB; a project opened meanwhile wins.
    void this.pifs.get(key).then(
      (text) => {
        if (this.current !== stored) {
          return;
        }
        if (text === null) {
          this.dispatch({
            type: 'notice/error',
            message: `The PIF file ${sim.initialization.pif ?? ''} of this project is no longer stored in this browser; import the project again with it.`,
          });
          return;
        }
        this.controller.load(stored.project, this.settings, autoplay, text);
      },
      (e: unknown) => {
        if (this.current === stored) {
          this.report('Could not read the PIF file')(e);
        }
      },
    );
  }

  openProject(stored: StoredProject): void {
    this.dispatch({ type: 'library/open', id: stored.id });
    if (this.current?.id !== stored.id) {
      this.load(stored, false);
    }
  }

  /** Adds a new project to the library and opens it (and runs it with `run`). */
  createProject(project: Project, parentId: string | null, run: boolean, pif?: string): StoredProject {
    const stored = storedProject(project, parentId, pif);
    this.dispatch({ type: 'library/add', project: stored });
    this.dispatch({ type: 'dialog/close' });
    this.load(stored, run);
    return stored;
  }

  /** Changes a project's name, description or reference (its model stays fixed). */
  updateMeta(id: string, project: Project): void {
    this.dispatch({ type: 'library/updateMeta', id, project });
    if (this.current?.id === id) {
      this.current = { ...this.current, project: { ...this.current.project, name: project.name, description: project.description, reference: project.reference } };
    }
  }

  deleteProject(id: string, library: Library): void {
    const remaining = library.projects.filter((p) => p.id !== id);
    const wasActive = library.activeId === id;
    const next = wasActive ? (remaining[0] ?? null) : null;
    this.dispatch({ type: 'library/remove', id, nextActiveId: wasActive ? (next?.id ?? null) : library.activeId });
    // A PIF file no other project uses goes with the project.
    const pif = library.projects.find((p) => p.id === id)?.pif;
    if (pif !== undefined && !remaining.some((p) => p.pif === pif)) {
      void this.pifs.delete(pif).catch(() => undefined);
    }
    if (!wasActive) {
      return;
    }
    if (next) {
      this.load(next, false);
    } else {
      this.current = null;
      this.controller.stop();
      this.renderer?.clear();
      this.dispatch({ type: 'run/load', projectId: null });
    }
  }

  /** Name for a new project adapted from `name`. */
  static adaptedName(name: string, library: Library): string {
    return uniqueName(/-\d+$/.test(name) ? name : `${name}-2`, library.projects);
  }

  /**
   * Checks a project in the engine (the authoritative validation), including that the
   * browser can run it; resolves to its YAML.
   */
  async validate(project: Project, pif?: string): Promise<string> {
    const yaml = await this.controller.serializeProject(project);
    const [issue] = await this.controller.browserIssues(project, pif !== undefined);
    if (issue !== undefined) {
      throw new Error(issue);
    }
    if (pif !== undefined && project.simulation.initialization.pif !== undefined) {
      await this.controller.checkPif(project.simulation, pif);
    }
    return yaml;
  }

  /** Validates a project in the engine; resolves to why the browser cannot run it. */
  browserIssues(project: Project, hasPif = false): Promise<string[]> {
    return this.controller.browserIssues(project, hasPif);
  }

  /** Reads a PIF text for a configuration; resolves to its number of cells (rejects on a bad file). */
  checkPif(simulation: SimulationConfig, text: string): Promise<number> {
    return this.controller.checkPif(simulation, text);
  }

  /** Keeps a PIF text in the browser; resolves to its key (for `createProject`). */
  storePif(text: string): Promise<string> {
    return this.pifs.put(text);
  }

  /** The stored PIF text under `key`, or `null`. */
  pifText(key: string): Promise<string | null> {
    return this.pifs.get(key);
  }

  parse(text: string): Promise<Project> {
    return this.controller.parseProject(text);
  }

  // ------------------------------------------------------------------ run controls

  play(): void {
    this.exitReplay();
    this.controller.play();
  }

  pause(): void {
    this.controller.pause();
  }

  /** Space bar: run ⇄ pause. */
  togglePlay(): void {
    if (this.status === 'running') {
      this.pause();
    } else if (this.status === 'ready' || this.status === 'paused') {
      this.play();
    }
  }

  step(mcs: number): void {
    this.exitReplay();
    this.controller.step(mcs);
  }

  stop(): void {
    this.controller.stop();
  }

  /** Runs the open project again from t = 0 (same seed, same trajectory). */
  restart(): void {
    if (this.current) {
      this.load(this.current, false);
    }
  }

  setPlayback(settings: Partial<PlaybackSlice>): void {
    const { stepMcs: _stepMcs, ...run } = settings;
    this.settings = { ...this.settings, ...run };
    if (Object.keys(run).length > 0) {
      this.controller.updateParameters({ settings: run });
    }
    this.dispatch({ type: 'playback/set', settings });
  }

  // ------------------------------------------------------------------ replay

  /** Shows the recorded state at or before `mcs` (scrubbing the timeline). */
  seek(mcs: number): void {
    if (!canReplay(this.status) || this.recording.length === 0) {
      return;
    }
    this.stopReplayPlayback();
    const index = this.recording.indexAt(mcs);
    const last = this.recording.length - 1;
    // Scrubbing to the newest state of a run that can still advance returns to the live view.
    if (index === last && !(this.status === 'stopped' || this.status === 'completed')) {
      this.exitReplay();
      return;
    }
    this.show(index);
  }

  /** Plays the recording back from the start (or from the current replay position). */
  toggleReplay(): void {
    if (this.replayRaf) {
      this.stopReplayPlayback();
      return;
    }
    const n = this.recording.length;
    if (!canReplay(this.status) || n === 0) {
      return;
    }
    if (this.replayIndex === null || this.replayIndex >= n - 1) {
      this.show(0);
    }
    this.dispatch({ type: 'replay/playing', playing: true });
    let lastTick = performance.now();
    let carry = 0;
    const loop = (now: number): void => {
      carry += ((now - lastTick) / 1000) * REPLAY_FPS;
      lastTick = now;
      const advance = Math.floor(carry);
      if (advance > 0) {
        carry -= advance;
        const next = Math.min(this.recording.length - 1, (this.replayIndex ?? 0) + advance);
        this.show(next);
        if (next >= this.recording.length - 1) {
          this.stopReplayPlayback();
          return;
        }
      }
      this.replayRaf = requestAnimationFrame(loop);
    };
    this.replayRaf = requestAnimationFrame(loop);
  }

  exitReplay(): void {
    this.stopReplayPlayback();
    if (this.replayIndex === null) {
      return;
    }
    this.replayIndex = null;
    if (this.lastLive) {
      this.renderer?.setFrame(this.lastLive);
    }
    this.dispatch({ type: 'replay/exit' });
  }

  private show(index: number): void {
    const frame = this.recording.frames[index];
    if (!frame) {
      return;
    }
    this.replayIndex = index;
    this.renderer?.setFrame(frame);
    this.dispatch({ type: 'replay/show', index, mcs: frame.mcs });
  }

  private stopReplayPlayback(): void {
    if (!this.replayRaf) {
      return;
    }
    cancelAnimationFrame(this.replayRaf);
    this.replayRaf = 0;
    this.dispatch({ type: 'replay/playing', playing: false });
  }

  // ------------------------------------------------------------------ view

  setColorMode(mode: ColorMode): void {
    this.colorMode = mode;
    this.renderer?.setMode(mode);
    this.sideRenderers.xz?.setMode(mode);
    this.sideRenderers.yz?.setMode(mode);
    this.volumeRenderer?.setMode(mode);
    this.dispatch({ type: 'view/colorMode', mode });
  }

  setOutlines(on: boolean): void {
    this.outlines = on;
    this.renderer?.setOutlines(on);
    this.sideRenderers.xz?.setOutlines(on);
    this.sideRenderers.yz?.setOutlines(on);
    this.dispatch({ type: 'view/outlines', on });
  }

  zoom(factor: number): void {
    if (this.volumeView === 'volume' && this.volumeRenderer) {
      this.volumeRenderer.zoomAt(factor);
    } else {
      this.renderer?.zoomAt(factor);
    }
  }

  fit(): void {
    if (this.volumeView === 'volume' && this.volumeRenderer) {
      this.volumeRenderer.resetView();
    } else {
      this.renderer?.resetView();
    }
  }

  /** 3D: moves the slices on screen (the xy slice is also the one recorded). */
  setSlice(slice: SlicePosition): void {
    this.dispatch({ type: 'lattice/slice', slice });
    this.controller.setSlice(slice);
  }

  /** 3D: slices or the 3D view. */
  setVolumeView(view: VolumeView): void {
    this.volumeView = view;
    this.dispatch({ type: 'lattice/view', view });
  }

  /** 3D: cell types drawn as the medium in every view. */
  setHiddenTypes(types: number[]): void {
    this.hiddenTypes = [...types].sort((a, b) => a - b);
    this.applyHiddenTypes();
    this.dispatch({ type: 'lattice/hiddenTypes', hiddenTypes: this.hiddenTypes });
  }

  private applyHiddenTypes(): void {
    this.renderer?.setHiddenTypes(this.hiddenTypes);
    this.sideRenderers.xz?.setHiddenTypes(this.hiddenTypes);
    this.sideRenderers.yz?.setHiddenTypes(this.hiddenTypes);
    this.volumeRenderer?.setHiddenTypes(this.hiddenTypes);
  }

  // ------------------------------------------------------------------ exports

  /** `<project-slug>-seed<seed>`, the stem of every exported file. */
  private fileStem(project: Project | undefined = this.current?.project): string {
    return project ? `${slug(project.name)}-seed${project.simulation.seed}` : 'tissuesim';
  }

  /** The open project's PIF file as a zip entry (none without one). */
  private async pifEntry(stem: string): Promise<{ name: string; data: string }[]> {
    const name = this.current?.project.simulation.initialization.pif;
    const key = this.current?.pif;
    if (name === undefined || key === undefined) {
      return [];
    }
    const text = await this.pifs.get(key);
    return text === null ? [] : [{ name: `${stem}/${pifFileName(name)}`, data: text }];
  }

  private report(prefix: string): (e: unknown) => void {
    return (e) => {
      this.dispatch({ type: 'notice/error', message: `${prefix}: ${errorText(e)}` });
    };
  }

  async downloadYaml(project: Project): Promise<void> {
    try {
      download(`${slug(project.name)}.yaml`, await this.controller.serializeProject(project), 'application/x-yaml');
    } catch (e) {
      this.report('Could not export the project')(e);
    }
  }

  async showYaml(project: Project): Promise<void> {
    try {
      this.dispatch({ type: 'dialog/open', dialog: { kind: 'yaml', yaml: await this.controller.serializeProject(project) } });
    } catch (e) {
      this.report('Could not show the project file')(e);
    }
  }

  async downloadCsv(): Promise<void> {
    try {
      const payload = await this.controller.exportData();
      const tag = payload.annealingMcs > 0 ? 'annealed' : 'raw';
      download(`${this.fileStem()}-measurements-${tag}.csv`, toCsv(payload.columns, payload.samples), 'text/csv');
    } catch (e) {
      this.report('Could not export the measurements')(e);
    }
  }

  async downloadMetadata(): Promise<void> {
    try {
      const payload = await this.controller.exportData();
      download(`${this.fileStem()}-metadata.json`, JSON.stringify(exportMetadata(payload, APP_VERSION), null, 2), 'application/json');
    } catch (e) {
      this.report('Could not export the metadata')(e);
    }
  }

  /** The lattice as displayed (live or replayed), 3 px per site. */
  async downloadPng(): Promise<void> {
    const frame = this.replayIndex !== null ? this.recording.frames[this.replayIndex] : this.lastLive;
    if (!frame) {
      return;
    }
    try {
      const blob = await framePng(frame, this.colorMode, this.outlines);
      download(`${this.fileStem()}-t${frame.mcs.toFixed(0)}.png`, blob);
    } catch (e) {
      this.report('Could not export the image')(e);
    }
  }

  /** The current lattice state (annealed copy) as JSON. */
  async downloadSnapshot(): Promise<void> {
    try {
      const snap = await this.controller.requestSnapshot(true);
      const body = {
        software: 'TissueSim (web)',
        engine_version: this.engineVersion,
        project: this.current?.project.name,
        width: snap.width,
        height: snap.height,
        ...(snap.depth ? { depth: snap.depth } : {}),
        seed: snap.seed,
        mcs: snap.mcs,
        annealing_mcs: snap.annealingMcs,
        lattice: Array.from(snap.lattice),
        cell_types: Array.from(snap.cellTypes),
        measurements: snap.measurements,
      };
      download(`${this.fileStem()}-snapshot-t${snap.mcs.toFixed(0)}.json`, JSON.stringify(body), 'application/json');
    } catch (e) {
      this.report('Could not export the lattice state')(e);
    }
  }

  async downloadVideo(): Promise<void> {
    const project = this.current?.project;
    if (!project || this.recording.length === 0 || this.videoAbort) {
      return;
    }
    if (!supportedVideoType()) {
      this.dispatch({ type: 'notice/error', message: 'This browser cannot record WebM video. Try a recent Chrome, Edge or Firefox.' });
      return;
    }
    this.stopReplayPlayback();
    this.videoAbort = new AbortController();
    this.dispatch({ type: 'notice/video', progress: 0 });
    try {
      const blob = await exportVideo([...this.recording.frames], {
        fps: REPLAY_FPS,
        mode: this.colorMode,
        outlines: this.outlines,
        title: `${project.name} · seed ${String(project.simulation.seed)}`,
        signal: this.videoAbort.signal,
        onProgress: (progress) => {
          this.dispatch({ type: 'notice/video', progress });
        },
      });
      download(`${this.fileStem()}.webm`, blob);
    } catch (e) {
      if (!(e instanceof DOMException && e.name === 'AbortError')) {
        this.report('Video export failed')(e);
      }
    } finally {
      this.videoAbort = null;
      this.dispatch({ type: 'notice/video', progress: null });
    }
  }

  cancelVideo(): void {
    this.videoAbort?.abort();
  }

  /** Project, measurements, metadata and final state in one .zip. */
  async downloadResults(): Promise<void> {
    try {
      const [payload, snapshot] = await Promise.all([this.controller.exportData(), this.controller.requestSnapshot(false)]);
      // A PIF initial condition goes in the zip next to the project, which names it.
      const project = structuredClone(payload.project);
      const init = project.simulation.initialization;
      if (init.pif !== undefined) {
        init.pif = pifFileName(init.pif);
      }
      const yaml = await this.controller.serializeProject(project);
      const png = new Uint8Array(await (await framePng(xySlice(snapshot), this.colorMode, this.outlines)).arrayBuffer());
      const stem = this.fileStem();
      const zip = createZip([
        { name: `${stem}/project.yaml`, data: yaml },
        { name: `${stem}/measurements.csv`, data: toCsv(payload.columns, payload.samples) },
        { name: `${stem}/metadata.json`, data: JSON.stringify(exportMetadata(payload, APP_VERSION), null, 2) },
        {
          name: `${stem}/final_state.json`,
          data: JSON.stringify({
            width: snapshot.width,
            height: snapshot.height,
            ...(snapshot.depth ? { depth: snapshot.depth } : {}),
            mcs: snapshot.mcs,
            seed: snapshot.seed,
            lattice: Array.from(snapshot.lattice),
            cell_types: Array.from(snapshot.cellTypes),
            measurements: snapshot.measurements,
          }),
        },
        { name: `${stem}/final_state.png`, data: png },
        ...(await this.pifEntry(stem)),
      ]);
      download(`${stem}-results.zip`, new Blob([zip as BlobPart], { type: 'application/zip' }));
    } catch (e) {
      this.report('Could not export the results')(e);
    }
  }
}
