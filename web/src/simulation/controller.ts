/**
 * Main-thread façade of the simulation worker: typed commands out, typed events in,
 * promise-based request/response for snapshots, exports and project files.
 */

import type { WorkerCommand, WorkerResponse } from './protocol';
import type { ExportPayload, FramePayload, RecordPayload, RunSettings, SimulationStatus, SlicePosition, SnapshotPayload, VolumePayload } from '@/models/simulation.model';
import type { Measurements, Project, SimulationConfig } from '@/models/project.model';

/** The parts of `Worker` the controller needs (injectable for tests). */
export interface WorkerLike {
  postMessage(message: WorkerCommand): void;
  onmessage: ((event: MessageEvent<WorkerResponse>) => void) | null;
  onerror: ((event: ErrorEvent) => void) | null;
  terminate(): void;
}

export interface ControllerEvents {
  engine: (info: { engineVersion: string; defaultProject: Project; examples: Project[] }) => void;
  ready: (info: Extract<WorkerResponse, { type: 'READY' }>) => void;
  status: (status: SimulationStatus, mcs: number) => void;
  progress: (phase: 'loading' | 'equilibrating', fraction: number) => void;
  frame: (frame: FramePayload) => void;
  record: (record: RecordPayload) => void;
  measurement: (sample: Measurements, annealed: boolean) => void;
  samplesReset: (annealed: boolean) => void;
  settings: (settings: RunSettings) => void;
  completed: (mcs: number) => void;
  error: (message: string, command: string | null) => void;
}

type Handlers = { [K in keyof ControllerEvents]: ControllerEvents[K][] };

type Reply = SnapshotPayload | ExportPayload | VolumePayload | Project | string | string[] | number;

export function createWorker(): WorkerLike {
  return new Worker(new URL('./simulation.worker.ts', import.meta.url), {
    type: 'module',
    name: 'tissue-sim-engine',
  });
}

export class SimulationController {
  private readonly handlers: Handlers = {
    engine: [],
    ready: [],
    status: [],
    progress: [],
    frame: [],
    record: [],
    measurement: [],
    samplesReset: [],
    settings: [],
    completed: [],
    error: [],
  };
  private nextRequestId = 1;
  private readonly pending = new Map<number, { resolve: (value: Reply) => void; reject: (error: Error) => void }>();
  private disposed = false;

  constructor(private readonly worker: WorkerLike = createWorker()) {
    worker.onmessage = (event) => {
      this.receive(event.data);
    };
    worker.onerror = (event) => {
      event.preventDefault();
      this.emit('error', `Simulation worker failed: ${event.message || 'unknown error'}`, null);
    };
  }

  on<K extends keyof ControllerEvents>(event: K, handler: ControllerEvents[K]): void {
    this.handlers[event].push(handler);
  }

  /** Builds the initial condition of `project`; with `autoplay` the run starts when ready. */
  load(project: Project, settings: RunSettings, autoplay = false, pif?: string): void {
    this.send(pif === undefined ? { type: 'LOAD', project, settings, autoplay } : { type: 'LOAD', project, settings, autoplay, pif });
  }

  play(): void {
    this.send({ type: 'PLAY' });
  }

  pause(): void {
    this.send({ type: 'PAUSE' });
  }

  step(mcs: number): void {
    this.send({ type: 'STEP', mcs });
  }

  stop(): void {
    this.send({ type: 'STOP' });
  }

  /** Drops the current simulation, even one still initialising. */
  unload(): void {
    this.send({ type: 'UNLOAD' });
  }

  updateParameters(update: Omit<Extract<WorkerCommand, { type: 'UPDATE_PARAMETERS' }>, 'type'>): void {
    this.send({ type: 'UPDATE_PARAMETERS', ...update });
  }

  setRecordInterval(intervalMcs: number): void {
    this.send({ type: 'SET_RECORD_INTERVAL', intervalMcs });
  }

  /** Tells the worker the last frame has been drawn (backpressure). */
  ackFrame(): void {
    this.send({ type: 'FRAME_ACK' });
  }

  requestSnapshot(annealed: boolean): Promise<SnapshotPayload> {
    return this.request({ type: 'REQUEST_SNAPSHOT', requestId: this.nextRequestId++, annealed }) as Promise<SnapshotPayload>;
  }

  /** 3D: moves the slices that frames carry. */
  setSlice(position: SlicePosition): void {
    this.send({ type: 'SET_SLICE', position });
  }

  /** 3D: the whole lattice, for the 3D view. */
  requestVolume(): Promise<VolumePayload> {
    return this.request({ type: 'REQUEST_VOLUME', requestId: this.nextRequestId++ }) as Promise<VolumePayload>;
  }

  exportData(): Promise<ExportPayload> {
    return this.request({ type: 'EXPORT_DATA', requestId: this.nextRequestId++ }) as Promise<ExportPayload>;
  }

  /** Parses a project document (YAML or JSON) in the engine. */
  parseProject(text: string): Promise<Project> {
    return this.request({ type: 'PARSE_PROJECT', requestId: this.nextRequestId++, text }) as Promise<Project>;
  }

  /** Validates a project and writes it as YAML in the engine. */
  serializeProject(project: Project): Promise<string> {
    return this.request({ type: 'SERIALIZE_PROJECT', requestId: this.nextRequestId++, project }) as Promise<string>;
  }

  /** Validates a project in the engine; resolves to why it cannot run in the browser. */
  browserIssues(project: Project, hasPif = false): Promise<string[]> {
    return this.request({ type: 'CHECK_PROJECT', requestId: this.nextRequestId++, project, hasPif }) as Promise<string[]>;
  }

  /** Reads a PIF text for a configuration in the engine; resolves to its number of cells. */
  checkPif(simulation: SimulationConfig, text: string): Promise<number> {
    return this.request({ type: 'CHECK_PIF', requestId: this.nextRequestId++, simulation, text }) as Promise<number>;
  }

  dispose(): void {
    if (this.disposed) {
      return;
    }
    this.send({ type: 'DISPOSE' });
    this.disposed = true;
    for (const p of this.pending.values()) {
      p.reject(new Error('Simulation disposed.'));
    }
    this.pending.clear();
    this.worker.terminate();
  }

  private request(command: Extract<WorkerCommand, { requestId: number }>): Promise<Reply> {
    return new Promise((resolve, reject) => {
      if (this.disposed) {
        reject(new Error('Simulation disposed.'));
        return;
      }
      this.pending.set(command.requestId, { resolve, reject });
      this.send(command);
    });
  }

  private send(command: WorkerCommand): void {
    if (this.disposed) {
      return;
    }
    this.worker.postMessage(command);
  }

  private emit<K extends keyof ControllerEvents>(event: K, ...args: Parameters<ControllerEvents[K]>): void {
    for (const handler of this.handlers[event]) {
      (handler as (...a: Parameters<ControllerEvents[K]>) => void)(...args);
    }
  }

  private settle(requestId: number, value: Reply): void {
    const pending = this.pending.get(requestId);
    this.pending.delete(requestId);
    pending?.resolve(value);
  }

  private receive(message: WorkerResponse): void {
    switch (message.type) {
      case 'ENGINE_READY': {
        const { type: _type, ...info } = message;
        this.emit('engine', info);
        break;
      }
      case 'READY':
        this.emit('ready', message);
        break;
      case 'STATUS':
        this.emit('status', message.status, message.mcs);
        break;
      case 'PROGRESS':
        this.emit('progress', message.phase, message.fraction);
        break;
      case 'FRAME': {
        const { type: _type, ...frame } = message;
        this.emit('frame', frame);
        break;
      }
      case 'RECORD': {
        const { type: _type, ...record } = message;
        this.emit('record', record);
        break;
      }
      case 'MEASUREMENTS':
        this.emit('measurement', message.sample, message.annealed);
        break;
      case 'SAMPLES_RESET':
        this.emit('samplesReset', message.annealed);
        break;
      case 'SETTINGS':
        this.emit('settings', message.settings);
        break;
      case 'COMPLETED':
        this.emit('completed', message.mcs);
        break;
      case 'SNAPSHOT':
      case 'VOLUME':
      case 'EXPORT': {
        const { type: _type, ...payload } = message;
        this.settle(message.requestId, payload);
        break;
      }
      case 'PROJECT':
        this.settle(message.requestId, message.project);
        break;
      case 'PROJECT_YAML':
        this.settle(message.requestId, message.yaml);
        break;
      case 'PROJECT_ISSUES':
        this.settle(message.requestId, message.issues);
        break;
      case 'PIF_CHECKED':
        this.settle(message.requestId, message.cells);
        break;
      case 'ERROR': {
        // A failed request rejects its own promise; the caller reports it.
        const pending = message.requestId !== undefined ? this.pending.get(message.requestId) : undefined;
        if (pending && message.requestId !== undefined) {
          this.pending.delete(message.requestId);
          pending.reject(new Error(message.message));
          break;
        }
        this.emit('error', message.message, message.command);
        break;
      }
    }
  }
}
