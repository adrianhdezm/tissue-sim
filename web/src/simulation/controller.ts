/**
 * Main-thread façade of the simulation worker: typed commands out, typed events in,
 * promise-based request/response for snapshots and exports.
 */

import type {
  ExperimentConfig,
  ExportPayload,
  FramePayload,
  Measurements,
  RunSettings,
  SimulationStatus,
  SnapshotPayload,
  WorkerCommand,
  WorkerResponse,
} from './protocol';

/** The parts of `Worker` the controller needs (injectable for tests). */
export interface WorkerLike {
  postMessage(message: WorkerCommand): void;
  onmessage: ((event: MessageEvent<WorkerResponse>) => void) | null;
  onerror: ((event: ErrorEvent) => void) | null;
  terminate(): void;
}

export interface ControllerEvents {
  presets: (presets: ExperimentConfig[], engineVersion: string) => void;
  ready: (info: Extract<WorkerResponse, { type: 'READY' }>) => void;
  status: (status: SimulationStatus, mcs: number) => void;
  progress: (phase: 'loading' | 'equilibrating', fraction: number) => void;
  frame: (frame: FramePayload) => void;
  measurement: (sample: Measurements, annealed: boolean) => void;
  completed: (mcs: number) => void;
  error: (message: string, command: string | null) => void;
}

type Handlers = { [K in keyof ControllerEvents]: ControllerEvents[K][] };

export function createWorker(): WorkerLike {
  return new Worker(new URL('./simulation.worker.ts', import.meta.url), {
    type: 'module',
    name: 'tissue-sim-engine',
  });
}

export class SimulationController {
  private readonly handlers: Handlers = {
    presets: [],
    ready: [],
    status: [],
    progress: [],
    frame: [],
    measurement: [],
    completed: [],
    error: [],
  };
  private nextRequestId = 1;
  private readonly pending = new Map<
    number,
    { resolve: (value: SnapshotPayload | ExportPayload) => void; reject: (error: Error) => void }
  >();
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

  initialize(experiment: ExperimentConfig, settings: RunSettings): void {
    this.send({ type: 'INITIALIZE', experiment, settings });
  }

  reset(experiment: ExperimentConfig, settings: RunSettings): void {
    this.send({ type: 'RESET', experiment, settings });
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

  updateParameters(update: Omit<Extract<WorkerCommand, { type: 'UPDATE_PARAMETERS' }>, 'type'>): void {
    this.send({ type: 'UPDATE_PARAMETERS', ...update });
  }

  /** Tells the worker the last frame has been drawn (backpressure). */
  ackFrame(): void {
    this.send({ type: 'FRAME_ACK' });
  }

  requestSnapshot(annealed: boolean): Promise<SnapshotPayload> {
    return this.request({ type: 'REQUEST_SNAPSHOT', requestId: this.nextRequestId++, annealed }) as Promise<SnapshotPayload>;
  }

  exportData(): Promise<ExportPayload> {
    return this.request({ type: 'EXPORT_DATA', requestId: this.nextRequestId++ }) as Promise<ExportPayload>;
  }

  dispose(): void {
    if (this.disposed) return;
    this.send({ type: 'DISPOSE' });
    this.disposed = true;
    for (const p of this.pending.values()) p.reject(new Error('Simulation disposed.'));
    this.pending.clear();
    this.worker.terminate();
  }

  private request(command: Extract<WorkerCommand, { requestId: number }>): Promise<SnapshotPayload | ExportPayload> {
    return new Promise((resolve, reject) => {
      this.pending.set(command.requestId, { resolve, reject });
      this.send(command);
    });
  }

  private send(command: WorkerCommand): void {
    if (this.disposed) return;
    this.worker.postMessage(command);
  }

  private emit<K extends keyof ControllerEvents>(event: K, ...args: Parameters<ControllerEvents[K]>): void {
    for (const handler of this.handlers[event]) {
      (handler as (...a: Parameters<ControllerEvents[K]>) => void)(...args);
    }
  }

  private receive(message: WorkerResponse): void {
    switch (message.type) {
      case 'PRESETS':
        this.emit('presets', message.presets, message.engineVersion);
        break;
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
      case 'MEASUREMENTS':
        this.emit('measurement', message.sample, message.annealed);
        break;
      case 'COMPLETED':
        this.emit('completed', message.mcs);
        break;
      case 'SNAPSHOT':
      case 'EXPORT': {
        const pending = this.pending.get(message.requestId);
        this.pending.delete(message.requestId);
        const { type: _type, ...payload } = message;
        pending?.resolve(payload);
        break;
      }
      case 'ERROR':
        // A failed request rejects its promise as well as raising the error event.
        if (message.command === 'REQUEST_SNAPSHOT' || message.command === 'EXPORT_DATA') {
          for (const [id, p] of this.pending) {
            p.reject(new Error(message.message));
            this.pending.delete(id);
          }
        }
        this.emit('error', message.message, message.command);
        break;
    }
  }
}
