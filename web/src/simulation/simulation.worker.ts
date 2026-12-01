/**
 * Dedicated Web Worker hosting the WebAssembly engine. The main thread never runs Monte
 * Carlo work; it only exchanges typed messages with this worker.
 */

import init, {
  TissueSimulation,
  engineVersion,
  measurementColumns,
  presetJson,
  presetNames,
  sampleTimes,
} from '../../wasm/tissue_sim_wasm.js';
import type {
  ExperimentConfig,
  ProtocolConfig,
  SimulationConfig,
  WorkerCommand,
  WorkerResponse,
} from './protocol';

import { type EngineFactory, SimulationRunner, errorMessage } from './runner';

interface WorkerScope {
  postMessage(message: WorkerResponse, transfer?: Transferable[]): void;
  onmessage: ((event: MessageEvent<WorkerCommand>) => void) | null;
  close(): void;
}

const scope = self as unknown as WorkerScope;
const post = (message: WorkerResponse, transfer: Transferable[] = []): void => {
  scope.postMessage(message, transfer);
};

const queue: WorkerCommand[] = [];
let runner: SimulationRunner | null = null;

scope.onmessage = (event) => {
  const command = event.data;
  if (command.type === 'DISPOSE') {
    runner?.handle(command);
    scope.close();
    return;
  }
  if (runner) runner.handle(command);
  else queue.push(command);
};

post({ type: 'PROGRESS', phase: 'loading', fraction: 0 });

init()
  .then(() => {
    const factory: EngineFactory = {
      create: (config: SimulationConfig) => new TissueSimulation(JSON.stringify(config)),
      sampleTimes: (protocol: ProtocolConfig) => Array.from(sampleTimes(JSON.stringify(protocol))),
      version: engineVersion(),
      columns: measurementColumns(),
    };
    runner = new SimulationRunner(factory, post);
    post({ type: 'PROGRESS', phase: 'loading', fraction: 1 });
    post({
      type: 'PRESETS',
      // Presets are defined once, in Rust (`ExperimentConfig::preset`).
      presets: presetNames().map((name) => JSON.parse(presetJson(name)) as ExperimentConfig),
      engineVersion: factory.version,
    });
    for (const command of queue.splice(0)) runner.handle(command);
  })
  .catch((error: unknown) => {
    post({
      type: 'ERROR',
      message: `Could not load the WebAssembly engine: ${errorMessage(error)}`,
      command: null,
    });
  });
