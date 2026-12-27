/**
 * Dedicated Web Worker hosting the WebAssembly engine. The main thread never runs Monte
 * Carlo work; it only exchanges typed messages with this worker. Project files (YAML) are
 * parsed and written by the Rust engine too, so the browser and the CLI share one format.
 */

import init, {
  TissueSimulation,
  browserIssues,
  checkPif,
  defaultProject,
  engineVersion,
  measurementColumns,
  parseProject,
  projectToYaml,
  sampleTimes,
  validateProject,
} from '../../wasm/tissue_sim_wasm.js';
import type { WorkerCommand, WorkerResponse } from './protocol';
import type { Project, ProtocolConfig, SimulationConfig } from '@/models/project.model';

import { type EngineFactory, type Scheduler, SimulationRunner, errorMessage } from './runner';

/** Example projects shipped with the app: the YAML files in the repository's `projects/`. */
const EXAMPLE_FILES = import.meta.glob<string>('../../../projects/*.yaml', {
  query: '?raw',
  import: 'default',
  eager: true,
});

/** Examples listed first, in this order; any other file follows alphabetically. */
const EXAMPLE_ORDER = ['quick-demo', 'cell-sorting-3d', 'graner-glazier-1992-400-cells', 'graner-glazier-1992'];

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

/**
 * Runs `callback` after `delayMs`. Back-to-back `setTimeout(…, 0)` calls are clamped to at least
 * 4 ms after a few nestings, which would idle the engine ~15 % of the time between 24 ms batches;
 * an immediate callback goes through a MessageChannel instead, which yields to incoming commands
 * without the clamp.
 */
function createScheduler(): Scheduler {
  const channel = new MessageChannel();
  const due: (() => void)[] = [];
  channel.port1.onmessage = () => {
    due.shift()?.();
  };
  return (callback, delayMs) => {
    if (delayMs > 0) {
      setTimeout(callback, delayMs);
      return;
    }
    due.push(callback);
    channel.port2.postMessage(null);
  };
}

scope.onmessage = (event) => {
  const command = event.data;
  if (command.type === 'DISPOSE') {
    runner?.handle(command);
    scope.close();
    return;
  }
  if (runner) {
    runner.handle(command);
  } else {
    queue.push(command);
  }
};

function loadExamples(parse: (text: string) => Project): Project[] {
  const rank = (name: string): number => {
    const i = EXAMPLE_ORDER.indexOf(name);
    return i < 0 ? EXAMPLE_ORDER.length : i;
  };
  const projects: Project[] = [];
  const files = Object.entries(EXAMPLE_FILES);
  for (const [path, text] of files) {
    try {
      projects.push(parse(text));
    } catch (error) {
      post({ type: 'ERROR', message: `Example ${path} is invalid: ${errorMessage(error)}`, command: null });
    }
  }
  return projects.sort((a, b) => rank(a.name) - rank(b.name) || a.name.localeCompare(b.name));
}

post({ type: 'PROGRESS', phase: 'loading', fraction: 0 });

init()
  .then(() => {
    const parse = (text: string): Project => JSON.parse(parseProject(text)) as Project;
    const factory: EngineFactory = {
      create: (config: SimulationConfig, pif?: string) =>
        pif === undefined ? new TissueSimulation(JSON.stringify(config)) : TissueSimulation.fromPif(JSON.stringify(config), pif),
      sampleTimes: (protocol: ProtocolConfig) => Array.from(sampleTimes(JSON.stringify(protocol))),
      validateProject: (project: Project, hasPif: boolean) => {
        validateProject(JSON.stringify(project), hasPif);
      },
      checkPif: (config: SimulationConfig, text: string) => checkPif(JSON.stringify(config), text),
      parseProject: parse,
      projectToYaml: (project: Project) => projectToYaml(JSON.stringify(project)),
      browserIssues: (project: Project, hasPif: boolean) => browserIssues(JSON.stringify(project), hasPif),
      version: engineVersion(),
      columns: measurementColumns(),
    };
    runner = new SimulationRunner(factory, post, () => performance.now(), createScheduler());
    post({ type: 'PROGRESS', phase: 'loading', fraction: 1 });
    post({
      type: 'ENGINE_READY',
      engineVersion: factory.version,
      defaultProject: JSON.parse(defaultProject()) as Project,
      examples: loadExamples(parse),
    });
    const waiting = queue.splice(0);
    for (const command of waiting) {
      runner.handle(command);
    }
  })
  .catch((error: unknown) => {
    post({
      type: 'ERROR',
      message: `Could not load the WebAssembly engine: ${errorMessage(error)}`,
      command: null,
    });
  });
