/**
 * The services connect the React state to everything that is not React: the simulation worker
 * (via SimulationController), the replay recording, the canvas renderers and file exports. They
 * play the role of Redux middleware: components call their commands, they talk to the worker,
 * and every outcome comes back into the reducer as an action.
 */

import { type PifStore, browserPifStore } from '@/services/pif.service';
import { SimulationController } from '@/simulation/controller';

import { ActionSink, type Dispatch } from './action-sink';
import { ExportService } from './export.service';
import { ProjectService } from './project.service';
import { ReplayService } from './replay.service';
import { RunService } from './run.service';
import { ViewService } from './view.service';

export interface Services {
  run: RunService;
  replay: ReplayService;
  view: ViewService;
  projects: ProjectService;
  exports: ExportService;
  /** Connects the reducer's dispatch; returns the disconnect function. */
  connect: (dispatch: Dispatch) => () => void;
  dispose: () => void;
}

/** Builds the services once for the page, around one simulation worker. */
export function createServices(controller: SimulationController = new SimulationController(), pifs: PifStore = browserPifStore()): Services {
  const sink = new ActionSink();
  // The view draws what the replay shows, and the replay draws on the view: each reads the other when it is used.
  const replay: ReplayService = new ReplayService(
    controller,
    sink,
    () => view,
    () => run.status,
    () => run.liveFrame,
  );
  const view = new ViewService(controller, sink, () => replay.shownFrame());
  const run = new RunService(controller, pifs, sink, view, replay);
  const projects = new ProjectService(controller, pifs, sink, run);
  const exports = new ExportService(controller, pifs, sink, run, replay, view);
  return {
    run,
    replay,
    view,
    projects,
    exports,
    connect: sink.connect,
    dispose: () => {
      exports.dispose();
      run.dispose();
    },
  };
}
