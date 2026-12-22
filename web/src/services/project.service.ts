import type { PifStore } from '@/services/pif.service';
import type { SimulationController } from '@/simulation/controller';
import type { Project, SimulationConfig } from '@/models/project.model';
import { storedProject } from '@/state/library/library';
import type { Library, StoredProject } from '@/models/library.model';

import type { ActionSink } from './action-sink';
import type { RunService } from './run.service';

/** The projects of the library: opening, adding, changing and deleting them, and checking a project in the engine. */
export class ProjectService {
  constructor(
    private readonly controller: SimulationController,
    private readonly pifs: PifStore,
    private readonly sink: ActionSink,
    private readonly run: RunService,
  ) {}

  openProject(stored: StoredProject): void {
    this.sink.dispatch({ type: 'library/open', id: stored.id });
    if (this.run.current?.id !== stored.id) {
      this.run.load(stored, false);
    }
  }

  /** Adds a new project to the library and opens it (and runs it with `run`). */
  createProject(project: Project, parentId: string | null, run: boolean, pif?: string): StoredProject {
    const stored = storedProject(project, parentId, pif);
    this.sink.dispatch({ type: 'library/add', project: stored });
    this.sink.dispatch({ type: 'dialog/close' });
    this.run.load(stored, run);
    return stored;
  }

  /** Changes a project's name, description or reference (its model stays fixed). */
  updateMeta(id: string, project: Project): void {
    this.sink.dispatch({ type: 'library/updateMeta', id, project });
    this.run.renamed(id, project);
  }

  deleteProject(id: string, library: Library): void {
    const remaining = library.projects.filter((p) => p.id !== id);
    const wasActive = library.activeId === id;
    const next = wasActive ? (remaining[0] ?? null) : null;
    this.sink.dispatch({ type: 'library/remove', id, nextActiveId: wasActive ? (next?.id ?? null) : library.activeId });
    // A PIF file no other project uses goes with the project.
    const pif = library.projects.find((p) => p.id === id)?.pif;
    if (pif !== undefined && !remaining.some((p) => p.pif === pif)) {
      void this.pifs.delete(pif).catch(() => undefined);
    }
    if (!wasActive) {
      return;
    }
    if (next) {
      this.run.load(next, false);
    } else {
      this.run.close();
    }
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
}
