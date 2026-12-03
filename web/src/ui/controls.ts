/** Viewport toolbar: run transport (start, pause, continue, stop, step, reset), view and exports. */

import type { SimulationStatus } from '../simulation/protocol';
import type { ColorMode } from '../visualization/palette';

export interface ToolbarHandlers {
  start(): void;
  pause(): void;
  resume(): void;
  stop(): void;
  step(mcs: number): void;
  reset(): void;
  zoom(factor: number): void;
  fit(): void;
  fullscreen(): void;
  outlines(on: boolean): void;
  colorMode(mode: ColorMode): void;
  exportPng(): void;
  exportSnapshot(): void;
}

/** `document.getElementById` that fails loudly; `T` names the expected element type. */
// eslint-disable-next-line @typescript-eslint/no-unnecessary-type-parameters
function byId<T extends HTMLElement = HTMLElement>(id: string): T {
  const el = document.getElementById(id);
  if (!el) throw new Error(`Missing element #${id}`);
  return el as T;
}

/** Which transport actions are possible in each run state. */
export function transportState(status: SimulationStatus): {
  start: boolean;
  pause: boolean;
  resume: boolean;
  stop: boolean;
  step: boolean;
  reset: boolean;
} {
  return {
    start: status === 'ready' || status === 'stopped' || status === 'completed' || status === 'error',
    pause: status === 'running',
    resume: status === 'paused',
    stop: status === 'running' || status === 'paused',
    step: status === 'ready' || status === 'paused',
    reset: status !== 'loading',
  };
}

export class Toolbar {
  private readonly start = byId<HTMLButtonElement>('btn-start');
  private readonly pause = byId<HTMLButtonElement>('btn-pause');
  private readonly resume = byId<HTMLButtonElement>('btn-continue');
  private readonly stop = byId<HTMLButtonElement>('btn-stop');
  private readonly step = byId<HTMLButtonElement>('btn-step');
  private readonly stepSize = byId<HTMLInputElement>('step-size');
  private readonly reset = byId<HTMLButtonElement>('btn-reset');
  private readonly exportButtons = [byId<HTMLButtonElement>('btn-export-png'), byId<HTMLButtonElement>('btn-export-snapshot')];

  constructor(handlers: ToolbarHandlers) {
    this.start.addEventListener('click', () => {
      handlers.start();
    });
    this.pause.addEventListener('click', () => {
      handlers.pause();
    });
    this.resume.addEventListener('click', () => {
      handlers.resume();
    });
    this.stop.addEventListener('click', () => {
      handlers.stop();
    });
    this.step.addEventListener('click', () => {
      const n = Number(this.stepSize.value);
      if (Number.isInteger(n) && n >= 1) {
        this.stepSize.removeAttribute('aria-invalid');
        handlers.step(n);
      } else {
        this.stepSize.setAttribute('aria-invalid', 'true');
      }
    });
    this.reset.addEventListener('click', () => {
      handlers.reset();
    });
    byId('btn-zoom-in').addEventListener('click', () => {
      handlers.zoom(1.5);
    });
    byId('btn-zoom-out').addEventListener('click', () => {
      handlers.zoom(1 / 1.5);
    });
    byId('btn-fit').addEventListener('click', () => {
      handlers.fit();
    });
    byId('btn-fullscreen').addEventListener('click', () => {
      handlers.fullscreen();
    });
    const outlines = byId<HTMLInputElement>('toggle-outlines');
    outlines.addEventListener('change', () => {
      handlers.outlines(outlines.checked);
    });
    const mode = byId<HTMLSelectElement>('color-mode');
    mode.addEventListener('change', () => {
      handlers.colorMode(mode.value as ColorMode);
    });
    this.exportButtons[0]!.addEventListener('click', () => {
      handlers.exportPng();
    });
    this.exportButtons[1]!.addEventListener('click', () => {
      handlers.exportSnapshot();
    });
    document.addEventListener('keydown', (e) => {
      const target = e.target as HTMLElement | null;
      if (target && ['INPUT', 'SELECT', 'TEXTAREA', 'BUTTON'].includes(target.tagName)) return;
      if (e.code === 'Space') {
        e.preventDefault();
        if (!this.pause.disabled) handlers.pause();
        else if (!this.resume.disabled) handlers.resume();
        else if (!this.start.disabled) handlers.start();
      }
    });
  }

  setColorMode(mode: ColorMode): void {
    byId<HTMLSelectElement>('color-mode').value = mode;
  }

  /** Enables the controls that make sense in `status`. */
  setStatus(status: SimulationStatus): void {
    const t = transportState(status);
    this.start.disabled = !t.start;
    this.start.title = status === 'ready' ? 'Start the run' : 'Start a new run from the initial condition';
    this.pause.disabled = !t.pause;
    this.resume.disabled = !t.resume;
    this.stop.disabled = !t.stop;
    this.step.disabled = !t.step;
    this.stepSize.disabled = !t.step;
    this.reset.disabled = !t.reset;
    const hasState = status === 'ready' || status === 'paused' || status === 'running' || status === 'stopped' || status === 'completed';
    for (const b of this.exportButtons) b.disabled = !hasState;
  }
}
