/** Viewport toolbar: run controls, view controls and exports. */

import type { SimulationStatus } from '../simulation/protocol';
import type { ColorMode } from '../visualization/palette';

export interface ToolbarHandlers {
  play(): void;
  pause(): void;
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

function byId(id: string): HTMLElement {
  const el = document.getElementById(id);
  if (!el) throw new Error(`Missing element #${id}`);
  return el;
}

export class Toolbar {
  private readonly play = byId('btn-play') as HTMLButtonElement;
  private readonly pause = byId('btn-pause') as HTMLButtonElement;
  private readonly step = byId('btn-step') as HTMLButtonElement;
  private readonly stepSize = byId('step-size') as HTMLInputElement;
  private readonly reset = byId('btn-reset') as HTMLButtonElement;
  private readonly exportButtons = [
    byId('btn-export-png') as HTMLButtonElement,
    byId('btn-export-snapshot') as HTMLButtonElement,
  ];

  constructor(handlers: ToolbarHandlers) {
    this.play.addEventListener('click', () => {
      handlers.play();
    });
    this.pause.addEventListener('click', () => {
      handlers.pause();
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
    const outlines = byId('toggle-outlines') as HTMLInputElement;
    outlines.addEventListener('change', () => {
      handlers.outlines(outlines.checked);
    });
    const mode = byId('color-mode') as HTMLSelectElement;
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
      if (target && ['INPUT', 'SELECT', 'TEXTAREA'].includes(target.tagName)) return;
      if (e.code === 'Space') {
        e.preventDefault();
        if (!this.pause.disabled) handlers.pause();
        else if (!this.play.disabled) handlers.play();
      }
    });
  }

  setColorMode(mode: ColorMode): void {
    (byId('color-mode') as HTMLSelectElement).value = mode;
  }

  /** Enables the controls that make sense in `status`. */
  setStatus(status: SimulationStatus): void {
    const ready = status === 'paused' || status === 'running' || status === 'completed';
    this.play.disabled = status !== 'paused';
    this.pause.disabled = status !== 'running';
    this.step.disabled = status !== 'paused';
    this.stepSize.disabled = status !== 'paused';
    this.reset.disabled = status === 'loading';
    for (const b of this.exportButtons) b.disabled = !ready;
  }
}
