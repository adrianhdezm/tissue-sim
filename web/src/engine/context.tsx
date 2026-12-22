/**
 * React side of the engine: one engine for the page, handed to the components that send it
 * commands or give it a canvas to draw on.
 */

import { type ReactNode, createContext, use } from 'react';

import type { Engine } from './engine';

const EngineContext = createContext<Engine | null>(null);

export function EngineProvider({ engine, children }: { engine: Engine; children: ReactNode }) {
  return <EngineContext value={engine}>{children}</EngineContext>;
}

/** Commands that reach the simulation (open, run, replay, export…). */
export function useEngine(): Engine {
  const engine = use(EngineContext);
  if (!engine) {
    throw new Error('useEngine must be used inside <EngineProvider>.');
  }
  return engine;
}

/** Ref callback that hands the lattice canvas to the engine's renderer. */
export function useCanvas(): (canvas: HTMLCanvasElement | null) => (() => void) | undefined {
  return useEngine().attachCanvas;
}

/** Ref callback for a side slice canvas of a 3D lattice (xz or yz). */
export function useSideCanvas(axis: 'xz' | 'yz'): (canvas: HTMLCanvasElement | null) => (() => void) | undefined {
  return useEngine().attachSide[axis];
}

/** Ref callback for the canvas of the 3D view. */
export function useVolumeCanvas(): (canvas: HTMLCanvasElement | null) => (() => void) | undefined {
  return useEngine().attachVolumeCanvas;
}
