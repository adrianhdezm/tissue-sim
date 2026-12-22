/**
 * React side of the services: one set for the page, handed to the components that send them
 * commands or give them a canvas to draw on.
 */

import { type ReactNode, createContext, use } from 'react';

import type { Services } from '@/services/services';
import type { SideAxis } from '@/services/view.service';

type CanvasRef = (canvas: HTMLCanvasElement | null) => (() => void) | undefined;

const ServicesContext = createContext<Services | null>(null);

export function ServicesProvider({ services, children }: { services: Services; children: ReactNode }) {
  return <ServicesContext value={services}>{children}</ServicesContext>;
}

/** Commands that reach the simulation (open, run, replay, export…). */
export function useServices(): Services {
  const services = use(ServicesContext);
  if (!services) {
    throw new Error('useServices must be used inside <ServicesProvider>.');
  }
  return services;
}

/** Ref callback that hands the lattice canvas to the renderer. */
export function useCanvas(): CanvasRef {
  return useServices().view.attachCanvas;
}

/** Ref callback for a side slice canvas of a 3D lattice (xz or yz). */
export function useSideCanvas(axis: SideAxis): CanvasRef {
  return useServices().view.attachSide[axis];
}

/** Ref callback for the canvas of the 3D view. */
export function useVolumeCanvas(): CanvasRef {
  return useServices().view.attachVolumeCanvas;
}
