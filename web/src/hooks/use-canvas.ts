import type { SideAxis } from '@/services/view.service';

import { useViewService } from './use-view-service';

type CanvasRef = (canvas: HTMLCanvasElement | null) => (() => void) | undefined;

/** Ref callback that hands the lattice canvas to the renderer. */
export function useCanvas(): CanvasRef {
  return useViewService().attachCanvas;
}

/** Ref callback for a side slice canvas of a 3D lattice (xz or yz). */
export function useSideCanvas(axis: SideAxis): CanvasRef {
  return useViewService().attachSide[axis];
}

/** Ref callback for the canvas of the 3D view. */
export function useVolumeCanvas(): CanvasRef {
  return useViewService().attachVolumeCanvas;
}
