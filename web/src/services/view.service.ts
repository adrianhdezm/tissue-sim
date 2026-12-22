import type { SimulationController } from '@/simulation/controller';
import type { FramePayload, SlicePosition } from '@/simulation/protocol';
import type { VolumeView } from '@/state/run/run.reducer';
import type { ColorMode } from '@/visualization/palette';
import { type LatticeFrame, LatticeRenderer } from '@/visualization/renderer';
import { VolumeRenderer } from '@/visualization/volume';

import type { ActionSink } from './action-sink';

/** The side slices of a 3D lattice: xz (width × depth) and yz (height × depth). */
export type SideAxis = 'xz' | 'yz';

type CanvasRef = (canvas: HTMLCanvasElement | null) => (() => void) | undefined;

/** Least time between two volume transfers while the 3D view is open. */
const VOLUME_INTERVAL_MS = 400;

/** The canvases on screen: the lattice, the side slices and the 3D view of a 3D lattice, and how they draw. */
export class ViewService {
  private renderer: LatticeRenderer | null = null;
  private readonly sideRenderers: Record<SideAxis, LatticeRenderer | null> = { xz: null, yz: null };
  private readonly sideFrames: Record<SideAxis, LatticeFrame | null> = { xz: null, yz: null };
  private volumeRenderer: VolumeRenderer | null = null;
  private volumeView: VolumeView = 'slices';
  private hiddenTypes: number[] = [];
  private volumeInFlight = false;
  private lastVolumeAt = -Infinity;
  private mode: ColorMode = 'type';
  private outlinesOn = true;

  /** `shown` is the frame on screen when a canvas is attached: the replayed one or the live one. */
  constructor(
    private readonly controller: SimulationController,
    private readonly sink: ActionSink,
    private readonly shown: () => LatticeFrame | null,
  ) {}

  get colorMode(): ColorMode {
    return this.mode;
  }

  get outlines(): boolean {
    return this.outlinesOn;
  }

  /** Ref callback for the lattice canvas (React 19 ref cleanup). */
  readonly attachCanvas: CanvasRef = (canvas) => {
    if (!canvas) {
      return undefined;
    }
    const renderer = new LatticeRenderer(canvas);
    renderer.setMode(this.mode);
    renderer.setOutlines(this.outlinesOn);
    if (this.hiddenTypes.length > 0) {
      renderer.setHiddenTypes(this.hiddenTypes);
    }
    const shown = this.shown();
    if (shown) {
      renderer.setFrame(shown);
    }
    this.renderer = renderer;
    return () => {
      renderer.dispose();
      if (this.renderer === renderer) {
        this.renderer = null;
      }
    };
  };

  /** Ref callbacks for the side slice canvases of a 3D lattice (stable identities). */
  readonly attachSide: Record<SideAxis, CanvasRef> = {
    xz: this.sideAttacher('xz'),
    yz: this.sideAttacher('yz'),
  };

  private sideAttacher(axis: SideAxis): CanvasRef {
    return (canvas) => {
      if (!canvas) {
        return undefined;
      }
      const renderer = new LatticeRenderer(canvas);
      renderer.setMode(this.mode);
      renderer.setOutlines(this.outlinesOn);
      renderer.setHiddenTypes(this.hiddenTypes);
      const frame = this.sideFrames[axis];
      if (frame) {
        renderer.setFrame(frame);
      }
      this.sideRenderers[axis] = renderer;
      return () => {
        renderer.dispose();
        if (this.sideRenderers[axis] === renderer) {
          this.sideRenderers[axis] = null;
        }
      };
    };
  }

  /** Ref callback for the canvas of the 3D view. */
  readonly attachVolumeCanvas: CanvasRef = (canvas) => {
    if (!canvas) {
      return undefined;
    }
    const renderer = new VolumeRenderer(canvas);
    renderer.setMode(this.mode);
    renderer.setHiddenTypes(this.hiddenTypes);
    this.volumeRenderer = renderer;
    this.lastVolumeAt = -Infinity;
    this.refreshVolume();
    return () => {
      renderer.dispose();
      if (this.volumeRenderer === renderer) {
        this.volumeRenderer = null;
      }
    };
  };

  /** Draws `frame` on the lattice canvas. */
  showFrame(frame: LatticeFrame): void {
    this.renderer?.setFrame(frame);
  }

  /** Draws the side slices of a live 3D frame, and asks for the volume when the 3D view is open. */
  showSides(frame: FramePayload): void {
    if (!frame.volume) {
      return;
    }
    const { xz, yz, depth, xzFields, yzFields } = frame.volume;
    const side = (axis: SideAxis, lattice: Uint32Array, width: number, fields: LatticeFrame['fields']): void => {
      const f: LatticeFrame = { lattice, cellTypes: frame.cellTypes, width, height: depth, ...(fields ? { fields } : {}) };
      this.sideFrames[axis] = f;
      this.sideRenderers[axis]?.setFrame(f);
    };
    side('xz', xz, frame.width, xzFields);
    side('yz', yz, frame.height, yzFields);
    this.refreshVolume();
  }

  /** Empties the lattice canvas. */
  clearLattice(): void {
    this.renderer?.clear();
  }

  /** A new run: every canvas empty, every cell type shown. */
  reset(): void {
    this.renderer?.clear();
    this.sideFrames.xz = null;
    this.sideFrames.yz = null;
    this.sideRenderers.xz?.clear();
    this.sideRenderers.yz?.clear();
    this.hiddenTypes = [];
    this.applyHiddenTypes();
  }

  setColorMode(mode: ColorMode): void {
    this.mode = mode;
    this.renderer?.setMode(mode);
    this.sideRenderers.xz?.setMode(mode);
    this.sideRenderers.yz?.setMode(mode);
    this.volumeRenderer?.setMode(mode);
    this.sink.dispatch({ type: 'view/colorMode', mode });
  }

  setOutlines(on: boolean): void {
    this.outlinesOn = on;
    this.renderer?.setOutlines(on);
    this.sideRenderers.xz?.setOutlines(on);
    this.sideRenderers.yz?.setOutlines(on);
    this.sink.dispatch({ type: 'view/outlines', on });
  }

  zoom(factor: number): void {
    if (this.volumeView === 'volume' && this.volumeRenderer) {
      this.volumeRenderer.zoomAt(factor);
    } else {
      this.renderer?.zoomAt(factor);
    }
  }

  fit(): void {
    if (this.volumeView === 'volume' && this.volumeRenderer) {
      this.volumeRenderer.resetView();
    } else {
      this.renderer?.resetView();
    }
  }

  /** 3D: moves the slices on screen (the xy slice is also the one recorded). */
  setSlice(slice: SlicePosition): void {
    this.sink.dispatch({ type: 'lattice/slice', slice });
    this.controller.setSlice(slice);
  }

  /** 3D: slices or the 3D view. */
  setVolumeView(view: VolumeView): void {
    this.volumeView = view;
    this.sink.dispatch({ type: 'lattice/view', view });
  }

  /** 3D: cell types drawn as the medium in every view. */
  setHiddenTypes(types: number[]): void {
    this.hiddenTypes = [...types].sort((a, b) => a - b);
    this.applyHiddenTypes();
    this.sink.dispatch({ type: 'lattice/hiddenTypes', hiddenTypes: this.hiddenTypes });
  }

  private applyHiddenTypes(): void {
    this.renderer?.setHiddenTypes(this.hiddenTypes);
    this.sideRenderers.xz?.setHiddenTypes(this.hiddenTypes);
    this.sideRenderers.yz?.setHiddenTypes(this.hiddenTypes);
    this.volumeRenderer?.setHiddenTypes(this.hiddenTypes);
  }

  /** Asks the worker for the whole lattice while the 3D view is open (one at a time). */
  private refreshVolume(): void {
    if (!this.volumeRenderer || this.volumeInFlight) {
      return;
    }
    const now = performance.now();
    if (now - this.lastVolumeAt < VOLUME_INTERVAL_MS) {
      return;
    }
    this.volumeInFlight = true;
    this.lastVolumeAt = now;
    this.controller
      .requestVolume()
      .then((volume) => {
        this.volumeRenderer?.setFrame(volume);
      })
      .catch(() => {
        // No run yet (the view opens before the engine is ready): the next frame retries.
      })
      .finally(() => {
        this.volumeInFlight = false;
      });
  }
}
