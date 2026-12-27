/**
 * Canvas renderer of lattice frames: nearest-neighbour scaling, optional cell outlines,
 * zoom and pan. Draws exactly the ids and types received from the worker.
 */

import { OUTLINE, OUTLINE_GRAYSCALE, cellColor, fieldColor, isFieldMode, typeColor } from '@/helpers/palette.helper';
import type { ColorMode, LatticeFrame } from '@/models/lattice.model';

const NONE_HIDDEN: ReadonlySet<number> = new Set();

/**
 * Most pixels the on-screen buffer may hold (32 MB of RGBA). Without a cap, outlines on a
 * large lattice zoomed in on a high-density screen would ask for buffers of hundreds of MB.
 */
export const MAX_BUFFER_PIXELS = 8 * 1024 * 1024;

/** Pixels per site of the on-screen buffer: enough for outlines when zoomed in, within the cap. */
export function bufferScale(width: number, height: number, pxPerSite: number, outlines: boolean): number {
  if (!outlines) {
    return 1;
  }
  const wanted = Math.max(1, Math.min(6, Math.floor(pxPerSite / 2)));
  const affordable = Math.max(1, Math.floor(Math.sqrt(MAX_BUFFER_PIXELS / Math.max(1, width * height))));
  return Math.min(wanted, affordable);
}

/**
 * Rasterises a frame into RGBA pixels. Each site becomes a `scale × scale` block; with
 * `outlines` (and `scale ≥ 2`) the last pixel column/row of a block is drawn in the outline
 * colour where the right/lower neighbour belongs to a different cell. Every pixel is written,
 * so `target` (pixels of the right size from an earlier call) is reused rather than reallocated.
 */
export function rasterize(
  frame: LatticeFrame,
  mode: ColorMode,
  outlines: boolean,
  scale: number,
  hidden: ReadonlySet<number> = NONE_HIDDEN,
  target?: Uint8ClampedArray<ArrayBuffer>,
): ImageData {
  const { cellTypes, width, height } = frame;
  // Hidden types are the medium, outlines included.
  const lattice = hidden.size > 0 ? frame.lattice.map((id) => (hidden.has(cellTypes[id] ?? 0) ? 0 : id)) : frame.lattice;
  // A field mode colours each site by the field, scaled to the frame's range; frames
  // without that field (replay, plain projects) fall back to the type colours.
  const field = isFieldMode(mode) ? frame.fields?.[mode] : undefined;
  let lo = Infinity;
  let hi = -Infinity;
  if (field) {
    for (const v of field) {
      if (v < lo) {
        lo = v;
      }
      if (v > hi) {
        hi = v;
      }
    }
  }
  const span = hi > lo ? hi - lo : 1;
  const pw = width * scale;
  const ph = height * scale;
  const data = target?.length === pw * ph * 4 ? target : new Uint8ClampedArray(pw * ph * 4);
  const outline = mode === 'grayscale' ? OUTLINE_GRAYSCALE : OUTLINE;
  const drawOutlines = outlines && scale >= 2;
  // Per-id colour cache (ids are dense: `cellTypes` is indexed by id).
  const cache: (readonly [number, number, number] | undefined)[] = new Array<undefined>(cellTypes.length);
  const colorOf = (id: number): readonly [number, number, number] => {
    let c = cache[id];
    if (!c) {
      const t = cellTypes[id] ?? 0;
      c = mode === 'cell' ? cellColor(id, t) : typeColor(mode, t);
      cache[id] = c;
    }
    return c;
  };
  for (let y = 0; y < height; y++) {
    for (let x = 0; x < width; x++) {
      const id = lattice[y * width + x]!;
      const base = field ? fieldColor((field[y * width + x]! - lo) / span) : colorOf(id);
      const differsRight = drawOutlines && x + 1 < width && lattice[y * width + x + 1] !== id;
      const differsDown = drawOutlines && y + 1 < height && lattice[(y + 1) * width + x] !== id;
      for (let dy = 0; dy < scale; dy++) {
        let offset = ((y * scale + dy) * pw + x * scale) * 4;
        for (let dx = 0; dx < scale; dx++) {
          const edge = (differsRight && dx === scale - 1) || (differsDown && dy === scale - 1);
          const c = edge ? outline : base;
          data[offset] = c[0];
          data[offset + 1] = c[1];
          data[offset + 2] = c[2];
          data[offset + 3] = 255;
          offset += 4;
        }
      }
    }
  }
  return new ImageData(data, pw, ph);
}

/** A frame rendered at 3 px per site, as a PNG blob. */
export function framePng(frame: LatticeFrame, mode: ColorMode, outlines: boolean): Promise<Blob> {
  const image = rasterize(frame, mode, outlines, 3);
  const canvas = document.createElement('canvas');
  canvas.width = image.width;
  canvas.height = image.height;
  canvas.getContext('2d')!.putImageData(image, 0, 0);
  return new Promise((resolve, reject) => {
    canvas.toBlob((blob) => {
      if (blob) {
        resolve(blob);
      } else {
        reject(new Error('Could not encode PNG.'));
      }
    }, 'image/png');
  });
}

/** Interactive canvas view with zoom (wheel, buttons) and pan (drag). */
export class LatticeRenderer {
  private frame: LatticeFrame | null = null;
  private mode: ColorMode = 'type';
  private outlines = true;
  private hidden: ReadonlySet<number> = NONE_HIDDEN;
  private zoom = 1;
  private panX = 0;
  private panY = 0;
  private readonly buffer: HTMLCanvasElement;
  private bufferDirty = true;
  /** The buffer's pixels, reused while the frame size and scale stay the same. */
  private pixels: Uint8ClampedArray<ArrayBuffer> | undefined;
  private drag: { x: number; y: number; panX: number; panY: number } | null = null;
  private readonly resizeObserver: ResizeObserver;
  private readonly controller = new AbortController();

  constructor(private readonly canvas: HTMLCanvasElement) {
    this.buffer = document.createElement('canvas');
    const options = { signal: this.controller.signal };
    canvas.addEventListener('wheel', (e) => {
      e.preventDefault();
      const rect = canvas.getBoundingClientRect();
      this.zoomAt(e.deltaY < 0 ? 1.2 : 1 / 1.2, e.clientX - rect.left, e.clientY - rect.top);
    }, { passive: false, signal: this.controller.signal });
    canvas.addEventListener('pointerdown', (e) => {
      canvas.setPointerCapture(e.pointerId);
      this.drag = { x: e.clientX, y: e.clientY, panX: this.panX, panY: this.panY };
    }, options);
    canvas.addEventListener('pointermove', (e) => {
      if (!this.drag) {
        return;
      }
      this.panX = this.drag.panX + e.clientX - this.drag.x;
      this.panY = this.drag.panY + e.clientY - this.drag.y;
      this.draw();
    }, options);
    const endDrag = (): void => {
      this.drag = null;
    };
    canvas.addEventListener('pointerup', endDrag, options);
    canvas.addEventListener('pointercancel', endDrag, options);
    canvas.addEventListener('dblclick', () => {
      this.resetView();
    }, options);
    this.resizeObserver = new ResizeObserver(() => {
      this.draw();
    });
    this.resizeObserver.observe(canvas);
  }

  /** Detaches every listener (the canvas is about to leave the page). */
  dispose(): void {
    this.controller.abort();
    this.resizeObserver.disconnect();
  }

  /** Shows nothing until the next frame arrives (a new run is being built). */
  clear(): void {
    this.frame = null;
    this.bufferDirty = true;
    this.draw();
  }

  setFrame(frame: LatticeFrame): void {
    this.frame = frame;
    this.bufferDirty = true;
    this.draw();
  }

  currentFrame(): LatticeFrame | null {
    return this.frame;
  }

  setMode(mode: ColorMode): void {
    this.mode = mode;
    this.bufferDirty = true;
    this.draw();
  }

  setOutlines(on: boolean): void {
    this.outlines = on;
    this.bufferDirty = true;
    this.draw();
  }

  /** Cell types drawn as the medium. */
  setHiddenTypes(types: readonly number[]): void {
    this.hidden = new Set(types);
    this.bufferDirty = true;
    this.draw();
  }

  zoomAt(factor: number, cx?: number, cy?: number): void {
    const rect = this.canvas.getBoundingClientRect();
    const x = cx ?? rect.width / 2;
    const y = cy ?? rect.height / 2;
    const next = Math.min(40, Math.max(0.25, this.zoom * factor));
    const k = next / this.zoom;
    // Keep the point under the cursor fixed.
    this.panX = x - rect.width / 2 - (x - rect.width / 2 - this.panX) * k;
    this.panY = y - rect.height / 2 - (y - rect.height / 2 - this.panY) * k;
    this.zoom = next;
    this.draw();
  }

  resetView(): void {
    this.zoom = 1;
    this.panX = 0;
    this.panY = 0;
    this.draw();
  }

  /** Current frame rendered at 3 px per site, as a PNG blob (for export). */
  exportPng(): Promise<Blob> {
    if (!this.frame) {
      return Promise.reject(new Error('No frame to export yet.'));
    }
    return framePng(this.frame, this.mode, this.outlines);
  }

  colorMode(): ColorMode {
    return this.mode;
  }

  outlinesOn(): boolean {
    return this.outlines;
  }

  draw(): void {
    const ctx = this.canvas.getContext('2d');
    if (!ctx) {
      return;
    }
    const dpr = window.devicePixelRatio || 1;
    const cssW = this.canvas.clientWidth;
    const cssH = this.canvas.clientHeight;
    if (this.canvas.width !== Math.round(cssW * dpr) || this.canvas.height !== Math.round(cssH * dpr)) {
      this.canvas.width = Math.round(cssW * dpr);
      this.canvas.height = Math.round(cssH * dpr);
    }
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.clearRect(0, 0, this.canvas.width, this.canvas.height);
    if (!this.frame || cssW === 0 || cssH === 0) {
      return;
    }
    const { width, height } = this.frame;
    // Outlines need sub-site resolution; scale the buffer when zoomed in enough.
    const fit = Math.min(cssW / width, cssH / height) * 0.96;
    const pxPerSite = fit * this.zoom * dpr;
    const scale = bufferScale(width, height, pxPerSite, this.outlines);
    if (this.bufferDirty || this.buffer.width !== width * scale || this.buffer.height !== height * scale) {
      const image = rasterize(this.frame, this.mode, this.outlines, scale, this.hidden, this.pixels);
      this.pixels = image.data;
      if (this.buffer.width !== image.width || this.buffer.height !== image.height) {
        this.buffer.width = image.width;
        this.buffer.height = image.height;
      }
      this.buffer.getContext('2d')!.putImageData(image, 0, 0);
      this.bufferDirty = false;
    }
    ctx.imageSmoothingEnabled = false;
    const drawW = width * fit * this.zoom * dpr;
    const drawH = height * fit * this.zoom * dpr;
    const x = (cssW * dpr - drawW) / 2 + this.panX * dpr;
    const y = (cssH * dpr - drawH) / 2 + this.panY * dpr;
    ctx.drawImage(this.buffer, x, y, drawW, drawH);
  }
}
