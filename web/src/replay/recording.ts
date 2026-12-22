/**
 * Lattice states recorded during a run, for replay and video export.
 *
 * The worker sends a state every `interval` MCS. To keep memory bounded on long runs the
 * recording thins itself: when it holds more than `maxFrames` states (or more bytes than
 * `budgetBytes`), it keeps every other state and doubles the interval, so the frames stay
 * evenly spaced in time over the whole run. Cell ids are stored as 16-bit integers when they
 * fit.
 */

import type { RecordPayload } from '@/simulation/protocol';

export interface RecordedFrame {
  mcs: number;
  lattice: Uint16Array | Uint32Array;
  cellTypes: Uint8Array;
  width: number;
  height: number;
}

export interface RecordingOptions {
  maxFrames?: number;
  budgetBytes?: number;
  /** Called when the recording interval changes (the worker must be told). */
  onIntervalChange?: (intervalMcs: number) => void;
}

export const DEFAULT_MAX_FRAMES = 1500;
export const DEFAULT_BUDGET_BYTES = 192 * 1024 * 1024;

/** Copies ids into the narrowest array that holds them. */
export function compactLattice(lattice: Uint32Array, cellCount: number): Uint16Array | Uint32Array {
  if (cellCount > 0xffff) {
    return lattice;
  }
  return Uint16Array.from(lattice);
}

export class Recording {
  private items: RecordedFrame[] = [];
  private bytes = 0;
  private intervalMcs = 1;
  private readonly maxFrames: number;
  private readonly budgetBytes: number;

  constructor(private readonly options: RecordingOptions = {}) {
    this.maxFrames = Math.max(4, options.maxFrames ?? DEFAULT_MAX_FRAMES);
    this.budgetBytes = options.budgetBytes ?? DEFAULT_BUDGET_BYTES;
  }

  get frames(): readonly RecordedFrame[] {
    return this.items;
  }

  get length(): number {
    return this.items.length;
  }

  get interval(): number {
    return this.intervalMcs;
  }

  get byteLength(): number {
    return this.bytes;
  }

  /** Forgets every frame and returns to recording every MCS. */
  clear(): void {
    this.items = [];
    this.bytes = 0;
    if (this.intervalMcs !== 1) {
      this.intervalMcs = 1;
      this.options.onIntervalChange?.(1);
    }
  }

  add(record: RecordPayload): void {
    const last = this.items[this.items.length - 1];
    if (last && record.mcs <= last.mcs) {
      return;
    }
    const frame: RecordedFrame = {
      mcs: record.mcs,
      lattice: compactLattice(record.lattice, record.cellTypes.length),
      cellTypes: record.cellTypes,
      width: record.width,
      height: record.height,
    };
    this.items.push(frame);
    this.bytes += frameBytes(frame);
    while (this.items.length > 2 && (this.items.length > this.maxFrames || this.bytes > this.budgetBytes)) {
      this.thin();
    }
  }

  /** Index of the last frame at or before `mcs` (0 if `mcs` precedes every frame). */
  indexAt(mcs: number): number {
    let lo = 0;
    let hi = this.items.length - 1;
    if (hi < 0) {
      return 0;
    }
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (this.items[mid]!.mcs <= mcs) {
        lo = mid;
      } else {
        hi = mid - 1;
      }
    }
    return lo;
  }

  private thin(): void {
    const next = this.intervalMcs * 2;
    // Keep the frames on the coarser grid, and always the most recent state.
    const lastIndex = this.items.length - 1;
    const kept = this.items.filter((f, i) => f.mcs % next === 0 || i === lastIndex);
    this.items = kept;
    this.bytes = kept.reduce((sum, f) => sum + frameBytes(f), 0);
    this.intervalMcs = next;
    this.options.onIntervalChange?.(next);
  }
}

function frameBytes(frame: RecordedFrame): number {
  return frame.lattice.byteLength + frame.cellTypes.byteLength + 64;
}
