import { describe, expect, it } from 'vitest';
import { crc32, createZip } from '../src/lib/zip';
import { slug } from '../src/helpers/export.helper';
import { Recording, compactLattice } from '../src/services/recording';
import { formatMcs, videoScale } from '../src/renderers/video.renderer';
import type { RecordPayload } from '../src/models/simulation.model';

function record(mcs: number, ids = 3): RecordPayload {
  return { mcs, lattice: new Uint32Array([0, 1, 2, 2]), cellTypes: new Uint8Array(ids), width: 2, height: 2 };
}

describe('Recording', () => {
  it('stores frames in time order with 16-bit ids when they fit', () => {
    const r = new Recording();
    r.add(record(0));
    r.add(record(1));
    r.add(record(1)); // duplicate time is ignored
    expect(r.frames.map((f) => f.mcs)).toEqual([0, 1]);
    expect(r.frames[0]!.lattice).toBeInstanceOf(Uint16Array);
    expect(compactLattice(new Uint32Array([70000]), 70001)).toBeInstanceOf(Uint32Array);
  });

  it('thins to every other frame and doubles the interval when full', () => {
    const intervals: number[] = [];
    const r = new Recording({ maxFrames: 5, onIntervalChange: (i) => intervals.push(i) });
    for (let t = 0; t <= 5; t++) {
      r.add(record(t));
    }
    expect(r.frames.map((f) => f.mcs)).toEqual([0, 2, 4, 5]);
    expect(r.interval).toBe(2);
    for (const t of [6, 8, 10]) {
      r.add(record(t));
    }
    expect(r.frames.map((f) => f.mcs)).toEqual([0, 4, 8, 10]);
    expect(intervals).toEqual([2, 4]);
    r.clear();
    expect(r.length).toBe(0);
    expect(intervals).toEqual([2, 4, 1]);
  });

  it('respects a memory budget', () => {
    const r = new Recording({ maxFrames: 1000, budgetBytes: 300 });
    for (let t = 0; t < 20; t++) {
      r.add(record(t));
    }
    expect(r.byteLength).toBeLessThanOrEqual(300);
    expect(r.frames.at(-1)!.mcs).toBe(19);
  });

  it('finds the frame at or before a time', () => {
    const r = new Recording();
    for (const t of [0, 5, 10]) {
      r.add(record(t));
    }
    expect([r.indexAt(-1), r.indexAt(0), r.indexAt(7), r.indexAt(10), r.indexAt(99)]).toEqual([0, 0, 1, 2, 2]);
  });
});

describe('video helpers', () => {
  it('scales the lattice to roughly the target size', () => {
    expect(videoScale(120, 120, 720)).toBe(6);
    expect(videoScale(300, 200, 720)).toBe(2);
    expect(videoScale(2000, 2000, 720)).toBe(1);
    expect(formatMcs(12000)).toBe('12,000');
    expect(formatMcs(1.5)).toBe('1.50');
  });
});

describe('file helpers', () => {
  it('slugs project names like the Rust engine', () => {
    expect(slug('  Cell Sorting (T = 4) ')).toBe('cell-sorting-t-4');
    expect(slug('???')).toBe('project');
  });

  it('computes CRC-32 and writes a readable ZIP', () => {
    expect(crc32(new TextEncoder().encode('123456789'))).toBe(0xcbf43926);
    const zip = createZip([
      { name: 'run/project.yaml', data: 'name: x\n' },
      { name: 'run/data.bin', data: new Uint8Array([1, 2, 3]) },
    ]);
    const view = new DataView(zip.buffer);
    expect(view.getUint32(0, true)).toBe(0x04034b50);
    const end = zip.length - 22;
    expect(view.getUint32(end, true)).toBe(0x06054b50);
    expect(view.getUint16(end + 10, true)).toBe(2);
    const centralOffset = view.getUint32(end + 16, true);
    expect(view.getUint32(centralOffset, true)).toBe(0x02014b50);
    const text = new TextDecoder().decode(zip);
    expect(text).toContain('run/project.yaml');
    expect(text).toContain('name: x');
  });
});
