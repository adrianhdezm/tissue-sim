import { describe, expect, it } from 'vitest';

import { MAX_SITES_WEB, applyTexts, field, fieldTexts } from '../src/helpers/field.helper';
import { SimulationRunner } from '../src/simulation/runner';
import { initialState, reducer } from '../src/state/app-state';
import { legend } from '../src/helpers/palette.helper';
import { buildFaces } from '../src/renderers/volume.renderer';
import { Harness, makeFactory, project, settings } from './fakes';

function project3d() {
  const p = project(5);
  p.simulation.depth = 2;
  return p;
}

describe('3D runs in the worker', () => {
  function setup() {
    const h = new Harness();
    const runner = new SimulationRunner(makeFactory(), h.post, h.clock, h.schedule);
    runner.handle({ type: 'LOAD', project: project3d(), settings: settings() });
    h.run();
    return { h, runner };
  }

  it('sends the xy slice as the frame and the xz and yz slices beside it', () => {
    const { h } = setup();
    const ready = h.of('READY')[0]!;
    expect(ready.depth).toBe(2);
    expect(ready.typeNames).toEqual(['condensing', 'non_condensing']);
    const frame = h.of('FRAME').at(-1)!;
    // Slices start in the middle: x = 1, y = 1, z = 1.
    expect(frame.volume?.position).toEqual({ x: 1, y: 1, z: 1 });
    expect([frame.width, frame.height]).toEqual([3, 2]);
    expect(Array.from(frame.lattice)).toEqual([2, 3, 0, 1, 2, 3]);
    expect(Array.from(frame.volume!.xz)).toEqual([3, 0, 1, 1, 2, 3]);
    expect(Array.from(frame.volume!.yz)).toEqual([1, 0, 3, 2]);
    // Records are xy slices too.
    expect(h.of('RECORD')[0]!.lattice).toHaveLength(6);
  });

  it('moves the slices on request (clamped) and sends the whole lattice on request', () => {
    const { h, runner } = setup();
    h.clear();
    runner.handle({ type: 'SET_SLICE', position: { x: 9, y: -3, z: 0 } });
    const frame = h.of('FRAME').at(-1)!;
    expect(frame.volume?.position).toEqual({ x: 2, y: 0, z: 0 });
    expect(Array.from(frame.lattice)).toEqual([0, 1, 2, 3, 0, 1]);
    runner.handle({ type: 'REQUEST_VOLUME', requestId: 7 });
    const volume = h.of('VOLUME')[0]!;
    expect(volume.requestId).toBe(7);
    expect([volume.width, volume.height, volume.depth]).toEqual([3, 2, 2]);
    expect(volume.lattice).toHaveLength(12);
    runner.handle({ type: 'REQUEST_SNAPSHOT', requestId: 8, annealed: false });
    expect(h.of('SNAPSHOT')[0]).toMatchObject({ depth: 2, sliceZ: 0 });
  });

  it('leaves 2D frames, records and snapshots as they were', () => {
    const h = new Harness();
    const runner = new SimulationRunner(makeFactory(), h.post, h.clock, h.schedule);
    runner.handle({ type: 'LOAD', project: project(5), settings: settings() });
    h.run();
    runner.handle({ type: 'SET_SLICE', position: { x: 0, y: 0, z: 0 } });
    runner.handle({ type: 'REQUEST_SNAPSHOT', requestId: 1, annealed: false });
    expect(h.of('FRAME').every((f) => f.volume === undefined)).toBe(true);
    expect(h.of('READY')[0]!.depth).toBe(1);
    expect(h.of('SNAPSHOT')[0]!.depth).toBeUndefined();
    expect(h.of('SNAPSHOT')[0]!.lattice).toHaveLength(4);
  });
});

describe('3D state and editor', () => {
  it('keeps the slices when the same shape is reported again', () => {
    let s = reducer(initialState({ projects: [], activeId: null }), { type: 'lattice/ready', width: 10, height: 8, depth: 6, typeNames: ['a'] });
    expect(s.lattice.slice).toEqual({ x: 5, y: 4, z: 3 });
    s = reducer(s, { type: 'lattice/slice', slice: { x: 1, y: 2, z: 0 } });
    s = reducer(s, { type: 'lattice/ready', width: 10, height: 8, depth: 6, typeNames: ['a', 'b'] });
    expect(s.lattice.slice).toEqual({ x: 1, y: 2, z: 0 });
    expect(s.lattice.typeNames).toEqual(['a', 'b']);
    s = reducer(s, { type: 'run/load', projectId: null });
    expect(s.lattice.depth).toBe(1);
  });

  it('edits depth and per-axis boundaries the way the engine writes them', () => {
    const base = project();
    expect(fieldTexts(base)).toMatchObject({ depth: '1', boundary: 'periodic', 'boundary-z': 'periodic', 'neighbor-order': 'auto' });
    // A 2D project stays exactly as it was.
    const same = applyTexts(base, fieldTexts(base));
    expect(same.ok && same.project).toEqual(base);
    // 2D: z follows x and y.
    const flat = applyTexts(base, { boundary: 'non_periodic', 'boundary-z': 'periodic' });
    expect(flat.ok && flat.project.simulation.boundary_condition).toBe('non_periodic');
    const deep = applyTexts(base, { depth: '10', boundary: 'non_periodic', 'boundary-z': 'periodic', 'neighbor-order': '3', 'proposal-order': '1' });
    expect(deep.ok && deep.project.simulation).toMatchObject({
      depth: 10,
      boundary_condition: { x: 'non_periodic', y: 'non_periodic', z: 'periodic' },
      neighbor_order: 3,
      proposal_neighbor_order: 1,
    });
    expect(field('depth').max).toBeGreaterThan(128);
  });

  it('refuses 3D lattices above the browser limit, but not large 2D ones', () => {
    const base = project();
    const big = applyTexts(base, { width: '200', height: '200', depth: '200' });
    expect(big.ok).toBe(false);
    expect(!big.ok && big.errors.depth).toContain('192³');
    expect(200 * 200 * 200).toBeGreaterThan(MAX_SITES_WEB);
    expect(applyTexts(base, { width: '2048', height: '2048' }).ok).toBe(true);
  });

  it('names declared cell types in the legend', () => {
    expect(legend('type').map((e) => e.label)).toEqual(['Medium', 'Dark cells', 'Light cells']);
    expect(legend('type', ['condensing', 'non_condensing']).map((e) => e.label)).toEqual(['Medium', 'Condensing', 'Non condensing']);
  });
});

describe('3D view faces', () => {
  const frame = (lattice: number[], w: number, h: number, d: number, cellTypes = [0, 1, 2, 1]) => ({
    lattice: Uint32Array.from(lattice),
    cellTypes: Uint8Array.from(cellTypes),
    width: w,
    height: h,
    depth: d,
  });

  it('draws every face of a lone voxel, outlined on all sides', () => {
    const { data, count } = buildFaces(frame([1], 1, 1, 1), 'type', new Set());
    expect(count).toBe(6);
    for (let f = 0; f < 6; f++) {
      expect(data[f * 12 + 6]).toBe(f);
      expect(data[f * 12 + 7]).toBe(15);
    }
  });

  it('skips faces between visible voxels and outlines only cell borders', () => {
    // One cell of two voxels along x: 10 faces, no outline across its middle.
    const same = buildFaces(frame([1, 1], 2, 1, 1), 'type', new Set());
    expect(same.count).toBe(10);
    // Two cells side by side: the shared face is still hidden, the border is outlined.
    const two = buildFaces(frame([1, 2], 2, 1, 1), 'type', new Set());
    expect(two.count).toBe(10);
    // The +y face of voxel 0 (face 2) has u = +x: its u = 1 edge (bit 2) is a cell border.
    const faces = Array.from({ length: two.count }, (_, i) => two.data.subarray(i * 12, (i + 1) * 12));
    const top0 = faces.find((f) => f[0] === 0 && f[6] === 2)!;
    expect(top0[7]! & 2).toBe(2);
    const topSame = Array.from({ length: same.count }, (_, i) => same.data.subarray(i * 12, (i + 1) * 12)).find((f) => f[0] === 0 && f[6] === 2)!;
    expect(topSame[7]! & 2).toBe(0);
  });

  it('treats hidden types as the medium', () => {
    expect(buildFaces(frame([1, 2], 2, 1, 1), 'type', new Set([2])).count).toBe(6);
    expect(buildFaces(frame([1, 2], 2, 1, 1), 'type', new Set([1, 2])).count).toBe(0);
  });
});
