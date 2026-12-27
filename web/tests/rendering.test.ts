// @vitest-environment jsdom
import { beforeAll, describe, expect, it } from 'vitest';
import { cellColor, legend, typeColor } from '../src/helpers/palette.helper';
import { MAX_BUFFER_PIXELS, bufferScale, rasterize } from '../src/renderers/lattice.renderer';

beforeAll(() => {
  // jsdom lacks ImageData; a minimal stand-in is enough for pixel assertions.
  if (!('ImageData' in globalThis)) {
    class ImageDataShim {
      constructor(public data: Uint8ClampedArray, public width: number, public height: number) {}
    }
    (globalThis as unknown as { ImageData: unknown }).ImageData = ImageDataShim;
  }
});

const frame = {
  // 3×2 lattice: medium, dark cell 1, light cell 2 / medium, dark cell 1, dark cell 3
  lattice: new Uint32Array([0, 1, 2, 0, 1, 3]),
  cellTypes: new Uint8Array([0, 1, 2, 1]),
  width: 3,
  height: 2,
};

function pixel(img: ImageData, x: number, y: number): number[] {
  const i = (y * img.width + x) * 4;
  return Array.from(img.data.slice(i, i + 3));
}

describe('bufferScale', () => {
  it('scales up for outlines when zoomed in, up to 6 px per site', () => {
    expect(bufferScale(200, 200, 1, true)).toBe(1);
    expect(bufferScale(200, 200, 8, true)).toBe(4);
    expect(bufferScale(200, 200, 40, true)).toBe(6);
    expect(bufferScale(200, 200, 40, false)).toBe(1);
  });

  it('keeps the buffer of a large lattice within the pixel cap', () => {
    const scale = bufferScale(1000, 1000, 40, true);
    expect(scale).toBe(2);
    expect(1000 * scale * 1000 * scale).toBeLessThanOrEqual(MAX_BUFFER_PIXELS);
    expect(bufferScale(4000, 4000, 40, true)).toBe(1);
  });
});

describe('rasterize', () => {
  it('reuses pixels of the right size and allocates new ones otherwise', () => {
    const first = rasterize(frame, 'grayscale', true, 2);
    const again = rasterize(frame, 'cell', true, 2, undefined, first.data);
    expect(again.data).toBe(first.data);
    expect(pixel(again, 0, 0)).toEqual(pixel(rasterize(frame, 'cell', true, 2), 0, 0));
    expect(rasterize(frame, 'cell', true, 3, undefined, first.data).data).not.toBe(first.data);
  });

  it('colours each site by its actual cell type', () => {
    const img = rasterize(frame, 'grayscale', false, 1);
    expect([img.width, img.height]).toEqual([3, 2]);
    expect(pixel(img, 0, 0)).toEqual([...typeColor('grayscale', 0)]);
    expect(pixel(img, 1, 0)).toEqual([...typeColor('grayscale', 1)]);
    expect(pixel(img, 2, 0)).toEqual([...typeColor('grayscale', 2)]);
    expect(pixel(img, 2, 1)).toEqual([...typeColor('grayscale', 1)]);
  });

  it('draws outlines only between different cells', () => {
    const img = rasterize(frame, 'grayscale', true, 3);
    // Right edge of the dark cell's block at (1,0) borders light cell 2 → outline.
    expect(pixel(img, 5, 1)).not.toEqual([...typeColor('grayscale', 1)]);
    // Bottom edge of (1,0) borders the same cell 1 at (1,1) → no outline.
    expect(pixel(img, 4, 2)).toEqual([...typeColor('grayscale', 1)]);
    // Two distinct dark cells (1 and 3) are separated by an outline.
    expect(pixel(img, 5, 4)).not.toEqual([...typeColor('grayscale', 1)]);
  });

  it('gives distinct colours to distinct cells in individual mode', () => {
    const img = rasterize(frame, 'cell', false, 1);
    expect(pixel(img, 1, 1)).not.toEqual(pixel(img, 2, 1));
    expect(cellColor(5, 1)).toEqual(cellColor(5, 1));
    expect(cellColor(0, 0)).toEqual([...typeColor('type', 0)]);
  });

  it('provides a legend for each mode', () => {
    for (const mode of ['type', 'cell', 'grayscale'] as const) {
      expect(legend(mode)).toHaveLength(3);
    }
  });
});

describe('hidden cell types', () => {
  it('draws hidden types as the medium, without outlines', () => {
    const image = rasterize(frame, 'grayscale', true, 2, new Set([1]));
    const shown = rasterize({ ...frame, lattice: new Uint32Array([0, 0, 2, 0, 0, 0]), cellTypes: new Uint8Array([0, 1, 2, 1]) }, 'grayscale', true, 2);
    expect(Array.from(image.data)).toEqual(Array.from(shown.data));
  });
});
