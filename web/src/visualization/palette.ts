/** Colour schemes for lattice rendering. Presentation only — no simulation logic. */

export type ColorMode = 'type' | 'cell' | 'grayscale';
export type Rgb = readonly [number, number, number];

/** Cell-type colouring on the dark theme: dark (cohesive) cells blue, light cells amber. */
const TYPE_COLORS: readonly Rgb[] = [
  [24, 24, 27], // medium
  [59, 130, 246], // dark
  [245, 158, 11], // light
];

/** Grayscale: dark cells black, light cells grey, medium white (print-friendly). */
const GRAYSCALE_COLORS: readonly Rgb[] = [
  [255, 255, 255], // medium: white
  [24, 24, 24], // dark: black
  [208, 208, 208], // light: light grey
];

export const OUTLINE: Rgb = [10, 10, 10];
export const OUTLINE_GRAYSCALE: Rgb = [112, 112, 112];

/** Human-readable legend entries for a colour mode. */
export function legend(mode: ColorMode): { label: string; color: Rgb }[] {
  const colors = mode === 'grayscale' ? GRAYSCALE_COLORS : TYPE_COLORS;
  if (mode === 'cell') {
    return [
      { label: 'Medium', color: TYPE_COLORS[0]! },
      { label: 'Dark cells (cool hues)', color: cellColor(7, 1) },
      { label: 'Light cells (warm hues)', color: cellColor(7, 2) },
    ];
  }
  return [
    { label: 'Medium', color: colors[0]! },
    { label: 'Dark cells', color: colors[1]! },
    { label: 'Light cells', color: colors[2]! },
  ];
}

/** Colour of a cell type code (0 medium, 1 dark, 2 light) in `type` or `grayscale` mode. */
export function typeColor(mode: ColorMode, typeCode: number): Rgb {
  const table = mode === 'grayscale' ? GRAYSCALE_COLORS : TYPE_COLORS;
  return table[typeCode] ?? table[0]!;
}

function hash32(x: number): number {
  let h = Math.imul(x ^ 0x9e3779b9, 0x85ebca6b);
  h ^= h >>> 13;
  h = Math.imul(h, 0xc2b2ae35);
  h ^= h >>> 16;
  return h >>> 0;
}

function hslToRgb(h: number, s: number, l: number): Rgb {
  const a = s * Math.min(l, 1 - l);
  const f = (n: number): number => {
    const k = (n + h / 30) % 12;
    return Math.round(255 * (l - a * Math.max(-1, Math.min(k - 3, 9 - k, 1))));
  };
  return [f(0), f(8), f(4)];
}

/**
 * Distinct colour per cell id, keeping the type readable: dark cells take cool hues
 * (180–300°), light cells warm hues (0–80°); the medium keeps its type colour.
 */
export function cellColor(id: number, typeCode: number): Rgb {
  if (id === 0 || typeCode === 0) return TYPE_COLORS[0]!;
  const h = hash32(id);
  const t = (h & 0xffff) / 0xffff;
  const lightness = 0.42 + 0.16 * (((h >>> 16) & 0xff) / 0xff);
  const hue = typeCode === 1 ? 190 + 110 * t : 5 + 70 * t;
  return hslToRgb(hue, 0.62, typeCode === 1 ? lightness - 0.08 : lightness + 0.08);
}
