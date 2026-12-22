/** Colour schemes for lattice rendering. Presentation only — no simulation logic. */

export type ColorMode = 'type' | 'cell' | 'grayscale' | FieldMode;
/** Colour by a morphogenesis field (only for projects that have it). */
export type FieldMode = 'activator' | 'sam';

export const FIELD_MODES: readonly FieldMode[] = ['activator', 'sam'];

export function isFieldMode(mode: ColorMode): mode is FieldMode {
  return (FIELD_MODES as readonly string[]).includes(mode);
}

/** Sequential ramp for field values (low → high), readable on the dark theme. */
const FIELD_RAMP: readonly Rgb[] = [
  [24, 24, 27],
  [30, 64, 120],
  [20, 150, 160],
  [130, 200, 90],
  [250, 220, 60],
];

/** Colour of a field value already normalised to [0, 1]. */
export function fieldColor(t: number): Rgb {
  const x = Math.min(1, Math.max(0, Number.isFinite(t) ? t : 0)) * (FIELD_RAMP.length - 1);
  const i = Math.min(FIELD_RAMP.length - 2, Math.floor(x));
  const f = x - i;
  const a = FIELD_RAMP[i]!;
  const b = FIELD_RAMP[i + 1]!;
  return [
    Math.round(a[0] + (b[0] - a[0]) * f),
    Math.round(a[1] + (b[1] - a[1]) * f),
    Math.round(a[2] + (b[2] - a[2]) * f),
  ];
}
export type Rgb = readonly [number, number, number];

/** Cell-type colouring on the dark theme: dark (cohesive) cells blue, light cells amber. */
const TYPE_COLORS: readonly Rgb[] = [
  [24, 24, 27], // medium
  [59, 130, 246], // dark
  [245, 158, 11], // light
  // Further named types (projects may declare up to 15).
  [16, 185, 129],
  [236, 72, 153],
  [168, 85, 247],
  [239, 68, 68],
  [132, 204, 22],
  [6, 182, 212],
  [234, 179, 8],
  [99, 102, 241],
  [244, 114, 182],
  [20, 184, 166],
  [249, 115, 22],
  [163, 163, 163],
  [120, 113, 108],
];

/** Grayscale: dark cells black, light cells grey, medium white (print-friendly). */
const GRAYSCALE_COLORS: readonly Rgb[] = [
  [255, 255, 255], // medium: white
  [24, 24, 24], // dark: black
  [208, 208, 208], // light: light grey
  // Further named types: greys between the two.
  [96, 96, 96],
  [160, 160, 160],
  [64, 64, 64],
  [128, 128, 128],
  [184, 184, 184],
  [48, 48, 48],
  [112, 112, 112],
  [144, 144, 144],
  [80, 80, 80],
  [176, 176, 176],
  [56, 56, 56],
  [196, 196, 196],
  [104, 104, 104],
];

export const OUTLINE: Rgb = [10, 10, 10];
export const OUTLINE_GRAYSCALE: Rgb = [112, 112, 112];

/** Human-readable legend entries for a colour mode. */
/** Whether `names` are the default cell types (dark, light). */
export function isDefaultTypes(names: readonly string[]): boolean {
  return names.length === 2 && names[0] === 'dark' && names[1] === 'light';
}

/** `non_condensing` → `Non condensing`. */
export function typeLabel(name: string): string {
  const text = name.replace(/_/g, ' ');
  return text.charAt(0).toUpperCase() + text.slice(1);
}

export function legend(mode: ColorMode, typeNames: readonly string[] = ['dark', 'light']): { label: string; color: Rgb }[] {
  const colors = mode === 'grayscale' ? GRAYSCALE_COLORS : TYPE_COLORS;
  if (isFieldMode(mode)) {
    const name = mode === 'sam' ? 'SAM' : 'Activator';
    return [
      { label: `${name}: low`, color: fieldColor(0) },
      { label: 'mid', color: fieldColor(0.5) },
      { label: 'high (scaled per frame)', color: fieldColor(1) },
    ];
  }
  if (mode === 'cell') {
    return [
      { label: 'Medium', color: TYPE_COLORS[0]! },
      { label: 'Dark cells (cool hues)', color: cellColor(7, 1) },
      { label: 'Light cells (warm hues)', color: cellColor(7, 2) },
    ];
  }
  if (!isDefaultTypes(typeNames)) {
    return [{ label: 'Medium', color: colors[0]! }, ...typeNames.map((name, k) => ({ label: typeLabel(name), color: typeColor(mode, k + 1) }))];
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
  if (id === 0 || typeCode === 0) {
    return TYPE_COLORS[0]!;
  }
  const h = hash32(id);
  const t = (h & 0xffff) / 0xffff;
  const lightness = 0.42 + 0.16 * (((h >>> 16) & 0xff) / 0xff);
  const hue = typeCode === 1 ? 190 + 110 * t : 5 + 70 * t;
  return hslToRgb(hue, 0.62, typeCode === 1 ? lightness - 0.08 : lightness + 0.08);
}
