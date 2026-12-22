/**
 * Project fields, as shown in the New project form and the Configuration dialog.
 *
 * Every field declares its scope:
 *  - `meta`: describes the project (name, description, reference); editable at any time;
 *  - `model`: defines the simulation; fixed once the project exists (change it with Adapt).
 * Physics validation is authoritative in Rust; this module only checks field syntax/ranges.
 */

import type { BoundaryCondition, Project, SimulationConfig } from '@/simulation/protocol';

/** Largest 3D lattice the browser runs (the engine refuses larger ones too). */
export const MAX_SITES_WEB = 192 ** 3;
/** Above this, 3D lattices run slowly in the browser and use hundreds of MB. */
export const LARGE_SITES_WEB = 128 ** 3;

/** Boundary conditions of a configuration along (x and y, z). */
function boundaries(sim: SimulationConfig): { xy: BoundaryCondition; z: BoundaryCondition } {
  const bc = sim.boundary_condition;
  return typeof bc === 'string' ? { xy: bc, z: bc } : { xy: bc.x, z: bc.z };
}

/**
 * Stores boundary conditions as the engine writes them: one value when every axis
 * agrees, else a map. A 2D lattice has no z axis, so its z follows x and y.
 */
function setBoundaries(sim: SimulationConfig, xy: BoundaryCondition, z: BoundaryCondition): void {
  const zz = (sim.depth ?? 1) > 1 ? z : xy;
  sim.boundary_condition = zz === xy ? xy : { x: xy, y: xy, z: zz };
}

const ORDER_OPTIONS = [
  { value: '1', label: '1st (4 in 2D, 6 in 3D)' },
  { value: '2', label: '2nd (8 in 2D, 18 in 3D)' },
  { value: '3', label: '3rd (12 in 2D, 26 in 3D)' },
  { value: '4', label: '4th (20 in 2D, 32 in 3D)' },
  { value: '5', label: '5th (3D only, 56)' },
];

export type Value = number | string | number[];
export type Scope = 'meta' | 'model';
/** Tabs of the New project form. */
export type FieldGroup = 'project' | 'lattice' | 'cells' | 'physics' | 'protocol';

export interface FieldSpec {
  id: string;
  label: string;
  group: FieldGroup;
  kind: 'int' | 'float' | 'select' | 'text' | 'textarea' | 'list';
  scope: Scope;
  min?: number;
  max?: number;
  step?: number;
  maxLength?: number;
  optional?: boolean;
  unit?: string;
  options?: { value: string; label: string }[];
  help: string;
  get(project: Project): Value;
  set(project: Project, value: Value): void;
}

export const GROUPS: readonly { id: Exclude<FieldGroup, 'project'>; label: string }[] = [
  { id: 'lattice', label: 'Lattice' },
  { id: 'cells', label: 'Cells' },
  { id: 'physics', label: 'Physics' },
  { id: 'protocol', label: 'Protocol' },
];

/** Id of the adhesion field of matrix entry (row, col): `j-12`, or `j-1-12` past 9. */
function adhesionId(row: number, col: number): string {
  return row < 10 && col < 10 ? `j-${row}${col}` : `j-${row}-${col}`;
}

const J = (row: number, col: number, label: string): FieldSpec => ({
  id: adhesionId(row, col),
  label,
  group: 'physics',
  kind: 'float',
  scope: 'model',
  min: -1000,
  max: 1000,
  step: 0.5,
  help: 'Energy per bond; lower means stronger adhesion.',
  get: (p) => p.simulation.adhesion_matrix[row]![col]!,
  set: (p, v) => {
    const m = p.simulation.adhesion_matrix;
    m[row]![col] = v as number;
    m[col]![row] = v as number;
  },
});

export const FIELDS: readonly FieldSpec[] = [
  {
    id: 'name', label: 'Name', group: 'project', kind: 'text', scope: 'meta', maxLength: 200,
    help: 'Used for the file names of exports and videos.',
    get: (p) => p.name, set: (p, v) => { p.name = v as string; },
  },
  {
    id: 'description', label: 'Description', group: 'project', kind: 'textarea', scope: 'meta', optional: true,
    help: 'What this project simulates.',
    get: (p) => p.description ?? '',
    set: (p, v) => {
      if (v === '') {
        delete p.description;
      } else {
        p.description = v as string;
      }
    },
  },
  {
    id: 'reference', label: 'Reference', group: 'project', kind: 'text', scope: 'meta', optional: true,
    help: 'Citation of the work the parameters come from.',
    get: (p) => p.reference ?? '',
    set: (p, v) => {
      if (v === '') {
        delete p.reference;
      } else {
        p.reference = v as string;
      }
    },
  },
  {
    id: 'width', label: 'Width', group: 'lattice', kind: 'int', scope: 'model', unit: 'sites',
    min: 3, max: 2048, step: 1, help: 'Sites per row.',
    get: (p) => p.simulation.width, set: (p, v) => { p.simulation.width = v as number; },
  },
  {
    id: 'height', label: 'Height', group: 'lattice', kind: 'int', scope: 'model', unit: 'sites',
    min: 3, max: 2048, step: 1, help: 'Sites per column.',
    get: (p) => p.simulation.height, set: (p, v) => { p.simulation.height = v as number; },
  },
  {
    id: 'depth', label: 'Depth', group: 'lattice', kind: 'int', scope: 'model', unit: 'sites',
    min: 1, max: 2048, step: 1, help: 'Layers: 1 is a 2D lattice, more makes it 3D (at most 192³ sites in the browser).',
    get: (p) => p.simulation.depth ?? 1,
    set: (p, v) => {
      const { xy, z } = boundaries(p.simulation);
      if (v === 1) {
        delete p.simulation.depth;
      } else {
        p.simulation.depth = v as number;
      }
      setBoundaries(p.simulation, xy, z);
    },
  },
  {
    id: 'boundary', label: 'Boundary', group: 'lattice', kind: 'select', scope: 'model',
    options: [{ value: 'periodic', label: 'Periodic' }, { value: 'non_periodic', label: 'Non-periodic' }],
    help: 'Edge treatment of the lattice (along x and y in 3D).',
    get: (p) => boundaries(p.simulation).xy,
    set: (p, v) => { setBoundaries(p.simulation, v as BoundaryCondition, boundaries(p.simulation).z); },
  },
  {
    id: 'boundary-z', label: 'Boundary along z', group: 'lattice', kind: 'select', scope: 'model',
    options: [{ value: 'periodic', label: 'Periodic' }, { value: 'non_periodic', label: 'Non-periodic' }],
    help: 'Edge treatment between the first and last layer (3D only).',
    get: (p) => boundaries(p.simulation).z,
    set: (p, v) => { setBoundaries(p.simulation, boundaries(p.simulation).xy, v as BoundaryCondition); },
  },
  {
    id: 'neighborhood', label: 'Neighbourhood', group: 'lattice', kind: 'select', scope: 'model',
    options: [{ value: 'moore', label: 'Moore (8 in 2D, 18 in 3D)' }, { value: 'von_neumann', label: 'von Neumann (4 in 2D, 6 in 3D)' }],
    help: 'Neighbours used for bonds and copy proposals.',
    get: (p) => p.simulation.neighborhood,
    set: (p, v) => { p.simulation.neighborhood = v as 'moore' | 'von_neumann'; },
  },
  {
    id: 'neighbor-order', label: 'Bond neighbour order', group: 'lattice', kind: 'select', scope: 'model',
    options: [{ value: 'auto', label: 'From the neighbourhood' }, ...ORDER_OPTIONS],
    help: 'Overrides the neighbourhood; higher orders make surfaces more isotropic.',
    get: (p) => String(p.simulation.neighbor_order ?? 'auto'),
    set: (p, v) => {
      if (v === 'auto') {
        delete p.simulation.neighbor_order;
      } else {
        p.simulation.neighbor_order = Number(v);
      }
    },
  },
  {
    id: 'proposal-order', label: 'Proposal neighbour order', group: 'lattice', kind: 'select', scope: 'model',
    options: [{ value: 'auto', label: 'Same as the bonds' }, ...ORDER_OPTIONS],
    help: 'Neighbours a copy may come from (at most the bond order).',
    get: (p) => String(p.simulation.proposal_neighbor_order ?? 'auto'),
    set: (p, v) => {
      if (v === 'auto') {
        delete p.simulation.proposal_neighbor_order;
      } else {
        p.simulation.proposal_neighbor_order = Number(v);
      }
    },
  },
  {
    id: 'cells', label: 'Number of cells', group: 'cells', kind: 'int', scope: 'model',
    min: 1, max: 100000, step: 1, help: 'In the initial square aggregate.',
    get: (p) => p.simulation.initialization.cell_count, set: (p, v) => { p.simulation.initialization.cell_count = v as number; },
  },
  {
    id: 'dark-fraction', label: 'Dark-cell fraction', group: 'cells', kind: 'float', scope: 'model',
    min: 0, max: 1, step: 0.05, help: 'Exact fraction of cells typed dark.',
    get: (p) => p.simulation.initialization.dark_fraction, set: (p, v) => { p.simulation.initialization.dark_fraction = v as number; },
  },
  {
    id: 'equilibration', label: 'Equilibration', group: 'cells', kind: 'int', scope: 'model', unit: 'MCS',
    min: 0, max: 100000, step: 1, help: 'Homotypic rounding before the cells are typed.',
    get: (p) => p.simulation.initialization.equilibration_mcs, set: (p, v) => { p.simulation.initialization.equilibration_mcs = v as number; },
  },
  {
    id: 'size-jitter', label: 'Size jitter', group: 'cells', kind: 'float', scope: 'model',
    min: 0, max: 0.5, step: 0.05, help: 'Variation of the initial rectangle sizes (0 – 0.5).',
    get: (p) => p.simulation.initialization.size_jitter, set: (p, v) => { p.simulation.initialization.size_jitter = v as number; },
  },
  {
    id: 'seed', label: 'Random seed', group: 'cells', kind: 'int', scope: 'model',
    min: 0, max: Number.MAX_SAFE_INTEGER, step: 1, help: 'Same seed, same trajectory.',
    get: (p) => p.simulation.seed, set: (p, v) => { p.simulation.seed = v as number; },
  },
  {
    id: 'temperature', label: 'Temperature T', group: 'physics', kind: 'float', scope: 'model',
    min: 0, max: 1000, step: 0.5, help: 'Fluctuation amplitude (k_B = 1).',
    get: (p) => p.simulation.temperature, set: (p, v) => { p.simulation.temperature = v as number; },
  },
  {
    id: 'lambda', label: 'Area constraint λ', group: 'physics', kind: 'float', scope: 'model',
    min: 0, max: 1000, step: 0.1, help: 'Strength of λ(a − A)².',
    get: (p) => p.simulation.lambda_area, set: (p, v) => { p.simulation.lambda_area = v as number; },
  },
  {
    id: 'target-area', label: 'Target area A', group: 'physics', kind: 'int', scope: 'model', unit: 'sites',
    min: 1, max: 100000, step: 1, help: 'Target cell area.',
    get: (p) => p.simulation.target_cell_area, set: (p, v) => { p.simulation.target_cell_area = v as number; },
  },
  {
    id: 'attempts-per-site', label: 'Attempts per site', group: 'physics', kind: 'int', scope: 'model',
    min: 1, max: 1000, step: 1, help: 'Copy attempts per site in one MCS.',
    get: (p) => p.simulation.attempts_per_site_per_mcs, set: (p, v) => { p.simulation.attempts_per_site_per_mcs = v as number; },
  },
  {
    id: 'duration', label: 'Duration', group: 'protocol', kind: 'int', scope: 'model', unit: 'MCS',
    min: 1, max: 1_000_000, step: 1, help: 'The run completes at this time.',
    get: (p) => p.protocol.simulation_mcs,
    set: (p, v) => {
      p.protocol.simulation_mcs = v as number;
      p.protocol.snapshot_mcs = p.protocol.snapshot_mcs.filter((t) => t <= p.protocol.simulation_mcs);
    },
  },
  {
    id: 'annealing', label: 'Annealing', group: 'protocol', kind: 'int', scope: 'model', unit: 'MCS',
    min: 0, max: 1000, step: 1, help: 'T = 0 copy before each measurement.',
    get: (p) => p.protocol.annealing_mcs, set: (p, v) => { p.protocol.annealing_mcs = v as number; },
  },
  {
    id: 'samples-per-decade', label: 'Samples per decade', group: 'protocol', kind: 'int', scope: 'model',
    min: 0, max: 1000, step: 1, help: 'Log-spaced measurements (0 = none).',
    get: (p) => p.protocol.samples_per_decade, set: (p, v) => { p.protocol.samples_per_decade = v as number; },
  },
  {
    id: 'sample-interval', label: 'Sample interval', group: 'protocol', kind: 'int', scope: 'model', unit: 'MCS',
    min: 0, max: 1_000_000, step: 1, help: 'Extra measurement every N MCS (0 = none).',
    get: (p) => p.protocol.sample_interval_mcs, set: (p, v) => { p.protocol.sample_interval_mcs = v as number; },
  },
  {
    id: 'snapshots', label: 'Snapshot times', group: 'protocol', kind: 'list', scope: 'model', optional: true, unit: 'MCS',
    min: 0, max: 1_000_000,
    help: 'Comma-separated; marked on the timeline.',
    get: (p) => p.protocol.snapshot_mcs, set: (p, v) => { p.protocol.snapshot_mcs = v as number[]; },
  },
];

/** Names of a project's cell types (the medium excluded). */
export function cellTypes(project: Project): string[] {
  return project.simulation.cell_types ?? ['dark', 'light'];
}

/**
 * Adhesion energies of every pair of types: cell–cell pairs first, then each type with
 * the medium (for `dark`, `light`: dark–dark, dark–light, light–light, dark–medium,
 * light–medium).
 */
export function adhesionFields(types: readonly string[]): FieldSpec[] {
  const specs: FieldSpec[] = [];
  for (let i = 1; i <= types.length; i++) {
    for (let j = i; j <= types.length; j++) {
      specs.push(J(i, j, `J(${types[i - 1]!}, ${types[j - 1]!})`));
    }
  }
  for (let i = 1; i <= types.length; i++) {
    specs.push(J(0, i, `J(${types[i - 1]!}, medium)`));
  }
  return specs;
}

/** Fields of the tiled initial condition (unused when a PIF file or scatter block gives the cells). */
const TILING_FIELDS = new Set(['cells', 'dark-fraction', 'equilibration', 'size-jitter']);

/** How a project's initial cells are made. */
export function initializationKind(project: Project): 'tiling' | 'pif' | 'scatter' {
  const init = project.simulation.initialization;
  if (init.pif !== undefined) {
    return 'pif';
  }
  if (init.scatter !== undefined) {
    return 'scatter';
  }
  return 'tiling';
}

/** The fields the form shows for `project`: adhesion by its cell types, tiling only when used. */
export function fieldsFor(project: Project): FieldSpec[] {
  const tiling = initializationKind(project) === 'tiling';
  const fields = FIELDS.filter((f) => tiling || !TILING_FIELDS.has(f.id));
  // Adhesion goes at the end of the physics fields.
  let at = 0;
  fields.forEach((f, i) => {
    if (f.group === 'physics') {
      at = i + 1;
    }
  });
  fields.splice(at, 0, ...adhesionFields(cellTypes(project)));
  return fields;
}

export function field(id: string): FieldSpec {
  const spec = FIELDS.find((f) => f.id === id);
  if (spec) {
    return spec;
  }
  const m = /^j-(?:(\d)(\d)|(\d+)-(\d+))$/.exec(id);
  if (m) {
    const row = Number(m[1] ?? m[3]);
    const col = Number(m[2] ?? m[4]);
    return J(row, col, `J(${String(row)}, ${String(col)})`);
  }
  throw new Error(`Unknown field ${id}`);
}

export type FieldResult = { ok: true; value: Value } | { ok: false; error: string };

/** Parses and range-checks the raw input of a field. */
export function parseField(spec: FieldSpec, raw: string): FieldResult {
  if (spec.kind === 'select') {
    return spec.options?.some((o) => o.value === raw)
      ? { ok: true, value: raw }
      : { ok: false, error: 'Choose one of the listed options.' };
  }
  const text = raw.trim();
  if (spec.kind === 'text' || spec.kind === 'textarea') {
    if (text === '' && !spec.optional) {
      return { ok: false, error: 'Required.' };
    }
    if (spec.maxLength !== undefined && text.length > spec.maxLength) {
      return { ok: false, error: `At most ${spec.maxLength} characters.` };
    }
    return { ok: true, value: text };
  }
  if (spec.kind === 'list') {
    if (text === '') {
      return spec.optional ? { ok: true, value: [] } : { ok: false, error: 'Required.' };
    }
    const values: number[] = [];
    for (const part of text.split(/[\s,]+/).filter((p) => p !== '')) {
      const v = Number(part);
      if (!Number.isInteger(v)) {
        return { ok: false, error: `“${part}” is not a whole number.` };
      }
      if (spec.min !== undefined && v < spec.min) {
        return { ok: false, error: `Values must be ≥ ${spec.min}.` };
      }
      if (spec.max !== undefined && v > spec.max) {
        return { ok: false, error: `Values must be ≤ ${spec.max}.` };
      }
      values.push(v);
    }
    return { ok: true, value: [...new Set(values)].sort((a, b) => a - b) };
  }
  if (text === '') {
    return { ok: false, error: 'Required.' };
  }
  const value = Number(text);
  if (!Number.isFinite(value)) {
    return { ok: false, error: 'Enter a number.' };
  }
  if (spec.kind === 'int' && !Number.isInteger(value)) {
    return { ok: false, error: 'Enter a whole number.' };
  }
  if (spec.min !== undefined && value < spec.min) {
    return { ok: false, error: `Must be ≥ ${spec.min}.` };
  }
  if (spec.max !== undefined && value > spec.max) {
    return { ok: false, error: `Must be ≤ ${spec.max}.` };
  }
  return { ok: true, value };
}

/** The text an input shows for a field's value. */
export function formatValue(value: Value): string {
  return Array.isArray(value) ? value.join(', ') : String(value);
}

/** Raw input text for every field of `project`. */
export function fieldTexts(project: Project): Record<string, string> {
  return Object.fromEntries(fieldsFor(project).map((f) => [f.id, formatValue(f.get(project))]));
}

/** `W × H`, or `W × H × D` for a 3D lattice. */
export function latticeLabel(sim: Pick<SimulationConfig, 'width' | 'height' | 'depth'>): string {
  const depth = sim.depth ?? 1;
  return depth > 1 ? `${String(sim.width)} × ${String(sim.height)} × ${String(depth)}` : `${String(sim.width)} × ${String(sim.height)}`;
}

/**
 * A warning for 3D lattices that the browser runs, but slowly: above 128³ sites a
 * Monte Carlo step takes about a second and the run needs hundreds of MB. `null` otherwise.
 */
export function largeLatticeNote(sim: Pick<SimulationConfig, 'width' | 'height' | 'depth'>): string | null {
  const sites = sim.width * sim.height * (sim.depth ?? 1);
  if ((sim.depth ?? 1) <= 1 || sites <= LARGE_SITES_WEB || sites > MAX_SITES_WEB) {
    return null;
  }
  return `Large lattice (${sites.toLocaleString('en-US')} sites): it runs in the browser, but slowly (around a second per MCS) and with several hundred MB of memory. Long runs are faster with the command-line tool.`;
}

/** What the lattice must satisfy for the project's diffusion kernels. */
export interface LatticeRules {
  /** Every dimension must be a multiple of this (1: no constraint). */
  multipleOf: number;
  /** Why, for messages (empty when there is no constraint). */
  reason: string;
  /** Kernel fields need periodic boundaries on every axis. */
  periodic: boolean;
}

function gcd(a: number, b: number): number {
  return b === 0 ? a : gcd(b, a % b);
}

/** Lattice rules of a project: kernel solvers work on `coarse_grain`-sided blocks of a periodic lattice. */
export function latticeRules(project: Project): LatticeRules {
  let multipleOf = 1;
  const names: string[] = [];
  for (const f of project.simulation.fields ?? []) {
    const kernel = f.solver?.kernel;
    if (!kernel) {
      continue;
    }
    names.push(f.name);
    if (kernel.coarse_grain > 0) {
      multipleOf = (multipleOf * kernel.coarse_grain) / gcd(multipleOf, kernel.coarse_grain);
    }
  }
  const fieldNames = names.map((n) => `“${n}”`).join(', ');
  let reason = '';
  if (names.length > 0) {
    reason =
      multipleOf > 1
        ? `the diffusion kernel of ${fieldNames} works on blocks of ${String(multipleOf)} sites per axis`
        : `the diffusion kernel of ${fieldNames}`;
  }
  return { multipleOf, reason, periodic: names.length > 0 };
}

/**
 * The largest lattice of the same proportions that the browser runs and that keeps the
 * kernel rules (every side a multiple of `multipleOf`). `null` for a 2D lattice or one
 * that already fits.
 */
export function browserLattice(project: Project): { width: number; height: number; depth: number } | null {
  const { width, height, depth = 1 } = project.simulation;
  const sites = width * height * depth;
  if (depth <= 1 || sites <= MAX_SITES_WEB) {
    return null;
  }
  const g = latticeRules(project).multipleOf;
  const scale = Math.cbrt(MAX_SITES_WEB / sites);
  const fit = (n: number) => Math.max(g, Math.floor((n * scale) / g) * g);
  return { width: fit(width), height: fit(height), depth: fit(depth) };
}

/**
 * The project shrunk to the browser's lattice limit (see `browserLattice`), keeping the
 * cell size: the cell count and the initial region shrink with the lattice. `null` when
 * the project already fits, or when its cells come from a PIF file, a scatter block or
 * a growing domain, which do not shrink with the lattice.
 */
export function fitToBrowser(project: Project): Project | null {
  const dims = browserLattice(project);
  if (!dims || initializationKind(project) !== 'tiling' || project.simulation.morphogenesis) {
    return null;
  }
  const next = structuredClone(project);
  const sim = next.simulation;
  const before = latticeLabel(sim);
  const ratio = { x: dims.width / sim.width, y: dims.height / sim.height, z: dims.depth / (sim.depth ?? 1) };
  const init = sim.initialization;
  init.cell_count = Math.max(1, Math.round(init.cell_count * ratio.x * ratio.y * ratio.z));
  if (init.region) {
    const r = init.region;
    init.region = {
      x: Math.floor(r.x * ratio.x),
      y: Math.floor(r.y * ratio.y),
      z: Math.floor((r.z ?? 0) * ratio.z),
      width: Math.max(1, Math.floor(r.width * ratio.x)),
      height: Math.max(1, Math.floor(r.height * ratio.y)),
      depth: Math.max(1, Math.floor((r.depth ?? 1) * ratio.z)),
    };
  }
  sim.width = dims.width;
  sim.height = dims.height;
  sim.depth = dims.depth;
  const note = `Fitted to the browser from ${before}.`;
  next.description = next.description ? `${next.description} ${note}` : note;
  return next;
}

/** Labels of the model blocks the form does not edit (kept as they are in the project). */
const EXTRA_BLOCKS: Record<string, string> = {
  target_cell_area_dark: 'target area by type',
  target_cell_area_light: 'target area by type',
  target_cell_areas: 'target area by type',
  temperature_by_type: 'temperature by type',
  medium_nucleation_probability: 'medium nucleation',
  volume_constraint: 'volume constraint by type',
  surface_constraint: 'surface constraint',
  fields: 'diffusing fields',
  cell_behaviour: 'growth, type changes and division',
  death: 'cell death',
  links: 'links between cells',
  chemotaxis: 'chemotaxis',
  morphogenesis: 'morphogenesis',
  frozen: 'frozen cells',
  persistence: 'persistent motion',
  dendrites: 'dendrites',
  sweep: 'permutation sweep',
};
const FORM_KEYS = new Set([
  'width', 'height', 'depth', 'boundary_condition', 'neighborhood', 'neighbor_order', 'proposal_neighbor_order',
  'cell_types', 'seed', 'temperature', 'lambda_area', 'target_cell_area', 'adhesion_matrix', 'attempts_per_site_per_mcs',
  'initialization',
]);

/** The model blocks of a project that the form does not edit, as readable labels. */
export function extraBlocks(project: Project): string[] {
  const labels: string[] = [];
  for (const [key, value] of Object.entries(project.simulation)) {
    if (FORM_KEYS.has(key) || value === undefined || value === null) {
      continue;
    }
    let label = EXTRA_BLOCKS[key] ?? key.replaceAll('_', ' ');
    if (key === 'fields' && Array.isArray(value)) {
      label = `diffusing fields (${(value as { name: string }[]).map((f) => f.name).join(', ')})`;
    }
    if (!labels.includes(label)) {
      labels.push(label);
    }
  }
  const init = project.simulation.initialization;
  if (init.type_fractions) {
    labels.push('type fractions');
  }
  if (init.region) {
    labels.push('initial region');
  }
  if (init.equilibration_adhesion_matrix || init.equilibration_temperature !== undefined || init.equilibration_lambda_area !== undefined) {
    labels.push('equilibration overrides');
  }
  return labels;
}

/**
 * Builds a project from raw input texts. Returns the project, or the errors by field id.
 * Fields absent from `texts` keep the value of `base`.
 */
export function applyTexts(
  base: Project,
  texts: Record<string, string>,
): { ok: true; project: Project } | { ok: false; errors: Record<string, string> } {
  const project = structuredClone(base);
  const errors: Record<string, string> = {};
  for (const spec of fieldsFor(base)) {
    const raw = texts[spec.id];
    if (raw === undefined) {
      continue;
    }
    const result = parseField(spec, raw);
    if (result.ok) {
      spec.set(project, result.value);
    } else {
      errors[spec.id] = result.error;
    }
  }
  const { width, height, depth = 1 } = project.simulation;
  const rules = latticeRules(project);
  if (rules.multipleOf > 1) {
    const sides: [string, number][] = [['width', width], ['height', height], ['depth', depth]];
    for (const [id, n] of sides) {
      if (texts[id] === undefined || errors[id] || (id === 'depth' && n === 1) || n % rules.multipleOf === 0) {
        continue;
      }
      const down = Math.max(rules.multipleOf, Math.floor(n / rules.multipleOf) * rules.multipleOf);
      errors[id] = `Must be a multiple of ${String(rules.multipleOf)} (try ${String(down)}): ${rules.reason}.`;
    }
  }
  if (rules.periodic && texts.boundary !== undefined) {
    const { xy, z } = boundaries(project.simulation);
    if (!errors.boundary && xy !== 'periodic') {
      errors.boundary = `Must be periodic: ${rules.reason} needs it.`;
    }
    if (!errors['boundary-z'] && depth > 1 && z !== 'periodic') {
      errors['boundary-z'] = `Must be periodic: ${rules.reason} needs it.`;
    }
  }
  const sites = width * height * depth;
  if (texts.depth !== undefined && !errors.depth && depth > 1 && sites > MAX_SITES_WEB) {
    const fit = browserLattice(project);
    const hint = fit ? ` Try ${latticeLabel(fit)}, or run it with the command-line tool.` : ' Run it with the command-line tool.';
    errors.depth = `${latticeLabel(project.simulation)} = ${sites.toLocaleString('en-US')} sites; the browser runs at most 192³ = ${MAX_SITES_WEB.toLocaleString('en-US')}.${hint}`;
  }
  return Object.keys(errors).length > 0 ? { ok: false, errors } : { ok: true, project };
}

/** The model of a project (everything that decides the simulation), for comparisons. */
export function modelOf(project: Project): Pick<Project, 'simulation' | 'protocol'> {
  return { simulation: project.simulation, protocol: project.protocol };
}

/** Whether two projects simulate the same thing (metadata ignored). */
export function sameModel(a: Project, b: Project): boolean {
  return JSON.stringify(modelOf(a)) === JSON.stringify(modelOf(b));
}
