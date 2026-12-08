/**
 * Project fields, as shown in the New project form and the Configuration dialog.
 *
 * Every field declares its scope:
 *  - `meta`: describes the project (name, description, reference); editable at any time;
 *  - `model`: defines the simulation; fixed once the project exists (change it with Adapt).
 * Physics validation is authoritative in Rust; this module only checks field syntax/ranges.
 */

import type { BoundaryCondition, Project, SimulationConfig } from '../simulation/protocol';

/** Largest 3D lattice the browser runs (the engine refuses larger ones too). */
export const MAX_SITES_WEB = 128 ** 3;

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

const J = (row: number, col: number, label: string): FieldSpec => ({
  id: `j-${row}${col}`,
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
      if (v === '') delete p.description;
      else p.description = v as string;
    },
  },
  {
    id: 'reference', label: 'Reference', group: 'project', kind: 'text', scope: 'meta', optional: true,
    help: 'Citation of the work the parameters come from.',
    get: (p) => p.reference ?? '',
    set: (p, v) => {
      if (v === '') delete p.reference;
      else p.reference = v as string;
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
    min: 1, max: 2048, step: 1, help: 'Layers: 1 is a 2D lattice, more makes it 3D (at most 128³ sites in the browser).',
    get: (p) => p.simulation.depth ?? 1,
    set: (p, v) => {
      const { xy, z } = boundaries(p.simulation);
      if (v === 1) delete p.simulation.depth;
      else p.simulation.depth = v as number;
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
    options: [{ value: 'moore', label: 'Moore (8)' }, { value: 'von_neumann', label: 'von Neumann (4)' }],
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
      if (v === 'auto') delete p.simulation.neighbor_order;
      else p.simulation.neighbor_order = Number(v);
    },
  },
  {
    id: 'proposal-order', label: 'Proposal neighbour order', group: 'lattice', kind: 'select', scope: 'model',
    options: [{ value: 'auto', label: 'Same as the bonds' }, ...ORDER_OPTIONS],
    help: 'Neighbours a copy may come from (at most the bond order).',
    get: (p) => String(p.simulation.proposal_neighbor_order ?? 'auto'),
    set: (p, v) => {
      if (v === 'auto') delete p.simulation.proposal_neighbor_order;
      else p.simulation.proposal_neighbor_order = Number(v);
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
  J(1, 1, 'J(dark, dark)'),
  J(1, 2, 'J(dark, light)'),
  J(2, 2, 'J(light, light)'),
  J(0, 1, 'J(dark, medium)'),
  J(0, 2, 'J(light, medium)'),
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

export function field(id: string): FieldSpec {
  const spec = FIELDS.find((f) => f.id === id);
  if (!spec) throw new Error(`Unknown field ${id}`);
  return spec;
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
    if (text === '' && !spec.optional) return { ok: false, error: 'Required.' };
    if (spec.maxLength !== undefined && text.length > spec.maxLength) return { ok: false, error: `At most ${spec.maxLength} characters.` };
    return { ok: true, value: text };
  }
  if (spec.kind === 'list') {
    if (text === '') return spec.optional ? { ok: true, value: [] } : { ok: false, error: 'Required.' };
    const values: number[] = [];
    for (const part of text.split(/[\s,]+/).filter((p) => p !== '')) {
      const v = Number(part);
      if (!Number.isInteger(v)) return { ok: false, error: `“${part}” is not a whole number.` };
      if (spec.min !== undefined && v < spec.min) return { ok: false, error: `Values must be ≥ ${spec.min}.` };
      if (spec.max !== undefined && v > spec.max) return { ok: false, error: `Values must be ≤ ${spec.max}.` };
      values.push(v);
    }
    return { ok: true, value: [...new Set(values)].sort((a, b) => a - b) };
  }
  if (text === '') return { ok: false, error: 'Required.' };
  const value = Number(text);
  if (!Number.isFinite(value)) return { ok: false, error: 'Enter a number.' };
  if (spec.kind === 'int' && !Number.isInteger(value)) return { ok: false, error: 'Enter a whole number.' };
  if (spec.min !== undefined && value < spec.min) return { ok: false, error: `Must be ≥ ${spec.min}.` };
  if (spec.max !== undefined && value > spec.max) return { ok: false, error: `Must be ≤ ${spec.max}.` };
  return { ok: true, value };
}

/** The text an input shows for a field's value. */
export function formatValue(value: Value): string {
  return Array.isArray(value) ? value.join(', ') : String(value);
}

/** Raw input text for every field of `project`. */
export function fieldTexts(project: Project): Record<string, string> {
  return Object.fromEntries(FIELDS.map((f) => [f.id, formatValue(f.get(project))]));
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
  for (const spec of FIELDS) {
    const raw = texts[spec.id];
    if (raw === undefined) continue;
    const result = parseField(spec, raw);
    if (result.ok) spec.set(project, result.value);
    else errors[spec.id] = result.error;
  }
  const { width, height, depth = 1 } = project.simulation;
  const sites = width * height * depth;
  if (!errors.depth && depth > 1 && sites > MAX_SITES_WEB) {
    errors.depth = `${width} × ${height} × ${depth} = ${sites.toLocaleString('en-US')} sites; the browser runs at most 128³ = ${MAX_SITES_WEB.toLocaleString('en-US')} (use the command-line tool).`;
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
