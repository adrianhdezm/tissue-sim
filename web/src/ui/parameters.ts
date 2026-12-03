/**
 * Project form. Every field declares its scope:
 *  - `live`: applied to the running simulation immediately;
 *  - `reset`: takes effect when the simulation is re-initialised ("Apply & reset");
 *  - `meta`: describes the project only (name, description, reference).
 * Physics validation is authoritative in Rust; this module only checks field syntax/ranges.
 */

import type { Project, RunSettings } from '../simulation/protocol';

export interface FormState {
  project: Project;
  settings: RunSettings;
}

export type Value = number | string | boolean | number[];
export type Scope = 'live' | 'reset' | 'meta';

export interface FieldSpec {
  id: string;
  label: string;
  group: string;
  kind: 'int' | 'float' | 'select' | 'checkbox' | 'text' | 'textarea' | 'list';
  scope: Scope;
  min?: number;
  max?: number;
  step?: number;
  maxLength?: number;
  optional?: boolean;
  options?: { value: string; label: string }[];
  help: string;
  get(state: FormState): Value;
  set(state: FormState, value: Value): void;
}

/** Whether a field belongs to the project file (as opposed to a viewer setting). */
export function savedInProject(spec: FieldSpec): boolean {
  return spec.group !== 'Viewer';
}

const J = (row: number, col: number, label: string): FieldSpec => ({
  id: `j-${row}${col}`,
  label,
  group: 'Contact energies J(τ, τ′)',
  kind: 'float',
  scope: 'reset',
  min: -1000,
  max: 1000,
  step: 0.5,
  help: 'Energy per bond between the two types; lower means stronger adhesion.',
  get: (s) => s.project.simulation.adhesion_matrix[row]![col]!,
  set: (s, v) => {
    const m = s.project.simulation.adhesion_matrix;
    m[row]![col] = v as number;
    m[col]![row] = v as number;
  },
});

const sim = (s: FormState) => s.project.simulation;
const init = (s: FormState) => s.project.simulation.initialization;
const protocol = (s: FormState) => s.project.protocol;

export const FIELDS: readonly FieldSpec[] = [
  {
    id: 'name', label: 'Name', group: 'Project', kind: 'text', scope: 'meta', maxLength: 200,
    help: 'Used for file names of saved projects, exports and videos.',
    get: (s) => s.project.name, set: (s, v) => { s.project.name = v as string; },
  },
  {
    id: 'description', label: 'Description', group: 'Project', kind: 'textarea', scope: 'meta', optional: true,
    help: 'What this project simulates.',
    get: (s) => s.project.description ?? '',
    set: (s, v) => {
      if (v === '') delete s.project.description;
      else s.project.description = v as string;
    },
  },
  {
    id: 'reference', label: 'Reference', group: 'Project', kind: 'text', scope: 'meta', optional: true,
    help: 'Optional citation of the work the parameters come from.',
    get: (s) => s.project.reference ?? '',
    set: (s, v) => {
      if (v === '') delete s.project.reference;
      else s.project.reference = v as string;
    },
  },
  {
    id: 'width', label: 'Lattice width', group: 'Lattice', kind: 'int', scope: 'reset',
    min: 3, max: 2048, step: 1, help: 'Sites per row.',
    get: (s) => sim(s).width, set: (s, v) => { sim(s).width = v as number; },
  },
  {
    id: 'height', label: 'Lattice height', group: 'Lattice', kind: 'int', scope: 'reset',
    min: 3, max: 2048, step: 1, help: 'Sites per column.',
    get: (s) => sim(s).height, set: (s, v) => { sim(s).height = v as number; },
  },
  {
    id: 'boundary', label: 'Boundary', group: 'Lattice', kind: 'select', scope: 'reset',
    options: [{ value: 'periodic', label: 'Periodic' }, { value: 'non_periodic', label: 'Non-periodic' }],
    help: 'Edge treatment; the medium margin keeps the aggregate away from its periodic images.',
    get: (s) => sim(s).boundary_condition,
    set: (s, v) => { sim(s).boundary_condition = v as 'periodic' | 'non_periodic'; },
  },
  {
    id: 'neighborhood', label: 'Neighbourhood', group: 'Lattice', kind: 'select', scope: 'reset',
    options: [{ value: 'moore', label: 'Moore (8)' }, { value: 'von_neumann', label: 'von Neumann (4)' }],
    help: 'Neighbours used for bonds and copy proposals.',
    get: (s) => sim(s).neighborhood,
    set: (s, v) => { sim(s).neighborhood = v as 'moore' | 'von_neumann'; },
  },
  {
    id: 'cells', label: 'Number of cells', group: 'Initial aggregate', kind: 'int', scope: 'reset',
    min: 1, max: 100000, step: 1, help: 'Cells in the initial square aggregate.',
    get: (s) => init(s).cell_count, set: (s, v) => { init(s).cell_count = v as number; },
  },
  {
    id: 'dark-fraction', label: 'Dark-cell fraction', group: 'Initial aggregate', kind: 'float', scope: 'reset',
    min: 0, max: 1, step: 0.05, help: 'Exact fraction of cells typed dark after equilibration.',
    get: (s) => init(s).dark_fraction, set: (s, v) => { init(s).dark_fraction = v as number; },
  },
  {
    id: 'equilibration', label: 'Equilibration (MCS)', group: 'Initial aggregate', kind: 'int', scope: 'reset',
    min: 0, max: 100000, step: 1, help: 'Homotypic rounding of the aggregate before the cells are typed.',
    get: (s) => init(s).equilibration_mcs, set: (s, v) => { init(s).equilibration_mcs = v as number; },
  },
  {
    id: 'size-jitter', label: 'Size jitter', group: 'Initial aggregate', kind: 'float', scope: 'reset',
    min: 0, max: 0.5, step: 0.05, help: 'Variation of the initial rectangle sizes (0 = identical, 0.5 = maximal).',
    get: (s) => init(s).size_jitter, set: (s, v) => { init(s).size_jitter = v as number; },
  },
  {
    id: 'seed', label: 'Random seed', group: 'Initial aggregate', kind: 'int', scope: 'reset',
    min: 0, max: Number.MAX_SAFE_INTEGER, step: 1, help: 'Seed of the ChaCha8 stream; same seed ⇒ same trajectory.',
    get: (s) => sim(s).seed, set: (s, v) => { sim(s).seed = v as number; },
  },
  {
    id: 'temperature', label: 'Temperature T', group: 'Physics', kind: 'float', scope: 'live',
    min: 0, max: 1000, step: 0.5, help: 'Fluctuation amplitude (k_B = 1). At T = 0 neutral moves are accepted with P = ½.',
    get: (s) => sim(s).temperature, set: (s, v) => { sim(s).temperature = v as number; },
  },
  {
    id: 'lambda', label: 'Area constraint λ', group: 'Physics', kind: 'float', scope: 'live',
    min: 0, max: 1000, step: 0.1, help: 'Strength of λ(a − A)².',
    get: (s) => sim(s).lambda_area, set: (s, v) => { sim(s).lambda_area = v as number; },
  },
  {
    id: 'target-area', label: 'Target area A', group: 'Physics', kind: 'int', scope: 'reset',
    min: 1, max: 100000, step: 1, help: 'Target cell area in sites.',
    get: (s) => sim(s).target_cell_area, set: (s, v) => { sim(s).target_cell_area = v as number; },
  },
  {
    id: 'attempts-per-site', label: 'Attempts per site per MCS', group: 'Physics', kind: 'int', scope: 'reset',
    min: 1, max: 1000, step: 1, help: 'Copy attempts per lattice site that make up one Monte Carlo step.',
    get: (s) => sim(s).attempts_per_site_per_mcs, set: (s, v) => { sim(s).attempts_per_site_per_mcs = v as number; },
  },
  J(1, 1, 'J(dark, dark)'),
  J(1, 2, 'J(dark, light)'),
  J(2, 2, 'J(light, light)'),
  J(0, 1, 'J(dark, medium)'),
  J(0, 2, 'J(light, medium)'),
  {
    id: 'duration', label: 'Duration (MCS)', group: 'Protocol', kind: 'int', scope: 'live',
    min: 1, max: 1_000_000, step: 1, help: 'The run completes when the clock reaches this time.',
    get: (s) => protocol(s).simulation_mcs,
    set: (s, v) => {
      const p = protocol(s);
      p.simulation_mcs = v as number;
      p.snapshot_mcs = p.snapshot_mcs.filter((t) => t <= p.simulation_mcs);
    },
  },
  {
    id: 'annealing', label: 'Annealing (MCS)', group: 'Protocol', kind: 'int', scope: 'reset',
    min: 0, max: 1000, step: 1, help: 'T = 0 annealing applied to a copy of the state before it is measured.',
    get: (s) => protocol(s).annealing_mcs, set: (s, v) => { protocol(s).annealing_mcs = v as number; },
  },
  {
    id: 'samples-per-decade', label: 'Samples per decade', group: 'Protocol', kind: 'int', scope: 'reset',
    min: 0, max: 1000, step: 1, help: 'Logarithmically spaced measurements per decade of time (0 = none).',
    get: (s) => protocol(s).samples_per_decade, set: (s, v) => { protocol(s).samples_per_decade = v as number; },
  },
  {
    id: 'sample-interval', label: 'Sample interval (MCS)', group: 'Protocol', kind: 'int', scope: 'reset',
    min: 0, max: 1_000_000, step: 1, help: 'Additional measurement every N MCS (0 = none).',
    get: (s) => protocol(s).sample_interval_mcs, set: (s, v) => { protocol(s).sample_interval_mcs = v as number; },
  },
  {
    id: 'snapshots', label: 'Snapshot times (MCS)', group: 'Protocol', kind: 'list', scope: 'meta', optional: true,
    min: 0, max: 1_000_000,
    help: 'Comma-separated times at which the CLI saves full lattice snapshots.',
    get: (s) => protocol(s).snapshot_mcs, set: (s, v) => { protocol(s).snapshot_mcs = v as number[]; },
  },
  {
    id: 'speed', label: 'Speed', group: 'Viewer', kind: 'select', scope: 'live',
    options: [
      { value: '0', label: 'Unlimited' },
      { value: '100', label: '100 MCS/s' },
      { value: '20', label: '20 MCS/s' },
      { value: '5', label: '5 MCS/s' },
      { value: '1', label: '1 MCS/s' },
    ],
    help: 'Upper bound on simulated MCS per second. Does not change the dynamics.',
    get: (s) => String(s.settings.speedMcsPerSecond), set: (s, v) => { s.settings.speedMcsPerSecond = Number(v); },
  },
  {
    id: 'annealed', label: 'Annealed statistics', group: 'Viewer', kind: 'checkbox', scope: 'live',
    help: 'Measure on a copy annealed at T = 0 (see Annealing). Off: measure the raw state.',
    get: (s) => s.settings.annealedStatistics, set: (s, v) => { s.settings.annealedStatistics = v as boolean; },
  },
];

export type FieldResult = { ok: true; value: Value } | { ok: false; error: string };

/** Parses and range-checks the raw input of a field. */
export function parseField(spec: FieldSpec, raw: string | boolean): FieldResult {
  if (spec.kind === 'checkbox') return { ok: true, value: Boolean(raw) };
  if (spec.kind === 'select') {
    const value = String(raw);
    return spec.options?.some((o) => o.value === value)
      ? { ok: true, value }
      : { ok: false, error: 'Choose one of the listed options.' };
  }
  const text = String(raw).trim();
  if (spec.kind === 'text' || spec.kind === 'textarea') {
    if (text === '' && !spec.optional) return { ok: false, error: 'Required.' };
    if (spec.maxLength !== undefined && text.length > spec.maxLength) return { ok: false, error: `At most ${spec.maxLength} characters.` };
    return { ok: true, value: spec.kind === 'textarea' ? String(raw).trim() : text };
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

export interface ParameterFormOptions {
  /** A `live` field changed (the running simulation should follow). */
  onLiveChange: (spec: FieldSpec, state: FormState) => void;
  /** Whether `reset` fields changed since the last (re)initialisation. */
  onDirtyChange: (dirty: boolean) => void;
  /** Any field of the project changed (for the "unsaved changes" marker). */
  onProjectChange: (state: FormState) => void;
}

/** Builds and manages the sidebar form. */
export class ParameterForm {
  private state: FormState;
  private dirty = false;
  private readonly inputs = new Map<string, HTMLInputElement | HTMLSelectElement | HTMLTextAreaElement>();
  private readonly errors = new Map<string, HTMLElement>();

  constructor(private readonly root: HTMLElement, initial: FormState, private readonly options: ParameterFormOptions) {
    this.state = structuredClone(initial);
    root.innerHTML = '';
    let currentGroup = '';
    let groupEl: HTMLElement | null = null;
    for (const spec of FIELDS) {
      if (spec.group !== currentGroup || !groupEl) {
        currentGroup = spec.group;
        groupEl = this.group(spec.group);
      }
      groupEl.appendChild(this.fieldRow(spec));
    }
    this.syncInputs();
  }

  current(): FormState {
    return structuredClone(this.state);
  }

  /** Replaces the whole state (e.g. after opening a project) and marks it applied. */
  load(state: FormState): void {
    this.state = structuredClone(state);
    this.syncInputs();
    this.setDirty(false);
  }

  isDirty(): boolean {
    return this.dirty;
  }

  markClean(): void {
    this.setDirty(false);
  }

  /** Marks the form as needing re-initialisation (e.g. a live change made while initialising). */
  markDirty(): void {
    this.setDirty(true);
  }

  /** Whether all fields currently hold valid input. */
  isValid(): boolean {
    return [...this.errors.values()].every((e) => e.textContent === '');
  }

  private group(title: string): HTMLElement {
    const fieldset = document.createElement('fieldset');
    const legend = document.createElement('legend');
    legend.textContent = title;
    fieldset.appendChild(legend);
    this.root.appendChild(fieldset);
    return fieldset;
  }

  private row(spec: FieldSpec, control: HTMLElement): HTMLElement {
    const row = document.createElement('div');
    row.className = `field field-${spec.scope}`;
    const l = document.createElement('label');
    l.htmlFor = control.id;
    l.textContent = spec.label;
    if (spec.scope !== 'meta') {
      const badges = document.createElement('span');
      badges.className = 'badges';
      const scopeBadge = document.createElement('span');
      scopeBadge.className = `badge badge-${spec.scope}`;
      scopeBadge.textContent = spec.scope;
      scopeBadge.title = spec.scope === 'live' ? 'Applied immediately, also while running' : 'Takes effect after “Apply & reset”';
      badges.appendChild(scopeBadge);
      l.appendChild(badges);
    }
    row.append(l, control);
    const small = document.createElement('small');
    small.textContent = spec.help;
    row.appendChild(small);
    return row;
  }

  private fieldRow(spec: FieldSpec): HTMLElement {
    let input: HTMLInputElement | HTMLSelectElement | HTMLTextAreaElement;
    if (spec.kind === 'select') {
      const select = document.createElement('select');
      for (const o of spec.options ?? []) {
        const opt = document.createElement('option');
        opt.value = o.value;
        opt.textContent = o.label;
        select.appendChild(opt);
      }
      input = select;
    } else if (spec.kind === 'textarea') {
      const area = document.createElement('textarea');
      area.rows = 3;
      input = area;
    } else {
      const el = document.createElement('input');
      if (spec.kind === 'checkbox') el.type = 'checkbox';
      else if (spec.kind === 'text' || spec.kind === 'list') el.type = 'text';
      else {
        el.type = 'number';
        if (spec.min !== undefined) el.min = String(spec.min);
        if (spec.max !== undefined) el.max = String(spec.max);
        if (spec.step !== undefined) el.step = String(spec.step);
        el.inputMode = spec.kind === 'int' ? 'numeric' : 'decimal';
      }
      if (spec.maxLength !== undefined) el.maxLength = spec.maxLength;
      input = el;
    }
    input.id = `field-${spec.id}`;
    const error = document.createElement('span');
    error.className = 'field-error';
    error.id = `error-${spec.id}`;
    error.setAttribute('aria-live', 'polite');
    input.setAttribute('aria-describedby', error.id);
    this.inputs.set(spec.id, input);
    this.errors.set(spec.id, error);
    input.addEventListener('change', () => {
      this.onInput(spec, input);
    });
    const row = this.row(spec, input);
    row.appendChild(error);
    return row;
  }

  private onInput(spec: FieldSpec, input: HTMLInputElement | HTMLSelectElement | HTMLTextAreaElement): void {
    const raw = input instanceof HTMLInputElement && input.type === 'checkbox' ? input.checked : input.value;
    const result = parseField(spec, raw);
    const error = this.errors.get(spec.id)!;
    if (!result.ok) {
      error.textContent = result.error;
      input.setAttribute('aria-invalid', 'true');
      return;
    }
    error.textContent = '';
    input.removeAttribute('aria-invalid');
    spec.set(this.state, result.value);
    if (spec.kind === 'list') input.value = (result.value as number[]).join(', ');
    if (spec.id === 'duration') this.syncField('snapshots');
    if (spec.scope === 'live') this.options.onLiveChange(spec, this.current());
    else if (spec.scope === 'reset') this.setDirty(true);
    if (savedInProject(spec)) this.options.onProjectChange(this.current());
  }

  private setDirty(dirty: boolean): void {
    this.dirty = dirty;
    this.options.onDirtyChange(dirty);
  }

  private syncField(id: string): void {
    const spec = FIELDS.find((f) => f.id === id)!;
    const input = this.inputs.get(id)!;
    const value = spec.get(this.state);
    if (input instanceof HTMLInputElement && input.type === 'checkbox') input.checked = Boolean(value);
    else input.value = Array.isArray(value) ? value.join(', ') : String(value);
    this.errors.get(id)!.textContent = '';
    input.removeAttribute('aria-invalid');
  }

  private syncInputs(): void {
    for (const spec of FIELDS) this.syncField(spec.id);
  }
}
