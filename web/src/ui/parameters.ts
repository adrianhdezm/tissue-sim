/**
 * Parameter form. Every field declares
 *  - its provenance: published by the paper, an implementation default, or a run setting;
 *  - its scope: `live` (applied while running) or `reset` (requires re-initialisation).
 * In reproduction mode the published parameters are locked to the preset values.
 * Physics validation is authoritative in Rust; this module only checks field syntax/ranges.
 */

import type { ExperimentConfig, Mode, RunSettings } from '../simulation/protocol';

export interface FormState {
  presetName: string;
  experiment: ExperimentConfig;
  settings: RunSettings;
}

type Value = number | string | boolean;

export interface FieldSpec {
  id: string;
  label: string;
  group: string;
  kind: 'int' | 'float' | 'select' | 'checkbox';
  scope: 'live' | 'reset';
  provenance: 'paper' | 'implementation' | 'run';
  min?: number;
  max?: number;
  step?: number;
  options?: { value: string; label: string }[];
  help: string;
  get(state: FormState): Value;
  set(state: FormState, value: Value): void;
}

const J = (row: number, col: number, label: string, help: string): FieldSpec => ({
  id: `j-${row}${col}`,
  label,
  group: 'Contact energies J(τ, τ′)',
  kind: 'float',
  scope: 'reset',
  provenance: 'paper',
  min: -1000,
  max: 1000,
  step: 0.5,
  help,
  get: (s) => s.experiment.simulation.adhesion_matrix[row]![col]!,
  set: (s, v) => {
    const m = s.experiment.simulation.adhesion_matrix;
    m[row]![col] = v as number;
    m[col]![row] = v as number;
  },
});

export const FIELDS: readonly FieldSpec[] = [
  {
    id: 'width', label: 'Lattice width', group: 'Lattice', kind: 'int', scope: 'reset', provenance: 'implementation',
    min: 3, max: 2048, step: 1, help: 'Sites per row. Not stated in the paper.',
    get: (s) => s.experiment.simulation.width, set: (s, v) => { s.experiment.simulation.width = v as number; },
  },
  {
    id: 'height', label: 'Lattice height', group: 'Lattice', kind: 'int', scope: 'reset', provenance: 'implementation',
    min: 3, max: 2048, step: 1, help: 'Sites per column. Not stated in the paper.',
    get: (s) => s.experiment.simulation.height, set: (s, v) => { s.experiment.simulation.height = v as number; },
  },
  {
    id: 'boundary', label: 'Boundary', group: 'Lattice', kind: 'select', scope: 'reset', provenance: 'implementation',
    options: [{ value: 'periodic', label: 'Periodic' }, { value: 'non_periodic', label: 'Non-periodic' }],
    help: 'Not stated in the paper; the medium margin keeps the aggregate away from its images.',
    get: (s) => s.experiment.simulation.boundary_condition,
    set: (s, v) => { s.experiment.simulation.boundary_condition = v as 'periodic' | 'non_periodic'; },
  },
  {
    id: 'neighborhood', label: 'Neighbourhood', group: 'Lattice', kind: 'select', scope: 'reset', provenance: 'paper',
    options: [{ value: 'moore', label: 'Moore (8, paper)' }, { value: 'von_neumann', label: 'von Neumann (4)' }],
    help: 'Bonds and copy proposals. The paper uses next-nearest neighbours (Moore).',
    get: (s) => s.experiment.simulation.neighborhood,
    set: (s, v) => { s.experiment.simulation.neighborhood = v as 'moore' | 'von_neumann'; },
  },
  {
    id: 'cells', label: 'Number of cells', group: 'Initial aggregate', kind: 'int', scope: 'reset', provenance: 'implementation',
    min: 1, max: 100000, step: 1, help: 'Cells in the initial square aggregate (≈10³ estimated from the paper’s figures).',
    get: (s) => s.experiment.simulation.initialization.cell_count,
    set: (s, v) => { s.experiment.simulation.initialization.cell_count = v as number; },
  },
  {
    id: 'dark-fraction', label: 'Dark-cell fraction', group: 'Initial aggregate', kind: 'float', scope: 'reset', provenance: 'implementation',
    min: 0, max: 1, step: 0.05, help: 'Exact fraction of cells typed dark after equilibration (not stated in the paper).',
    get: (s) => s.experiment.simulation.initialization.dark_fraction,
    set: (s, v) => { s.experiment.simulation.initialization.dark_fraction = v as number; },
  },
  {
    id: 'equilibration', label: 'Equilibration (MCS)', group: 'Initial aggregate', kind: 'int', scope: 'reset', provenance: 'paper',
    min: 0, max: 100000, step: 1, help: 'Homotypic rounding before typing (paper: 400 MCS).',
    get: (s) => s.experiment.simulation.initialization.equilibration_mcs,
    set: (s, v) => { s.experiment.simulation.initialization.equilibration_mcs = v as number; },
  },
  {
    id: 'seed', label: 'Random seed', group: 'Initial aggregate', kind: 'int', scope: 'reset', provenance: 'implementation',
    min: 0, max: Number.MAX_SAFE_INTEGER, step: 1, help: 'Seed of the ChaCha8 stream; same seed ⇒ same trajectory.',
    get: (s) => s.experiment.simulation.seed, set: (s, v) => { s.experiment.simulation.seed = v as number; },
  },
  {
    id: 'temperature', label: 'Temperature T', group: 'Physics', kind: 'float', scope: 'live', provenance: 'paper',
    min: 0, max: 1000, step: 0.5, help: 'Fluctuation amplitude, k_B = 1 (paper: 10). T = 0 uses the paper’s ½ rule.',
    get: (s) => s.experiment.simulation.temperature, set: (s, v) => { s.experiment.simulation.temperature = v as number; },
  },
  {
    id: 'lambda', label: 'Area constraint λ', group: 'Physics', kind: 'float', scope: 'live', provenance: 'paper',
    min: 0, max: 1000, step: 0.1, help: 'Strength of λ(a − A)² (paper: 1).',
    get: (s) => s.experiment.simulation.lambda_area, set: (s, v) => { s.experiment.simulation.lambda_area = v as number; },
  },
  {
    id: 'target-area', label: 'Target area A', group: 'Physics', kind: 'int', scope: 'reset', provenance: 'paper',
    min: 1, max: 100000, step: 1, help: 'Target cell area in sites (paper: 40).',
    get: (s) => s.experiment.simulation.target_cell_area, set: (s, v) => { s.experiment.simulation.target_cell_area = v as number; },
  },
  J(1, 1, 'J(dark, dark)', 'Paper: 2'),
  J(1, 2, 'J(dark, light)', 'Paper: 11'),
  J(2, 2, 'J(light, light)', 'Paper: 14'),
  J(0, 1, 'J(dark, medium)', 'Paper: 16'),
  J(0, 2, 'J(light, medium)', 'Paper: 16'),
  {
    id: 'max-mcs', label: 'Max MCS', group: 'Run', kind: 'int', scope: 'live', provenance: 'run',
    min: 1, max: 1_000_000, step: 1, help: 'The run stops here (paper: 10 000).',
    get: (s) => s.settings.maxMcs, set: (s, v) => { s.settings.maxMcs = v as number; },
  },
  {
    id: 'speed', label: 'Speed', group: 'Run', kind: 'select', scope: 'live', provenance: 'run',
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
    id: 'annealed', label: 'Annealed statistics', group: 'Run', kind: 'checkbox', scope: 'live', provenance: 'run',
    help: 'Measure on a copy annealed for 2 MCS at T = 0, as in the paper. Off: raw state.',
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
  if (text === '') return { ok: false, error: 'Required.' };
  const value = Number(text);
  if (!Number.isFinite(value)) return { ok: false, error: 'Enter a number.' };
  if (spec.kind === 'int' && !Number.isInteger(value)) return { ok: false, error: 'Enter a whole number.' };
  if (spec.min !== undefined && value < spec.min) return { ok: false, error: `Must be ≥ ${spec.min}.` };
  if (spec.max !== undefined && value > spec.max) return { ok: false, error: `Must be ≤ ${spec.max}.` };
  return { ok: true, value };
}

/** Published parameters whose values differ from `reference`. */
export function protocolDeviations(state: FormState, reference: ExperimentConfig): string[] {
  const probe: FormState = { ...state, experiment: reference, settings: state.settings };
  return FIELDS.filter((f) => f.provenance === 'paper' && f.get(state) !== f.get(probe)).map((f) => f.label);
}

/** Copies every published parameter of `reference` into `state` (entering reproduction mode). */
export function restorePaperParameters(state: FormState, reference: ExperimentConfig): void {
  const probe: FormState = { ...state, experiment: structuredClone(reference) };
  for (const f of FIELDS) {
    if (f.provenance === 'paper') f.set(state, f.get(probe));
  }
}

export interface ParameterFormOptions {
  presets: ExperimentConfig[];
  onLiveChange: (spec: FieldSpec, state: FormState) => void;
  onDirtyChange: (dirty: boolean) => void;
  onModeChange: (mode: Mode) => void;
}

/** Builds and manages the sidebar form. */
export class ParameterForm {
  private state: FormState;
  private dirty = false;
  private readonly inputs = new Map<string, HTMLInputElement | HTMLSelectElement>();
  private readonly errors = new Map<string, HTMLElement>();
  private readonly presetSelect: HTMLSelectElement;
  private readonly modeInputs: HTMLInputElement[] = [];
  private readonly deviationNote: HTMLElement;

  constructor(private readonly root: HTMLElement, private readonly options: ParameterFormOptions) {
    const first = options.presets[0]!;
    this.state = {
      presetName: first.name,
      experiment: structuredClone(first),
      settings: {
        maxMcs: first.protocol.simulation_mcs,
        speedMcsPerSecond: 0,
        annealedStatistics: true,
        mode: 'reproduction',
      },
    };
    root.innerHTML = '';

    const modeGroup = this.group('Experiment');
    const modeRow = document.createElement('div');
    modeRow.className = 'segmented';
    modeRow.setAttribute('role', 'radiogroup');
    modeRow.setAttribute('aria-label', 'Operating mode');
    for (const mode of ['reproduction', 'exploration'] as const) {
      const label = document.createElement('label');
      const input = document.createElement('input');
      input.type = 'radio';
      input.name = 'mode';
      input.value = mode;
      input.id = `mode-${mode}`;
      input.checked = mode === 'reproduction';
      input.addEventListener('change', () => {
        if (input.checked) this.setMode(mode);
      });
      this.modeInputs.push(input);
      label.append(input, document.createTextNode(mode === 'reproduction' ? 'Reproduction' : 'Exploration'));
      modeRow.appendChild(label);
    }
    modeGroup.appendChild(modeRow);

    this.presetSelect = document.createElement('select');
    this.presetSelect.id = 'field-preset';
    for (const p of options.presets) {
      const o = document.createElement('option');
      o.value = p.name;
      o.textContent = p.name;
      this.presetSelect.appendChild(o);
    }
    this.presetSelect.addEventListener('change', () => {
      this.loadPreset(this.presetSelect.value);
    });
    modeGroup.appendChild(this.row('Preset', this.presetSelect, 'Built-in experiment definitions (from the Rust engine).', 'reset', 'run'));

    this.deviationNote = document.createElement('p');
    this.deviationNote.className = 'deviation-note';
    this.deviationNote.id = 'deviation-note';
    modeGroup.appendChild(this.deviationNote);

    let currentGroup = '';
    let groupEl: HTMLElement = modeGroup;
    for (const spec of FIELDS) {
      if (spec.group !== currentGroup) {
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

  reference(): ExperimentConfig {
    return this.options.presets.find((p) => p.name === this.state.presetName) ?? this.options.presets[0]!;
  }

  isDirty(): boolean {
    return this.dirty;
  }

  markClean(): void {
    this.setDirty(false);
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

  private row(label: string, control: HTMLElement, help: string, scope: 'live' | 'reset', provenance: FieldSpec['provenance']): HTMLElement {
    const row = document.createElement('div');
    row.className = `field field-${scope}`;
    const l = document.createElement('label');
    l.htmlFor = control.id;
    l.textContent = label;
    const badges = document.createElement('span');
    badges.className = 'badges';
    const scopeBadge = document.createElement('span');
    scopeBadge.className = `badge badge-${scope}`;
    scopeBadge.textContent = scope === 'live' ? 'live' : 'reset';
    scopeBadge.title = scope === 'live' ? 'Applied immediately, also while running' : 'Takes effect after “Apply & reset”';
    badges.appendChild(scopeBadge);
    if (provenance === 'paper') {
      const p = document.createElement('span');
      p.className = 'badge badge-paper';
      p.textContent = 'paper';
      p.title = 'Published by Graner & Glazier (1992); locked in reproduction mode';
      badges.appendChild(p);
    }
    l.appendChild(badges);
    row.append(l, control);
    const small = document.createElement('small');
    small.textContent = help;
    row.appendChild(small);
    return row;
  }

  private fieldRow(spec: FieldSpec): HTMLElement {
    let input: HTMLInputElement | HTMLSelectElement;
    if (spec.kind === 'select') {
      const select = document.createElement('select');
      for (const o of spec.options ?? []) {
        const opt = document.createElement('option');
        opt.value = o.value;
        opt.textContent = o.label;
        select.appendChild(opt);
      }
      input = select;
    } else {
      const el = document.createElement('input');
      el.type = spec.kind === 'checkbox' ? 'checkbox' : 'number';
      if (spec.min !== undefined) el.min = String(spec.min);
      if (spec.max !== undefined) el.max = String(spec.max);
      if (spec.step !== undefined) el.step = String(spec.step);
      el.inputMode = spec.kind === 'int' ? 'numeric' : 'decimal';
      input = el;
    }
    input.id = `field-${spec.id}`;
    input.dataset.provenance = spec.provenance;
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
    const row = this.row(spec.label, input, spec.help, spec.scope, spec.provenance);
    row.appendChild(error);
    return row;
  }

  private onInput(spec: FieldSpec, input: HTMLInputElement | HTMLSelectElement): void {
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
    this.updateDeviationNote();
    if (spec.scope === 'live') this.options.onLiveChange(spec, this.current());
    else this.setDirty(true);
  }

  private setMode(mode: Mode): void {
    this.state.settings.mode = mode;
    if (mode === 'reproduction') {
      const before = protocolDeviations(this.state, this.reference());
      restorePaperParameters(this.state, this.reference());
      if (before.length > 0) this.setDirty(true);
    }
    this.syncInputs();
    this.options.onModeChange(mode);
  }

  private loadPreset(name: string): void {
    const preset = this.options.presets.find((p) => p.name === name);
    if (!preset) return;
    this.state.presetName = name;
    this.state.experiment = structuredClone(preset);
    this.state.settings.maxMcs = preset.protocol.simulation_mcs;
    this.syncInputs();
    this.setDirty(true);
  }

  private setDirty(dirty: boolean): void {
    this.dirty = dirty;
    this.options.onDirtyChange(dirty);
  }

  private updateDeviationNote(): void {
    const deviations = protocolDeviations(this.state, this.reference());
    const reproduction = this.state.settings.mode === 'reproduction';
    this.deviationNote.textContent = reproduction
      ? 'Published parameters are locked. Implementation defaults (lattice, cell count, seed, dark fraction) may be changed.'
      : deviations.length > 0
        ? `Exploration — differs from the paper in: ${deviations.join(', ')}. Not a reproduction.`
        : 'Exploration — all published parameters currently match the paper.';
  }

  private syncInputs(): void {
    const reproduction = this.state.settings.mode === 'reproduction';
    this.presetSelect.value = this.state.presetName;
    for (const input of this.modeInputs) input.checked = input.value === this.state.settings.mode;
    for (const spec of FIELDS) {
      const input = this.inputs.get(spec.id)!;
      const value = spec.get(this.state);
      if (input instanceof HTMLInputElement && input.type === 'checkbox') input.checked = Boolean(value);
      else input.value = String(value);
      input.disabled = reproduction && spec.provenance === 'paper';
      this.errors.get(spec.id)!.textContent = '';
      input.removeAttribute('aria-invalid');
    }
    this.updateDeviationNote();
  }
}
