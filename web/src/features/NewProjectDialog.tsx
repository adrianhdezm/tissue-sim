/**
 * New project: from parameters (starting from the defaults or any project — Adapt is this
 * form started from the open project) or from a project file (YAML).
 */

import { FileUpIcon, GitBranchIcon } from 'lucide-react';
import { useReducer } from 'react';

import { Button } from '@/components/ui/button';
import { Dialog, DialogBody, DialogContent, DialogDescription, DialogFooter, DialogHeader, DialogTitle } from '@/components/ui/dialog';
import { Label } from '@/components/ui/input';
import { Select } from '@/components/ui/select';
import { Tabs, TabsList, TabsPanel, TabsTab } from '@/components/ui/tabs';
import { formatTime } from '@/lib/format';
import { cn } from '@/lib/utils';
import { Engine } from '@/engine/engine';
import { FIELDS, type FieldGroup, GROUPS, applyTexts, field, fieldTexts, formatValue, parseField, sameModel } from '@/project/fields';
import { useDispatch, useEngine, useSlice } from '@/state/context';
import { type Library, uniqueName } from '@/state/library';

import type { Project } from '../simulation/protocol';
import { FieldInput, fieldsOf } from './ProjectFields';

const DEFAULTS = 'defaults';
type Tab = 'parameters' | 'import';
type Group = FieldGroup;

interface FormState {
  tab: Tab;
  group: Group;
  /** `defaults` or the id of the project the form started from. */
  startFrom: string;
  base: Project;
  baseTexts: Record<string, string>;
  texts: Record<string, string>;
  errors: Record<string, string>;
  submitError: string | null;
  busy: boolean;
  imported: { fileName: string; project: Project } | null;
  importError: string | null;
}

type FormAction =
  | { type: 'tab'; tab: Tab }
  | { type: 'group'; group: Group }
  | { type: 'start'; startFrom: string; base: Project; name: string }
  | { type: 'edit'; id: string; text: string }
  | { type: 'invalid'; errors: Record<string, string> }
  | { type: 'busy' }
  | { type: 'failed'; message: string }
  | { type: 'imported'; fileName: string; project: Project }
  | { type: 'importFailed'; message: string }
  | { type: 'review' };

function startState(startFrom: string, base: Project, name: string): Pick<FormState, 'startFrom' | 'base' | 'baseTexts' | 'texts' | 'errors' | 'submitError'> {
  const texts = { ...fieldTexts(base), name };
  return { startFrom, base, baseTexts: texts, texts, errors: {}, submitError: null };
}

function formReducer(state: FormState, action: FormAction): FormState {
  switch (action.type) {
    case 'tab':
      return { ...state, tab: action.tab, submitError: null };
    case 'group':
      return { ...state, group: action.group };
    case 'start':
      return { ...state, ...startState(action.startFrom, action.base, action.name) };
    case 'edit': {
      const result = parseField(field(action.id), action.text);
      const errors = Object.fromEntries(Object.entries(state.errors).filter(([id]) => id !== action.id));
      if (!result.ok) errors[action.id] = result.error;
      const texts = { ...state.texts, [action.id]: action.text };
      // A shorter duration drops the snapshot times beyond it (as the project itself does).
      if (action.id === 'duration' && result.ok) {
        const snapshots = parseField(field('snapshots'), texts.snapshots ?? '');
        if (snapshots.ok) texts.snapshots = formatValue((snapshots.value as number[]).filter((t) => t <= (result.value as number)));
      }
      return { ...state, texts, errors, submitError: null };
    }
    case 'invalid': {
      // Show the tab of the first invalid field (the name is always visible).
      const first = FIELDS.find((f) => f.id in action.errors && f.id !== 'name');
      return { ...state, errors: action.errors, group: first ? first.group : state.group, busy: false };
    }
    case 'busy':
      return { ...state, busy: true, submitError: null };
    case 'failed':
      return { ...state, busy: false, submitError: action.message };
    case 'imported':
      return { ...state, imported: { fileName: action.fileName, project: action.project }, importError: null, submitError: null };
    case 'importFailed':
      return { ...state, imported: null, importError: action.message };
    case 'review':
      if (!state.imported) return state;
      return { ...state, tab: 'parameters', ...startState(DEFAULTS, state.imported.project, state.imported.project.name) };
  }
}

function errorText(e: unknown): string {
  return e instanceof Error ? e.message : String(e);
}

function initialForm(startFrom: string | null, library: Library, defaults: Project): FormState {
  const parent = startFrom ? library.projects.find((p) => p.id === startFrom) : undefined;
  const base = parent ? parent.project : defaults;
  const name = parent ? Engine.adaptedName(parent.project.name, library) : uniqueName(defaults.name, library.projects);
  return {
    tab: 'parameters',
    group: 'lattice',
    ...startState(parent ? parent.id : DEFAULTS, base, name),
    busy: false,
    imported: null,
    importError: null,
  };
}

export function NewProjectDialog({ startFrom }: { startFrom: string | null }) {
  const appDispatch = useDispatch();
  const engine = useEngine();
  const library = useSlice('library');
  const { defaultProject } = useSlice('engine');
  const defaults = defaultProject ?? library.projects[0]?.project;
  if (!defaults) return null;
  return (
    <Dialog
      open
      onOpenChange={(open) => {
        if (!open) appDispatch({ type: 'dialog/close' });
      }}
    >
      <DialogContent className="h-[min(720px,calc(100dvh-4rem))] max-w-2xl">
        <NewProjectForm startFrom={startFrom} library={library} defaults={defaults} engine={engine} />
      </DialogContent>
    </Dialog>
  );
}

function NewProjectForm({ startFrom, library, defaults, engine }: { startFrom: string | null; library: Library; defaults: Project; engine: Engine }) {
  const [state, dispatch] = useReducer(formReducer, null, () => initialForm(startFrom, library, defaults));
  const parent = library.projects.find((p) => p.id === state.startFrom) ?? null;
  const adapting = startFrom !== null;

  const startOptions = [{ value: DEFAULTS, label: 'Defaults' }, ...library.projects.map((p) => ({ value: p.id, label: p.project.name }))];

  function changeStart(id: string) {
    const from = library.projects.find((p) => p.id === id);
    const base = from ? from.project : defaults;
    const name = from ? Engine.adaptedName(from.project.name, library) : uniqueName(defaults.name, library.projects);
    dispatch({ type: 'start', startFrom: id, base, name });
  }

  /** Validates (fields here, physics in the engine) and adds the project. */
  async function create(project: Project, parentId: string | null, run: boolean) {
    if (library.projects.some((p) => p.project.name === project.name)) {
      if (state.tab === 'parameters') dispatch({ type: 'invalid', errors: { name: 'A project with this name already exists.' } });
      else dispatch({ type: 'failed', message: `A project named “${project.name}” already exists.` });
      return;
    }
    dispatch({ type: 'busy' });
    try {
      await engine.validate(project);
    } catch (e) {
      dispatch({ type: 'failed', message: errorText(e) });
      return;
    }
    engine.createProject(project, parentId, run);
  }

  function submit(run: boolean) {
    if (state.tab === 'import') {
      if (state.imported) void create(state.imported.project, null, run);
      return;
    }
    const result = applyTexts(state.base, state.texts);
    if (!result.ok) {
      dispatch({ type: 'invalid', errors: result.errors });
      return;
    }
    void create(result.project, parent?.id ?? null, run);
  }

  async function importFile(file: File | undefined) {
    if (!file) return;
    try {
      const project = await engine.parse(await file.text());
      dispatch({ type: 'imported', fileName: file.name, project: { ...project, name: uniqueName(project.name, library.projects) } });
    } catch (e) {
      dispatch({ type: 'importFailed', message: `Could not open ${file.name}: ${errorText(e)}` });
    }
  }

  const draft = applyTexts(state.base, state.texts);
  const unchangedModel = parent !== null && draft.ok && sameModel(draft.project, parent.project);
  const canSubmit = !state.busy && (state.tab === 'parameters' ? Object.keys(state.errors).length === 0 : state.imported !== null);
  const groupErrors = (group: Group) => fieldsOf(group).some((f) => f.id in state.errors);

  return (
    <>
      <DialogHeader>
        <DialogTitle>{adapting ? 'Adapt project' : 'New project'}</DialogTitle>
        <DialogDescription>
          {adapting && parent
            ? `A new project with the parameters of ${parent.project.name}. Change what you want to compare; ${parent.project.name} stays as it is.`
            : 'Set the parameters, or import a project file.'}
        </DialogDescription>
      </DialogHeader>
      <Tabs
        value={state.tab}
        onValueChange={(tab: Tab) => {
          dispatch({ type: 'tab', tab });
        }}
        className="flex min-h-0 flex-1 flex-col"
      >
        {!adapting && (
          <div className="px-6 pt-4">
            <TabsList>
              <TabsTab value="parameters">Parameters</TabsTab>
              <TabsTab value="import" id="tab-import">
                Import YAML
              </TabsTab>
            </TabsList>
          </div>
        )}
        <TabsPanel value="parameters" className="flex min-h-0 flex-1 flex-col outline-none">
          <DialogBody className="flex flex-col gap-5">
            <div className="grid grid-cols-2 gap-4">
              <FieldInput
                spec={field('name')}
                value={state.texts.name ?? ''}
                error={state.errors.name}
                onChange={(text) => {
                  dispatch({ type: 'edit', id: 'name', text });
                }}
              />
              <Label>
                Start from
                <Select id="start-from" value={state.startFrom} options={startOptions} onValueChange={changeStart} />
                <span className="text-xs font-normal text-muted-foreground">Fills every parameter; nothing is linked.</span>
              </Label>
            </div>
            <Tabs
              value={state.group}
              onValueChange={(group: Group) => {
                dispatch({ type: 'group', group });
              }}
            >
              <TabsList variant="line" className="w-full">
                {[...GROUPS, { id: 'project' as const, label: 'Details' }].map((g) => (
                  <TabsTab key={g.id} value={g.id} id={`group-${g.id}`}>
                    {g.label}
                    {groupErrors(g.id) && <span className="size-1.5 rounded-full bg-destructive" aria-label="has errors" />}
                  </TabsTab>
                ))}
              </TabsList>
              {[...GROUPS.map((g) => g.id), 'project' as const].map((group) => (
                <TabsPanel key={group} value={group} className="grid grid-cols-2 gap-x-4 gap-y-4 pt-5 outline-none">
                  {fieldsOf(group)
                    .filter((spec) => spec.id !== 'name')
                    .map((spec) => (
                      <FieldInput
                        key={spec.id}
                        spec={spec}
                        value={state.texts[spec.id] ?? ''}
                        error={state.errors[spec.id]}
                        changed={parent !== null && state.texts[spec.id] !== state.baseTexts[spec.id]}
                        className={cn((spec.kind === 'textarea' || spec.kind === 'list') && 'col-span-2')}
                        onChange={(text) => {
                          dispatch({ type: 'edit', id: spec.id, text });
                        }}
                      />
                    ))}
                </TabsPanel>
              ))}
            </Tabs>
            {unchangedModel && (
              <p className="flex items-center gap-2 rounded-lg border border-border bg-muted/40 px-3 py-2 text-xs text-muted-foreground">
                <GitBranchIcon className="size-3.5 shrink-0" />
                Same model and seed as {parent.project.name}: the run will be identical. Change a parameter (or the seed) to compare.
              </p>
            )}
          </DialogBody>
        </TabsPanel>
        <TabsPanel value="import" className="flex min-h-0 flex-1 flex-col outline-none">
          <DialogBody className="flex flex-col gap-4">
            <label
              htmlFor="file-input"
              onDragOver={(e) => {
                e.preventDefault();
              }}
              onDrop={(e) => {
                e.preventDefault();
                void importFile(e.dataTransfer.files[0]);
              }}
              className="flex cursor-pointer flex-col items-center gap-2 rounded-xl border border-dashed border-zinc-600 px-6 py-10 text-center hover:bg-accent/40"
            >
              <FileUpIcon className="size-6 text-muted-foreground" />
              <span className="text-sm font-medium">Drop a project file here, or click to choose</span>
              <span className="text-xs text-muted-foreground">TissueSim project (.yaml or .json), as exported from a project or used by the CLI</span>
              <input
                id="file-input"
                type="file"
                accept=".yaml,.yml,.json,application/x-yaml,text/yaml,application/json"
                className="sr-only"
                onChange={(e) => {
                  void importFile(e.target.files?.[0]);
                  e.target.value = '';
                }}
              />
            </label>
            {state.importError && (
              <p id="import-error" role="alert" className="text-[13px] text-destructive">
                {state.importError}
              </p>
            )}
            {state.imported && <ImportSummary {...state.imported} />}
            {state.imported && (
              <Button
                variant="outline"
                className="self-start"
                onClick={() => {
                  dispatch({ type: 'review' });
                }}
              >
                Review all parameters
              </Button>
            )}
          </DialogBody>
        </TabsPanel>
      </Tabs>
      <DialogFooter className="justify-between">
        <p id="submit-error" role={state.submitError ? 'alert' : undefined} className="min-w-0 flex-1 text-[13px] text-destructive">
          {state.submitError}
        </p>
        <Button
          id="btn-create"
          variant="outline"
          disabled={!canSubmit}
          onClick={() => {
            submit(false);
          }}
        >
          Create
        </Button>
        <Button
          id="btn-create-run"
          disabled={!canSubmit}
          onClick={() => {
            submit(true);
          }}
        >
          Create &amp; run
        </Button>
      </DialogFooter>
    </>
  );
}

function ImportSummary({ fileName, project }: { fileName: string; project: Project }) {
  const s = project.simulation;
  const rows = [
    ['Lattice', `${String(s.width)} × ${String(s.height)}`],
    ['Cells', `${String(s.initialization.cell_count)} (${String(Math.round(100 * s.initialization.dark_fraction))} % dark)`],
    ['Temperature', String(s.temperature)],
    ['Duration', `${formatTime(project.protocol.simulation_mcs)} MCS`],
    ['Seed', String(s.seed)],
  ];
  return (
    <div id="import-summary" className="flex flex-col gap-2 rounded-lg border border-border p-3">
      <div className="flex items-baseline justify-between gap-3">
        <span className="font-mono text-sm font-medium">{project.name}</span>
        <span className="truncate text-xs text-muted-foreground">{fileName}</span>
      </div>
      <dl className="grid grid-cols-[auto_1fr] gap-x-6 gap-y-1 text-[13px]">
        {rows.map(([label, value]) => (
          <div key={label} className="contents">
            <dt className="text-muted-foreground">{label}</dt>
            <dd className="font-mono">{value}</dd>
          </div>
        ))}
      </dl>
    </div>
  );
}
