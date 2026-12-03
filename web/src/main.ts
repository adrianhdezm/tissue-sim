/**
 * TissueSim simulation environment. The main thread handles projects, UI, rendering,
 * replay and plotting; all simulation work (and project parsing) runs in the Rust engine
 * inside a dedicated Web Worker.
 */

import './styles/main.css';

import { download, exportMetadata, slug, toCsv } from './data/history';
import { createZip } from './data/zip';
import { Recording, type RecordedFrame } from './replay/recording';
import { exportVideo, formatMcs, supportedVideoType } from './replay/video';
import { SimulationController } from './simulation/controller';
import type { FramePayload, Measurements, Project, RunSettings, SimulationStatus } from './simulation/protocol';
import { Toolbar } from './ui/controls';
import { type FormState, ParameterForm } from './ui/parameters';
import { StatisticsPanel } from './ui/statistics';
import { Timeline } from './ui/timeline';
import { type ColorMode, legend } from './visualization/palette';
import { PlotPanel, type TimeAxis } from './visualization/plots';
import { LatticeRenderer, framePng } from './visualization/renderer';

const APP_VERSION = __APP_VERSION__;

/** `document.getElementById` that fails loudly; `T` names the expected element type. */
// eslint-disable-next-line @typescript-eslint/no-unnecessary-type-parameters
function $<T extends HTMLElement = HTMLElement>(id: string): T {
  const el = document.getElementById(id);
  if (!el) throw new Error(`Missing element #${id}`);
  return el as T;
}

const DEFAULT_SETTINGS: RunSettings = { speedMcsPerSecond: 0, annealedStatistics: true };

const controller = new SimulationController();
const renderer = new LatticeRenderer($<HTMLCanvasElement>('lattice'));
const stats = new StatisticsPanel($('statistics'));
const plots = new PlotPanel($('plots'));
const recording = new Recording({
  onIntervalChange: (interval) => {
    controller.setRecordInterval(interval);
  },
});
let form: ParameterForm | null = null;
let defaultProject: Project | null = null;
let examples: Project[] = [];
let savedProjectJson = '';
let history: Measurements[] = [];
let status: SimulationStatus = 'loading';
let colorMode: ColorMode = 'type';
let engineVersion = '';
let lastLiveFrame: FramePayload | null = null;
let videoAbort: AbortController | null = null;

const STATUS_TEXT: Record<SimulationStatus, string> = {
  loading: 'Loading engine…',
  initializing: 'Initialising',
  ready: 'Ready',
  paused: 'Paused',
  running: 'Running',
  stopped: 'Stopped',
  completed: 'Completed',
  error: 'Error',
};

// ------------------------------------------------------------------ header & errors

$('app-version').textContent = `v${APP_VERSION}`;

function errorText(e: unknown): string {
  return e instanceof Error ? e.message : String(e);
}

function showError(message: string): void {
  $('error-text').textContent = message;
  $('error-banner').hidden = false;
}

function clearError(): void {
  $('error-banner').hidden = true;
  $('error-text').textContent = '';
}

$('error-dismiss').addEventListener('click', clearError);

function currentState(): FormState | null {
  return form?.current() ?? null;
}

function updateProjectHeader(): void {
  const project = currentState()?.project;
  $('project-name').textContent = project?.name ?? '—';
  $('project-modified').hidden = !project || JSON.stringify(project) === savedProjectJson;
  document.title = project ? `${project.name} — TissueSim` : 'TissueSim — Cellular Potts simulation environment';
}

function hasRunState(s: SimulationStatus): boolean {
  return s === 'ready' || s === 'paused' || s === 'running' || s === 'stopped' || s === 'completed';
}

function setStatus(next: SimulationStatus, mcs?: number): void {
  status = next;
  const el = $('status');
  el.dataset.status = next;
  el.textContent = mcs !== undefined && hasRunState(next) ? `${STATUS_TEXT[next]} · ${mcs.toFixed(0)} MCS` : STATUS_TEXT[next];
  toolbar.setStatus(next);
  const ready = hasRunState(next);
  $<HTMLButtonElement>('btn-export-csv').disabled = !ready;
  $<HTMLButtonElement>('btn-export-meta').disabled = !ready;
  $<HTMLButtonElement>('btn-export-results').disabled = !ready;
  timeline.setEnabled(next === 'ready' || next === 'paused' || next === 'stopped' || next === 'completed');
  if (next === 'running' || next === 'initializing') timeline.exit();
}

function renderLegend(): void {
  const ul = $('legend');
  ul.innerHTML = '';
  for (const item of legend(colorMode)) {
    const li = document.createElement('li');
    const sw = document.createElement('span');
    sw.className = 'swatch';
    sw.style.background = `rgb(${item.color.join(',')})`;
    li.append(sw, document.createTextNode(item.label));
    ul.appendChild(li);
  }
}

function setClock(text: string, mcs: number): void {
  const clock = $('clock');
  clock.textContent = text;
  clock.dataset.mcs = String(mcs);
}

// ------------------------------------------------------------------ run lifecycle

/** (Re)initialises the simulation from the form; with `autoplay` it starts when ready. */
function loadRun(autoplay: boolean): void {
  if (!form) return;
  if (!form.isValid()) {
    showError('Fix the highlighted parameters first.');
    return;
  }
  clearError();
  const state = form.current();
  history = [];
  plots.setSamples(history);
  stats.reset();
  recording.clear();
  timeline.reset();
  lastLiveFrame = null;
  $('sample-count').textContent = '0 samples';
  controller.load(state.project, state.settings, autoplay);
  form.markClean();
}

function start(): void {
  if (status === 'ready' && !form?.isDirty()) {
    clearError();
    timeline.exit();
    controller.play();
  } else {
    loadRun(true);
  }
}

const toolbar = new Toolbar({
  start,
  pause: () => {
    controller.pause();
  },
  resume: () => {
    clearError();
    timeline.exit();
    controller.play();
  },
  stop: () => {
    controller.stop();
  },
  step: (n) => {
    clearError();
    timeline.exit();
    controller.step(n);
  },
  reset: () => {
    loadRun(false);
  },
  zoom: (f) => {
    renderer.zoomAt(f);
  },
  fit: () => {
    renderer.resetView();
  },
  fullscreen: () => {
    const wrap = $('canvas-wrap');
    if (document.fullscreenElement) void document.exitFullscreen();
    else void wrap.requestFullscreen();
  },
  outlines: (on) => {
    renderer.setOutlines(on);
  },
  colorMode: (mode) => {
    colorMode = mode;
    renderer.setMode(mode);
    renderLegend();
  },
  exportPng: () => {
    renderer
      .exportPng()
      .then((blob) => {
        download(`${fileStem()}-t${Number($('clock').dataset.mcs ?? 0).toFixed(0)}.png`, blob);
      })
      .catch((e: unknown) => {
        showError(errorText(e));
      });
  },
  exportSnapshot: () => {
    controller
      .requestSnapshot(true)
      .then((snap) => {
        const body = {
          software: 'TissueSim (web)',
          engine_version: engineVersion,
          project: currentState()?.project.name,
          width: snap.width,
          height: snap.height,
          seed: snap.seed,
          mcs: snap.mcs,
          annealing_mcs: snap.annealingMcs,
          lattice: Array.from(snap.lattice),
          cell_types: Array.from(snap.cellTypes),
          measurements: snap.measurements,
        };
        download(`${fileStem()}-snapshot-t${snap.mcs.toFixed(0)}.json`, JSON.stringify(body), 'application/json');
      })
      .catch((e: unknown) => {
        showError(errorText(e));
      });
  },
});

const timeline = new Timeline(recording, {
  show: (frame: RecordedFrame) => {
    renderer.setFrame(frame);
    setClock(`replay · t = ${formatMcs(frame.mcs)} MCS`, frame.mcs);
  },
  live: () => {
    if (lastLiveFrame) {
      renderer.setFrame(lastLiveFrame);
      showLiveClock(lastLiveFrame);
    }
  },
  exportVideo: (fps) => {
    void saveVideo(fps);
  },
});

toolbar.setColorMode(colorMode);
renderer.setMode(colorMode);
renderLegend();
setStatus('loading');

function showLiveClock(frame: FramePayload): void {
  setClock(frame.initializing ? 'equilibrating…' : `t = ${frame.mcs.toFixed(frame.mcs % 1 === 0 ? 0 : 2)} MCS`, frame.mcs);
}

// ------------------------------------------------------------------ projects

/** `<project-slug>-seed<seed>`, the stem of every exported file. */
function fileStem(): string {
  const project = currentState()?.project;
  return project ? `${slug(project.name)}-seed${project.simulation.seed}` : 'tissuesim';
}

function isModified(): boolean {
  return !$('project-modified').hidden;
}

function confirmDiscard(): boolean {
  return !isModified() || window.confirm('The current project has unsaved changes. Discard them?');
}

/** Shows `project` in the form and initialises it. */
function openProject(project: Project): void {
  if (!form) return;
  const settings = form.current().settings;
  form.load({ project: structuredClone(project), settings });
  savedProjectJson = JSON.stringify(project);
  updateProjectHeader();
  $<HTMLSelectElement>('examples').value = '';
  loadRun(false);
}

async function openText(text: string, source: string): Promise<void> {
  try {
    const project = await controller.parseProject(text);
    openProject(project);
  } catch (e) {
    showError(`Could not open ${source}: ${errorText(e)}`);
  }
}

async function openFile(file: File): Promise<void> {
  if (!confirmDiscard()) return;
  await openText(await file.text(), file.name);
}

async function saveProject(): Promise<void> {
  const project = currentState()?.project;
  if (!project) return;
  try {
    const yaml = await controller.serializeProject(project);
    download(`${slug(project.name)}.yaml`, yaml, 'application/x-yaml');
    savedProjectJson = JSON.stringify(project);
    updateProjectHeader();
  } catch (e) {
    showError(`Could not save the project: ${errorText(e)}`);
  }
}

async function exportResults(): Promise<void> {
  const project = currentState()?.project;
  if (!project) return;
  try {
    const [payload, snapshot] = await Promise.all([controller.exportData(), controller.requestSnapshot(false)]);
    const yaml = await controller.serializeProject(payload.project);
    const png = new Uint8Array(await (await framePng(snapshot, colorMode, renderer.outlinesOn())).arrayBuffer());
    const stem = fileStem();
    const zip = createZip([
      { name: `${stem}/project.yaml`, data: yaml },
      { name: `${stem}/measurements.csv`, data: toCsv(payload.columns, payload.samples) },
      { name: `${stem}/metadata.json`, data: JSON.stringify(exportMetadata(payload, APP_VERSION), null, 2) },
      {
        name: `${stem}/final_state.json`,
        data: JSON.stringify({
          width: snapshot.width,
          height: snapshot.height,
          mcs: snapshot.mcs,
          seed: snapshot.seed,
          lattice: Array.from(snapshot.lattice),
          cell_types: Array.from(snapshot.cellTypes),
          measurements: snapshot.measurements,
        }),
      },
      { name: `${stem}/final_state.png`, data: png },
    ]);
    download(`${stem}-results.zip`, new Blob([zip as BlobPart], { type: 'application/zip' }));
  } catch (e) {
    showError(`Could not export the results: ${errorText(e)}`);
  }
}

async function saveVideo(fps: number): Promise<void> {
  const project = currentState()?.project;
  if (!project || recording.length === 0) return;
  if (!supportedVideoType()) {
    showError('This browser cannot record WebM video. Try a recent Chrome, Edge or Firefox.');
    return;
  }
  const progress = $<HTMLProgressElement>('video-progress');
  progress.hidden = false;
  progress.value = 0;
  timeline.setExporting(true);
  videoAbort = new AbortController();
  try {
    const blob = await exportVideo([...recording.frames], {
      fps,
      mode: colorMode,
      outlines: renderer.outlinesOn(),
      title: `${project.name} · seed ${String(project.simulation.seed)}`,
      signal: videoAbort.signal,
      onProgress: (f) => {
        progress.value = f;
      },
    });
    download(`${fileStem()}.webm`, blob);
  } catch (e) {
    if (!(e instanceof DOMException && e.name === 'AbortError')) showError(`Video export failed: ${errorText(e)}`);
  } finally {
    videoAbort = null;
    progress.hidden = true;
    timeline.setExporting(false);
  }
}

$('btn-new').addEventListener('click', () => {
  if (!defaultProject || !confirmDiscard()) return;
  openProject(defaultProject);
});

$('btn-open').addEventListener('click', () => {
  $<HTMLInputElement>('file-input').click();
});

$<HTMLInputElement>('file-input').addEventListener('change', () => {
  const input = $<HTMLInputElement>('file-input');
  const file = input.files?.[0];
  input.value = '';
  if (file) void openFile(file);
});

$<HTMLSelectElement>('examples').addEventListener('change', () => {
  const select = $<HTMLSelectElement>('examples');
  const example = examples.find((p) => p.name === select.value);
  if (!example) return;
  if (!confirmDiscard()) {
    select.value = '';
    return;
  }
  openProject(example);
});

$('btn-save').addEventListener('click', () => {
  void saveProject();
});

$('btn-export-results').addEventListener('click', () => {
  void exportResults();
});

// Drag and drop a project file anywhere on the page.
let dragDepth = 0;
window.addEventListener('dragenter', (e) => {
  if (!e.dataTransfer?.types.includes('Files') || !form) return;
  dragDepth++;
  $('drop-hint').hidden = false;
});
window.addEventListener('dragleave', () => {
  dragDepth = Math.max(0, dragDepth - 1);
  if (dragDepth === 0) $('drop-hint').hidden = true;
});
window.addEventListener('dragover', (e) => {
  e.preventDefault();
});
window.addEventListener('drop', (e) => {
  e.preventDefault();
  dragDepth = 0;
  $('drop-hint').hidden = true;
  const file = e.dataTransfer?.files[0];
  if (file && form) void openFile(file);
});

// ------------------------------------------------------------------ plots & exports

for (const input of document.querySelectorAll<HTMLInputElement>('input[name="axis"]')) {
  input.addEventListener('change', () => {
    if (input.checked) plots.setAxis(input.value as TimeAxis);
  });
}

$('btn-export-csv').addEventListener('click', () => {
  controller
    .exportData()
    .then((payload) => {
      const tag = payload.annealingMcs > 0 ? 'annealed' : 'raw';
      download(`${fileStem()}-measurements-${tag}.csv`, toCsv(payload.columns, payload.samples), 'text/csv');
    })
    .catch((e: unknown) => {
      showError(errorText(e));
    });
});

$('btn-export-meta').addEventListener('click', () => {
  controller
    .exportData()
    .then((payload) => {
      download(`${fileStem()}-metadata.json`, JSON.stringify(exportMetadata(payload, APP_VERSION), null, 2), 'application/json');
    })
    .catch((e: unknown) => {
      showError(errorText(e));
    });
});

$('btn-apply').addEventListener('click', () => {
  loadRun(false);
});

// ------------------------------------------------------------------ engine events

controller.on('engine', (info) => {
  engineVersion = info.engineVersion;
  defaultProject = info.defaultProject;
  examples = info.examples;
  $('app-version').textContent = `v${APP_VERSION} · engine ${engineVersion}`;
  const select = $<HTMLSelectElement>('examples');
  for (const example of examples) {
    const option = document.createElement('option');
    option.value = example.name;
    option.textContent = example.name;
    option.title = example.description ?? '';
    select.appendChild(option);
  }
  for (const id of ['btn-new', 'btn-open', 'examples', 'btn-save']) $<HTMLButtonElement>(id).disabled = false;
  const first = examples[0] ?? defaultProject;
  form = new ParameterForm($('parameters'), { project: structuredClone(first), settings: { ...DEFAULT_SETTINGS } }, {
    onLiveChange: (spec, state) => {
      if (status === 'loading' || status === 'initializing') {
        form?.markDirty();
        return;
      }
      if (spec.id === 'temperature') controller.updateParameters({ temperature: state.project.simulation.temperature });
      else if (spec.id === 'lambda') controller.updateParameters({ lambdaArea: state.project.simulation.lambda_area });
      else if (spec.id === 'duration') controller.updateParameters({ durationMcs: state.project.protocol.simulation_mcs });
      else controller.updateParameters({ settings: state.settings });
    },
    onDirtyChange: (dirty) => {
      $<HTMLButtonElement>('btn-apply').disabled = !dirty;
    },
    onProjectChange: () => {
      updateProjectHeader();
    },
  });
  savedProjectJson = JSON.stringify(first);
  updateProjectHeader();
  loadRun(false);
});

controller.on('progress', (phase, fraction) => {
  const overlay = $('overlay');
  if (phase === 'loading') {
    overlay.hidden = fraction >= 1 && status !== 'loading' ? overlay.hidden : false;
    $('overlay-text').textContent = 'Loading the WebAssembly engine…';
  } else {
    overlay.hidden = false;
    const eq = currentState()?.project.simulation.initialization.equilibration_mcs ?? 0;
    $('overlay-text').textContent = `Building the initial aggregate (${eq} MCS of equilibration)… ${(100 * fraction).toFixed(0)} %`;
  }
  $<HTMLProgressElement>('overlay-progress').value = fraction;
});

controller.on('ready', () => {
  $('overlay').hidden = true;
});

controller.on('status', (next, mcs) => {
  setStatus(next, mcs);
});

controller.on('frame', (frame: FramePayload) => {
  lastLiveFrame = frame;
  stats.updateFrame(frame);
  if (!timeline.isReplaying()) {
    renderer.setFrame(frame);
    showLiveClock(frame);
  }
  if (!frame.initializing) setStatus(status, frame.mcs);
  // Acknowledge after the browser has painted, so frames never queue up.
  requestAnimationFrame(() => {
    controller.ackFrame();
  });
});

controller.on('record', (record) => {
  recording.add(record);
  timeline.refresh();
});

controller.on('measurement', (sample, annealed) => {
  history.push(sample);
  plots.setSamples(history);
  stats.updateSample(sample, annealed);
  $('sample-count').textContent = `${history.length} samples · ${annealed ? 'annealed' : 'raw'}`;
});

controller.on('completed', (mcs) => {
  setStatus('completed', mcs);
});

controller.on('error', (message, command) => {
  showError(command === 'LOAD' ? `Invalid project — ${message}` : message);
  if (command === null) setStatus('error');
});

window.addEventListener('beforeunload', () => {
  videoAbort?.abort();
  controller.dispose();
});
