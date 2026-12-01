/**
 * TissueSim web dashboard. The main thread only handles UI, rendering and plotting; all
 * simulation work runs in the Rust engine inside a dedicated Web Worker.
 */

import './styles/main.css';

import { download, exportMetadata, toCsv } from './data/history';
import { SimulationController } from './simulation/controller';
import type { FramePayload, Measurements, Mode, SimulationStatus } from './simulation/protocol';
import { Toolbar } from './ui/controls';
import { ParameterForm } from './ui/parameters';
import { StatisticsPanel } from './ui/statistics';
import { type ColorMode, legend } from './visualization/palette';
import { PlotPanel, type TimeAxis } from './visualization/plots';
import { LatticeRenderer } from './visualization/renderer';

const APP_VERSION = __APP_VERSION__;

function $(id: string): HTMLElement {
  const el = document.getElementById(id);
  if (!el) throw new Error(`Missing element #${id}`);
  return el;
}

const controller = new SimulationController();
const renderer = new LatticeRenderer($('lattice') as HTMLCanvasElement);
const stats = new StatisticsPanel($('statistics'));
const plots = new PlotPanel($('plots'));
let form: ParameterForm | null = null;
let history: Measurements[] = [];
let status: SimulationStatus = 'loading';
let colorMode: ColorMode = 'paper';

const STATUS_TEXT: Record<SimulationStatus, string> = {
  loading: 'Loading engine…',
  initializing: 'Initialising',
  paused: 'Paused',
  running: 'Running',
  completed: 'Completed',
  error: 'Error',
};

// ------------------------------------------------------------------ header & errors

$('app-version').textContent = `v${APP_VERSION}`;

function showError(message: string): void {
  $('error-text').textContent = message;
  $('error-banner').hidden = false;
}

function clearError(): void {
  $('error-banner').hidden = true;
  $('error-text').textContent = '';
}

$('error-dismiss').addEventListener('click', clearError);

function setStatus(next: SimulationStatus, mcs?: number): void {
  status = next;
  const el = $('status');
  el.dataset.status = next;
  el.textContent = mcs !== undefined && next !== 'initializing' && next !== 'loading'
    ? `${STATUS_TEXT[next]} · ${mcs.toFixed(0)} MCS`
    : STATUS_TEXT[next];
  toolbar.setStatus(next);
  const ready = next === 'paused' || next === 'running' || next === 'completed';
  ($('btn-export-csv') as HTMLButtonElement).disabled = !ready;
  ($('btn-export-meta') as HTMLButtonElement).disabled = !ready;
}

function updateModeBadge(mode: Mode): void {
  const badge = $('mode-badge');
  badge.dataset.mode = mode;
  badge.textContent = mode === 'reproduction' ? 'Reproduction · Graner & Glazier 1992' : 'Exploration · not a reproduction';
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

// ------------------------------------------------------------------ toolbar

const toolbar = new Toolbar({
  play: () => {
    clearError();
    controller.play();
  },
  pause: () => {
    controller.pause();
  },
  step: (n) => {
    clearError();
    controller.step(n);
  },
  reset: () => {
    startRun();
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
    void renderer.exportPng().then((blob) => {
      const frame = renderer.currentFrame();
      download(`tissuesim-lattice-${frame ? 'frame' : 'empty'}.png`, blob);
    }).catch((e: unknown) => {
      showError(String(e));
    });
  },
  exportSnapshot: () => {
    void controller.requestSnapshot(true).then((snap) => {
      const body = {
        software: 'TissueSim (web)',
        engine_version: engineVersion,
        width: snap.width,
        height: snap.height,
        seed: snap.seed,
        mcs: snap.mcs,
        annealing_mcs: snap.annealingMcs,
        lattice: Array.from(snap.lattice),
        cell_types: Array.from(snap.cellTypes),
        measurements: snap.measurements,
      };
      download(`tissuesim-snapshot-seed${snap.seed}-t${snap.mcs.toFixed(0)}.json`, JSON.stringify(body), 'application/json');
    }).catch((e: unknown) => {
      showError(e instanceof Error ? e.message : String(e));
    });
  },
});
toolbar.setColorMode(colorMode);
renderer.setMode(colorMode);
renderLegend();
setStatus('loading');

// ------------------------------------------------------------------ plots & exports

for (const input of document.querySelectorAll<HTMLInputElement>('input[name="axis"]')) {
  input.addEventListener('change', () => {
    if (input.checked) plots.setAxis(input.value as TimeAxis);
  });
}

let engineVersion = '';

$('btn-export-csv').addEventListener('click', () => {
  void controller.exportData().then((payload) => {
    const tag = payload.annealingMcs > 0 ? 'annealed' : 'raw';
    download(`tissuesim-measurements-seed${payload.experiment.simulation.seed}-${tag}.csv`, toCsv(payload.columns, payload.samples), 'text/csv');
  }).catch((e: unknown) => {
    showError(e instanceof Error ? e.message : String(e));
  });
});

$('btn-export-meta').addEventListener('click', () => {
  void controller.exportData().then((payload) => {
    download(`tissuesim-run-seed${payload.experiment.simulation.seed}.json`, JSON.stringify(exportMetadata(payload, APP_VERSION), null, 2), 'application/json');
  }).catch((e: unknown) => {
    showError(e instanceof Error ? e.message : String(e));
  });
});

// ------------------------------------------------------------------ run lifecycle

function startRun(): void {
  if (!form) return;
  if (!form.isValid()) {
    showError('Fix the highlighted parameters before applying.');
    return;
  }
  clearError();
  const state = form.current();
  history = [];
  plots.setSamples(history);
  stats.reset();
  $('sample-count').textContent = '0 samples';
  controller.reset(state.experiment, state.settings);
  form.markClean();
  updateModeBadge(state.settings.mode);
}

$('btn-apply').addEventListener('click', startRun);

controller.on('presets', (presets, version) => {
  engineVersion = version;
  $('app-version').textContent = `v${APP_VERSION} · engine ${version}`;
  form = new ParameterForm($('parameters'), {
    presets,
    onLiveChange: (spec, state) => {
      if (status === 'loading' || status === 'initializing') return;
      if (spec.id === 'temperature') controller.updateParameters({ temperature: state.experiment.simulation.temperature });
      else if (spec.id === 'lambda') controller.updateParameters({ lambdaArea: state.experiment.simulation.lambda_area });
      else controller.updateParameters({ settings: state.settings });
    },
    onDirtyChange: (dirty) => {
      ($('btn-apply') as HTMLButtonElement).disabled = !dirty;
    },
    onModeChange: (mode) => {
      updateModeBadge(mode);
      controller.updateParameters({ settings: { mode } });
    },
  });
  startRun();
});

controller.on('progress', (phase, fraction) => {
  const overlay = $('overlay');
  if (phase === 'loading') {
    overlay.hidden = fraction >= 1 && status !== 'loading' ? overlay.hidden : false;
    $('overlay-text').textContent = 'Loading the WebAssembly engine…';
  } else {
    overlay.hidden = false;
    const eq = form?.current().experiment.simulation.initialization.equilibration_mcs ?? 0;
    $('overlay-text').textContent = `Equilibrating the homotypic aggregate (${eq} MCS)… ${(100 * fraction).toFixed(0)} %`;
  }
  ($('overlay-progress') as HTMLProgressElement).value = fraction;
});

controller.on('ready', () => {
  $('overlay').hidden = true;
});

controller.on('status', (next, mcs) => {
  setStatus(next, mcs);
});

controller.on('frame', (frame: FramePayload) => {
  renderer.setFrame(frame);
  stats.updateFrame(frame);
  $('clock').textContent = frame.initializing ? 'equilibrating…' : `t = ${frame.mcs.toFixed(frame.mcs % 1 === 0 ? 0 : 2)} MCS`;
  $('clock').dataset.mcs = String(frame.mcs);
  if (!frame.initializing) setStatus(status, frame.mcs);
  // Acknowledge after the browser has painted, so frames never queue up.
  requestAnimationFrame(() => {
    controller.ackFrame();
  });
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
  showError(command === 'INITIALIZE' || command === 'RESET' ? `Invalid configuration — ${message}` : message);
  if (command === null) setStatus('error');
});

window.addEventListener('beforeunload', () => {
  controller.dispose();
});
