/**
 * Scientific plots of measured observables (Plotly). Every point is a measurement sent by
 * the engine; nothing is interpolated or synthesised.
 */

import { intervalAcceptance } from '../data/history';
import type { Measurements } from '../simulation/protocol';

export type TimeAxis = 'log' | 'linear';

export interface Trace {
  name: string;
  x: number[];
  y: number[];
  color: string;
  dash?: 'solid' | 'dot';
  symbol?: 'triangle-up' | 'square' | 'square-open' | 'circle';
}

export interface PlotSpec {
  id: string;
  title: string;
  yTitle: string;
  traces: (samples: readonly Measurements[]) => Trace[];
}

const DARK = '#253e80';
const LIGHT = '#d9931c';
const HETERO = '#b03a2e';
const NEUTRAL = '#444';

function series(samples: readonly Measurements[], key: keyof Measurements): { x: number[]; y: number[] } {
  return { x: samples.map((s) => s.mcs), y: samples.map((s) => s[key]) };
}

export const PLOTS: readonly PlotSpec[] = [
  {
    id: 'energy',
    title: 'Hamiltonian',
    yTitle: 'H',
    traces: (s) => [
      { name: 'total', ...series(s, 'energy_total'), color: NEUTRAL },
      { name: 'adhesion', ...series(s, 'energy_adhesion'), color: DARK, dash: 'dot' },
      { name: 'area', ...series(s, 'energy_area'), color: LIGHT, dash: 'dot' },
    ],
  },
  {
    id: 'internal',
    title: 'Internal boundaries (cell–cell)',
    yTitle: 'fraction of boundary length',
    traces: (s) => [
      { name: 'dark–light', ...series(s, 'fraction_dark_light'), color: HETERO, symbol: 'triangle-up' },
      { name: 'dark–dark', ...series(s, 'fraction_dark_dark'), color: DARK, symbol: 'square' },
      { name: 'light–light', ...series(s, 'fraction_light_light'), color: LIGHT, symbol: 'square-open' },
    ],
  },
  {
    id: 'external',
    title: 'Edge boundaries (cell–medium)',
    yTitle: 'fraction of boundary length',
    traces: (s) => [
      { name: 'dark–medium', ...series(s, 'fraction_dark_medium'), color: DARK, symbol: 'square' },
      { name: 'light–medium', ...series(s, 'fraction_light_medium'), color: LIGHT, symbol: 'square-open' },
    ],
  },
  {
    id: 'area',
    title: 'Mean cell area',
    yTitle: 'sites',
    traces: (s) => [
      { name: 'all cells', ...series(s, 'mean_area'), color: NEUTRAL },
      { name: 'dark', ...series(s, 'mean_area_dark'), color: DARK, dash: 'dot' },
      { name: 'light', ...series(s, 'mean_area_light'), color: LIGHT, dash: 'dot' },
    ],
  },
  {
    id: 'acceptance',
    title: 'Acceptance rate',
    yTitle: 'accepted / attempted',
    traces: (s) => {
      const r = intervalAcceptance(s);
      return [{ name: 'per sampling interval', x: r.map((p) => p.mcs), y: r.map((p) => p.rate), color: NEUTRAL }];
    },
  },
];

/** Drops points that cannot be drawn on the chosen axis (t = 0 on a log axis). */
export function visiblePoints(trace: Trace, axis: TimeAxis): Trace {
  if (axis === 'linear') return trace;
  const x: number[] = [];
  const y: number[] = [];
  trace.x.forEach((t, i) => {
    if (t > 0) {
      x.push(t);
      y.push(trace.y[i]!);
    }
  });
  return { ...trace, x, y };
}

type PlotlyModule = typeof import('plotly.js-dist-min');

/** Grid of plot cards with throttled updates. */
export class PlotPanel {
  private plotly: PlotlyModule | null = null;
  private samples: readonly Measurements[] = [];
  private axis: TimeAxis = 'log';
  private scheduled = false;
  private lastDraw = 0;
  private readonly elements = new Map<string, HTMLElement>();

  constructor(container: HTMLElement) {
    for (const spec of PLOTS) {
      const card = document.createElement('section');
      card.className = 'plot-card';
      card.innerHTML = `<header><h3>${spec.title}</h3><button class="icon-button" type="button" title="Download PNG" aria-label="Download ${spec.title} as PNG">PNG</button></header><div class="plot" data-plot="${spec.id}"></div>`;
      const target = card.querySelector<HTMLElement>('.plot')!;
      card.querySelector('button')!.addEventListener('click', () => {
        void this.exportImage(spec.id);
      });
      this.elements.set(spec.id, target);
      container.appendChild(card);
    }
    void import('plotly.js-dist-min').then((m) => {
      this.plotly = ((m as unknown as { default?: PlotlyModule }).default ?? m);
      this.draw();
    });
  }

  setSamples(samples: readonly Measurements[]): void {
    this.samples = samples;
    this.schedule();
  }

  setAxis(axis: TimeAxis): void {
    this.axis = axis;
    this.draw();
  }

  private schedule(): void {
    if (this.scheduled) return;
    this.scheduled = true;
    const wait = Math.max(0, 400 - (performance.now() - this.lastDraw));
    setTimeout(() => {
      this.scheduled = false;
      this.draw();
    }, wait);
  }

  private draw(): void {
    const plotly = this.plotly;
    if (!plotly) return;
    this.lastDraw = performance.now();
    for (const spec of PLOTS) {
      const el = this.elements.get(spec.id)!;
      const traces = spec.traces(this.samples).map((t) => visiblePoints(t, this.axis));
      const data = traces.map((t) => ({
        type: 'scatter' as const,
        mode: (t.symbol ? 'lines+markers' : 'lines'),
        name: t.name,
        x: t.x,
        y: t.y,
        line: { color: t.color, width: 1.6, dash: t.dash ?? 'solid' },
        marker: { color: t.color, size: 5, symbol: t.symbol ?? 'circle' },
      }));
      const layout = {
        margin: { l: 52, r: 10, t: 30, b: 36 },
        height: 220,
        showlegend: true,
        legend: { orientation: 'h' as const, x: 0, y: 1.02, yanchor: 'bottom' as const, font: { size: 10 } },
        xaxis: {
          type: this.axis,
          title: { text: 'time (MCS)', font: { size: 11 } },
          gridcolor: '#eceae4',
          zeroline: false,
        },
        yaxis: { title: { text: spec.yTitle, font: { size: 11 } }, gridcolor: '#eceae4', zeroline: false },
        paper_bgcolor: 'rgba(0,0,0,0)',
        plot_bgcolor: '#ffffff',
        font: { family: 'Inter, system-ui, sans-serif', size: 11, color: '#2a2a2a' },
        uirevision: `${spec.id}-${this.axis}`,
      };
      void plotly.react(el, data, layout, { displaylogo: false, responsive: true, modeBarButtonsToRemove: ['lasso2d', 'select2d'] });
    }
  }

  private async exportImage(id: string): Promise<void> {
    const el = this.elements.get(id);
    if (!this.plotly || !el) return;
    await this.plotly.downloadImage(el, { format: 'png', filename: `tissuesim-${id}`, width: 900, height: 500 });
  }
}
