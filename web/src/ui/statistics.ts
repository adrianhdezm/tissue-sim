/** Right-hand live statistics panel. */

import type { FramePayload, Measurements } from '../simulation/protocol';

const fmt = {
  int: (v: number): string => Math.round(v).toLocaleString('en-US'),
  fixed: (v: number, d: number): string => v.toFixed(d),
  rate: (v: number): string => (v >= 1e6 ? `${(v / 1e6).toFixed(1)} M/s` : v >= 1e3 ? `${(v / 1e3).toFixed(1)} k/s` : `${v.toFixed(0)} /s`),
  time: (s: number): string => {
    const m = Math.floor(s / 60);
    return m > 0 ? `${m} min ${(s % 60).toFixed(0).padStart(2, '0')} s` : `${s.toFixed(1)} s`;
  },
};

interface Row {
  key: string;
  label: string;
  title: string;
}

const ROWS: Row[] = [
  { key: 'mcs', label: 'Monte Carlo time', title: 'MCS since the start of the run (1 MCS = attempts per site × sites)' },
  { key: 'energy', label: 'Total energy H', title: 'Adhesion + area-constraint energy of the raw state' },
  { key: 'cells', label: 'Active cells', title: 'Cells occupying at least one site (dark / light)' },
  { key: 'area', label: 'Mean cell area', title: 'Mean area of active cells, in sites (target A)' },
  { key: 'acceptance', label: 'Acceptance rate', title: 'Accepted / attempted copies since the previous frame' },
  { key: 'speed', label: 'Attempts per second', title: 'Copy attempts per wall-clock second' },
  { key: 'elapsed', label: 'Compute time', title: 'Wall-clock time spent in the engine since t = 0' },
  { key: 'hash', label: 'State digest', title: 'FNV-1a digest of lattice and counters; equal digests ⇒ identical states' },
];

const FRACTIONS: { key: keyof Measurements; label: string; swatch: string }[] = [
  { key: 'fraction_dark_dark', label: 'dark–dark', swatch: 'sw-dark' },
  { key: 'fraction_light_light', label: 'light–light', swatch: 'sw-light' },
  { key: 'fraction_dark_light', label: 'dark–light', swatch: 'sw-hetero' },
  { key: 'fraction_dark_medium', label: 'dark–medium', swatch: 'sw-dark' },
  { key: 'fraction_light_medium', label: 'light–medium', swatch: 'sw-light' },
];

export class StatisticsPanel {
  private readonly values = new Map<string, HTMLElement>();
  private readonly fractions = new Map<string, { value: HTMLElement; bar: HTMLElement }>();
  private readonly fractionSource: HTMLElement;
  private last: { attempts: number; accepted: number } | null = null;

  constructor(root: HTMLElement) {
    root.innerHTML = '<h2>Live statistics</h2>';
    const dl = document.createElement('dl');
    dl.className = 'stats';
    for (const row of ROWS) {
      const dt = document.createElement('dt');
      dt.textContent = row.label;
      dt.title = row.title;
      const dd = document.createElement('dd');
      dd.id = `stat-${row.key}`;
      dd.textContent = '—';
      dl.append(dt, dd);
      this.values.set(row.key, dd);
    }
    root.appendChild(dl);

    const h = document.createElement('h2');
    h.textContent = 'Boundary fractions';
    root.appendChild(h);
    this.fractionSource = document.createElement('p');
    this.fractionSource.className = 'muted';
    this.fractionSource.textContent = 'Fraction of total boundary length.';
    root.appendChild(this.fractionSource);
    const list = document.createElement('div');
    list.className = 'fractions';
    for (const f of FRACTIONS) {
      const item = document.createElement('div');
      item.className = 'fraction';
      item.innerHTML = `<span class="swatch ${f.swatch}"></span><span class="fraction-label">${f.label}</span><span class="fraction-value" id="frac-${f.key}">—</span><span class="fraction-bar"><span></span></span>`;
      list.appendChild(item);
      this.fractions.set(f.key, {
        value: item.querySelector('.fraction-value')!,
        bar: item.querySelector<HTMLElement>('.fraction-bar > span')!,
      });
    }
    root.appendChild(list);
  }

  reset(): void {
    this.last = null;
    for (const el of this.values.values()) el.textContent = '—';
    for (const f of this.fractions.values()) {
      f.value.textContent = '—';
      f.bar.style.width = '0';
    }
  }

  updateFrame(frame: FramePayload): void {
    this.set('mcs', frame.initializing ? 'equilibrating' : `${frame.mcs.toFixed(frame.mcs % 1 === 0 ? 0 : 2)} MCS`);
    this.set('speed', fmt.rate(frame.attemptsPerSecond));
    this.set('elapsed', fmt.time(frame.elapsedSeconds));
    this.set('hash', frame.stateHash);
    if (this.last && frame.attempts > this.last.attempts) {
      const rate = (frame.accepted - this.last.accepted) / (frame.attempts - this.last.attempts);
      this.set('acceptance', `${(100 * rate).toFixed(2)} %`);
    } else if (frame.attempts === 0) {
      this.set('acceptance', '—');
    }
    this.last = { attempts: frame.attempts, accepted: frame.accepted };
    const m = frame.measurements;
    if (m) {
      this.set('energy', fmt.int(m.energy_total));
      this.set('cells', `${fmt.int(m.active_cells)} (${fmt.int(m.dark_cells)} / ${fmt.int(m.light_cells)})`);
      this.set('area', fmt.fixed(m.mean_area, 2));
    }
  }

  /** Shows the boundary fractions of the most recent protocol sample. */
  updateSample(sample: Measurements, annealed: boolean): void {
    this.fractionSource.textContent = `At ${sample.mcs.toFixed(0)} MCS, ${annealed ? `after ${sample.annealing_mcs} T = 0 annealing MCS` : 'raw state'}.`;
    for (const f of FRACTIONS) {
      const v = sample[f.key];
      const el = this.fractions.get(f.key)!;
      el.value.textContent = v.toFixed(3);
      el.bar.style.width = `${Math.min(100, 100 * v / 0.6).toFixed(1)}%`;
    }
  }

  private set(key: string, text: string): void {
    const el = this.values.get(key);
    if (el) el.textContent = text;
  }
}
