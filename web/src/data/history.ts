/** Measurement history, CSV/JSON export and file downloads. */

import type { ExportPayload } from '@/models/simulation.model';
import type { Measurements } from '@/models/project.model';

/** CSV with one row per measurement, columns in engine order. */
export function toCsv(columns: readonly string[], samples: readonly Measurements[]): string {
  const lines = [columns.join(',')];
  for (const sample of samples) {
    const record = sample as unknown as Record<string, number>;
    lines.push(columns.map((c) => formatNumber(record[c])).join(','));
  }
  return `${lines.join('\n')}\n`;
}

function formatNumber(value: number | undefined): string {
  if (value === undefined || !Number.isFinite(value)) {
    return '';
  }
  return String(value);
}

/** Run metadata accompanying an export. */
export function exportMetadata(payload: ExportPayload, appVersion: string): Record<string, unknown> {
  return {
    software: 'TissueSim (web)',
    app_version: appVersion,
    engine_version: payload.engineVersion,
    project: payload.project.name,
    reference: payload.project.reference ?? null,
    seed: payload.project.simulation.seed,
    status: payload.status,
    mcs: payload.mcs,
    statistics: payload.annealingMcs > 0 ? `annealed (${payload.annealingMcs} MCS at T = 0, on a copy)` : 'raw',
    samples: payload.samples.length,
    settings: payload.settings,
    exported_at: new Date().toISOString(),
  };
}

/** File-system friendly version of a project name (same rule as the Rust engine). */
export function slug(name: string): string {
  const s = name
    .trim()
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '-')
    .replace(/^-+|-+$/g, '');
  return s === '' ? 'project' : s;
}

/** Interval acceptance rate between consecutive samples (first sample: cumulative). */
export function intervalAcceptance(samples: readonly Measurements[]): { mcs: number; rate: number }[] {
  const out: { mcs: number; rate: number }[] = [];
  for (let i = 0; i < samples.length; i++) {
    const cur = samples[i]!;
    const prev = samples[i - 1];
    const dAttempts = prev ? cur.attempts - prev.attempts : cur.attempts;
    const dAccepted = prev ? cur.accepted - prev.accepted : cur.accepted;
    if (dAttempts > 0) {
      out.push({ mcs: cur.mcs, rate: dAccepted / dAttempts });
    }
  }
  return out;
}

/** Triggers a browser download of `content`. */
export function download(filename: string, content: Blob | string, mime = 'text/plain'): void {
  const blob = typeof content === 'string' ? new Blob([content], { type: mime }) : content;
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => {
    URL.revokeObjectURL(url);
  }, 1000);
}
