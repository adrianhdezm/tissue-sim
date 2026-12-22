/** Number formatting shared by the panels, charts and timeline. */

export function formatInt(v: number): string {
  return Math.round(v).toLocaleString('en-US');
}

/** Whole MCS without decimals; fractional times (single attempts) with two. */
export function formatTime(mcs: number): string {
  return Number.isInteger(mcs) ? mcs.toLocaleString('en-US') : mcs.toFixed(2);
}

/** Compact axis label: 1, 10, 100, 1k, 10k. */
export function formatCompact(v: number): string {
  if (v >= 1e6) {
    return `${trim(v / 1e6)}M`;
  }
  if (v >= 1e3) {
    return `${trim(v / 1e3)}k`;
  }
  return trim(v);
}

function trim(v: number): string {
  return Number.isInteger(v) ? String(v) : v.toFixed(1).replace(/\.0$/, '');
}

export function formatPercent(v: number, digits = 1): string {
  return `${(100 * v).toFixed(digits)} %`;
}

export function formatRate(v: number): string {
  if (v >= 1e6) {
    return `${(v / 1e6).toFixed(1)} M/s`;
  }
  if (v >= 1e3) {
    return `${(v / 1e3).toFixed(1)} k/s`;
  }
  return `${v.toFixed(0)} /s`;
}

export function formatDuration(seconds: number): string {
  const m = Math.floor(seconds / 60);
  return m > 0 ? `${m} min ${(seconds % 60).toFixed(0).padStart(2, '0')} s` : `${seconds.toFixed(1)} s`;
}
