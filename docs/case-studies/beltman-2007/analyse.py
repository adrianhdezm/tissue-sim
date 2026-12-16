#!/usr/bin/env python3
"""Observables of the Beltman et al. (2007) case study from one run of
`examples/beltman_2007.rs`, written as one JSON file.

    python3 analyse.py RUN_DIR OUT.json [--window MIN] [--from MIN] [--to MIN] [--fast]

Units: µm, s (rates per hour, velocities in µm/min). Time 0 is the start of the
measurements (MCS 400). The observables follow the paper's Methods:

* `msd`: mean displacement from the starting position, and mean squared displacement,
  of all T cells against time (Fig. 2A), every 10 s.
* `motility`: the motility coefficient M = ⟨x²⟩/(6t) at 10–25 min and from the slope s
  of the mean displacement against √t over √t ∈ [3, 5] min^½ (M = s²/6, the paper's
  "M = ⟨x⟩²/6t" read off its plot); the persistence time P of Fürth's formula
  ⟨x²⟩ = 6M(t − P(1 − e^(−t/P))) fitted up to 25 min; the mean speed over 10-s steps.
* `angles_space`: the mean angle between the 10-s displacement vectors of every two T
  cells against their distance, in bins of 0.05 cell diameters (6.6 µm) (Fig. 3A).
* `angles_time`: the fixed locations are the T cells' positions at t = 0; every sample
  (cell, time) whose position lies within 3 µm of a location joins it; the mean angle
  between the displacement vectors of every two samples of a location against their
  time difference, in 10-s bins (Fig. 3B).
* `contacts`: durations (10-s histogram, mean, mean of those > 1 min) of the contacts
  that start and end within the window; scanning rates per hour: total contacts that
  start in the window, and distinct partners, per DC and per T cell (Fig. 4). Contacts
  already present at the start of the window are left out of both: they began at an
  unknown time earlier, and counting them would credit a DC with every T cell it
  touches at t = 0 (about 30, i.e. 120 per hour over a 15-min window, even for still
  T cells).
  `contacts` counts a contact while the cells touch through any of the 26
  neighbours, checked every second; `contacts_sampled_10s` checks every 10 s (a
  contact is then the run of samples it covers, and one that covers none is missed);
  `contacts_faces` and `contacts_faces_10s` count face neighbours only.
* `velocity_series`: speeds over 10-s steps of six T cells and their autocorrelation
  over the first 64 points and over all points (Fig. 5B).

`--window` limits the contact and scanning statistics to the first MIN minutes (the
paper's Fig. 4 runs last 15 min). `--from` and `--to` restrict the tracks (and so every
motility and correlation observable) to that part of the run, with time counted from
`--from`; `--fast` skips the correlations and the velocity series.
"""

import csv
import json
import sys
from pathlib import Path

import numpy as np

DIAMETER = 6.6  # µm, a T cell of 150 µm³
STEP = 10  # s between track samples


def load_tracks(run):
    t, ids, kinds, pos = [], [], [], []
    with open(run / "tracks.csv") as f:
        r = csv.reader(f)
        next(r)
        for row in r:
            t.append(int(row[0]))
            ids.append(int(row[1]))
            kinds.append(row[2] == "t")
            pos.append((float(row[3]), float(row[4]), float(row[5])))
    t, ids, kinds, pos = np.array(t), np.array(ids), np.array(kinds), np.array(pos)
    times = np.unique(t)
    cells = np.unique(ids[kinds])
    index = {c: k for k, c in enumerate(cells)}
    p = np.full((len(cells), len(times), 3), np.nan)
    sel = kinds
    rows = np.array([index[c] for c in ids[sel]])
    cols = t[sel] // STEP
    p[rows, cols] = pos[sel]
    return times, cells, p


def msd(times, p):
    d = p - p[:, :1]
    r2 = (d**2).sum(-1)
    r = np.sqrt(r2)
    return {
        "t_s": times.tolist(),
        "mean_displacement": np.nanmean(r, 0).tolist(),
        "mean_squared_displacement": np.nanmean(r2, 0).tolist(),
    }


def motility(times, p, m):
    t_min = times / 60.0
    md = np.array(m["mean_displacement"])
    r2 = np.array(m["mean_squared_displacement"])
    out = {}
    late = (t_min >= 10) & (t_min <= 25)
    if late.any():
        out["M_msd_10_25min"] = float(np.mean(r2[late] / (6 * t_min[late])))
    window = (t_min >= 9) & (t_min <= 25)
    if window.sum() > 2:
        s, c = np.polyfit(np.sqrt(t_min[window]), md[window], 1)
        out["slope_um_per_sqrt_min"] = float(s)
        out["M_slope"] = float(s * s / 6)
    # Fürth: <x²> = 6 M (t − P(1 − exp(−t/P))), least squares over a grid of P.
    fit = (t_min > 0) & (t_min <= 25)
    best = None
    for P in np.linspace(0.05, 15, 600):
        g = t_min[fit] - P * (1 - np.exp(-t_min[fit] / P))
        M = (g @ r2[fit]) / (6 * (g @ g))
        err = ((6 * M * g - r2[fit]) ** 2).sum()
        if best is None or err < best[0]:
            best = (err, P, M)
    out["furth_P_min"] = float(best[1])
    out["furth_M"] = float(best[2])
    step = np.linalg.norm(np.diff(p, axis=1), axis=-1) / STEP * 60
    out["mean_speed_um_per_min"] = float(np.nanmean(step))
    out["speed_percentiles_5_50_95"] = np.nanpercentile(step, [5, 50, 95]).tolist()
    if len(times) > 1:
        k = int(min(len(md) - 1, 25 * 6))
        out["mean_displacement_25min"] = float(md[k])
        # Spread over cells: the paper's curves average 30 labelled cells, so their
        # sampling error is about this / √30.
        r25 = np.linalg.norm(p[:, k] - p[:, 0], axis=-1)
        out["displacement_25min_sd_cells"] = float(np.nanstd(r25))
    return out


def min_image(d, box=100.0):
    return d - box * np.round(d / box)


def angles_space(p, every=6, max_diam=10.0, bin_diam=0.05):
    n_bins = int(max_diam / bin_diam)
    s = np.zeros(n_bins)
    c = np.zeros(n_bins)
    for k in range(1, p.shape[1], every):
        x = p[:, k]
        v = p[:, k] - p[:, k - 1]
        ok = ~np.isnan(x).any(1)
        x, v = x[ok], v[ok]
        norm = np.linalg.norm(v, axis=1)
        good = norm > 0
        x, v = x[good], v[good] / norm[good, None]
        i, j = np.triu_indices(len(x), 1)
        for lo in range(0, len(i), 2_000_000):
            a, b = i[lo:lo + 2_000_000], j[lo:lo + 2_000_000]
            dist = np.linalg.norm(min_image(x[a] - x[b]), axis=1) / DIAMETER
            cos = np.clip((v[a] * v[b]).sum(1), -1, 1)
            ang = np.degrees(np.arccos(cos))
            bins = (dist / bin_diam).astype(int)
            keep = bins < n_bins
            s += np.bincount(bins[keep], ang[keep], n_bins)
            c += np.bincount(bins[keep], minlength=n_bins)
    with np.errstate(invalid="ignore"):
        mean = s / c
    return {
        "distance_diam": ((np.arange(n_bins) + 0.5) * bin_diam).tolist(),
        "angle_deg": [None if np.isnan(v) else float(v) for v in mean],
        "pairs": c.tolist(),
    }


def angles_time(p, radius=3.0, max_lag_s=900):
    n_lag = max_lag_s // STEP + 1
    s = np.zeros(n_lag)
    c = np.zeros(n_lag)
    locations = p[:, 0]
    n_t = p.shape[1]
    samples_x = p[:, 1:].reshape(-1, 3)
    v = (p[:, 1:] - p[:, :-1]).reshape(-1, 3)
    tt = np.tile(np.arange(1, n_t), p.shape[0])
    ok = ~np.isnan(samples_x).any(1) & (np.linalg.norm(v, axis=1) > 0)
    samples_x, v, tt = samples_x[ok], v[ok], tt[ok]
    v = v / np.linalg.norm(v, axis=1)[:, None]
    wrapped = np.mod(samples_x, 100.0)
    for loc in np.mod(locations[~np.isnan(locations).any(1)], 100.0):
        near = np.linalg.norm(min_image(wrapped - loc), axis=1) < radius
        idx = np.nonzero(near)[0]
        if len(idx) < 2:
            continue
        i, j = np.triu_indices(len(idx), 1)
        a, b = idx[i], idx[j]
        lag = np.abs(tt[a] - tt[b])
        keep = lag < n_lag
        cos = np.clip((v[a[keep]] * v[b[keep]]).sum(1), -1, 1)
        s += np.bincount(lag[keep], np.degrees(np.arccos(cos)), n_lag)
        c += np.bincount(lag[keep], minlength=n_lag)
    with np.errstate(invalid="ignore"):
        mean = s / c
    return {
        "lag_s": (np.arange(n_lag) * STEP).tolist(),
        "angle_deg": [None if np.isnan(x) else float(x) for x in mean],
        "pairs": c.tolist(),
    }


def contacts(run, window_s, n_dc, n_t, sample=1, name="contacts.csv"):
    rows = []
    if not (run / name).exists():
        return None
    with open(run / name) as f:
        r = csv.reader(f)
        next(r)
        for row in r:
            rows.append(tuple(int(x) for x in row))
    a = np.array(rows, dtype=np.int64).reshape(-1, 5)
    dc, t, start, end, cens = a.T
    if sample > 1:
        # Seen only at multiples of `sample` s: a contact is the run of samples it
        # covers; one that covers none is missed.
        first = -(-start // sample) * sample
        last = (end - 1) // sample * sample
        seen = first <= last
        dc, t, start, end, cens = dc[seen], t[seen], first[seen], last[seen] + sample, cens[seen]
    # Scans are the contacts that begin within the window: a contact already present at
    # its start (t = 0) began earlier, at an unknown time, and is not counted.
    inside = (start > 0) & (start < window_s)
    hours = window_s / 3600.0
    out = {}
    out["contacts"] = int(inside.sum())
    out["dc_total_per_h"] = float(inside.sum() / n_dc / hours)
    out["t_total_per_h"] = float(inside.sum() / n_t / hours)
    pairs = np.unique(np.stack([dc[inside], t[inside]], 1), axis=0)
    out["dc_unique_per_h"] = float(len(pairs) / n_dc / hours)
    out["t_unique_per_h"] = float(len(pairs) / n_t / hours)
    done = inside & (cens == 0) & (end <= window_s)
    dur = (end - start)[done]
    out["duration_mean_min"] = float(dur.mean() / 60) if len(dur) else None
    long = dur[dur > 60]
    out["duration_mean_over_1min_min"] = float(long.mean() / 60) if len(long) else None
    out["duration_max_min"] = float(dur.max() / 60) if len(dur) else None
    hist, _ = np.histogram(dur, bins=np.arange(0, 610, 10))
    out["duration_hist_10s"] = hist.tolist()
    return out


def velocity_series(times, p, n=6):
    out = []
    v = np.linalg.norm(np.diff(p, axis=1), axis=-1) / STEP * 60
    for k in range(n):
        series = v[k]
        series = series[~np.isnan(series)]

        def acf(x):
            x = x - x.mean()
            full = np.correlate(x, x, "full")[len(x) - 1:]
            return (full / full[0]).tolist()

        out.append({
            "speed": series.tolist(),
            "acf_64": acf(series[:64]),
            "acf_all": acf(series),
        })
    return out


def main():
    run, out = Path(sys.argv[1]), Path(sys.argv[2])
    window_min = None
    if "--window" in sys.argv:
        window_min = float(sys.argv[sys.argv.index("--window") + 1])
    info = json.loads((run / "run.json").read_text())
    times, cells, p = load_tracks(run)

    def option(name):
        return float(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else None

    lo, hi = option("--from"), option("--to")
    if lo is not None or hi is not None:
        keep = (times >= (lo or 0) * 60) & (times <= (hi if hi is not None else 1e9) * 60)
        p = p[:, keep]
        times = times[keep] - times[keep][0]
    m = msd(times, p)
    result = {
        "run": info["name"],
        "seed": info["seed"],
        "t_cells": info["t_cells"],
        "dcs": info["dcs"],
        "duration_min": float(times[-1] / 60),
        "track_window_min": [option("--from"), option("--to")],
        "msd": m,
        "motility": motility(times, p, m),
    }
    surface = np.genfromtxt(run / "dc_surface.csv", delimiter=",", names=True)
    result["dc_contact"] = {
        "t_cells_per_dc": float(surface["t_cells_per_dc"].mean()),
        "surface_fraction_t": float(surface["surface_fraction_t"].mean()),
        "dc_surface": float(surface["dc_surface"].mean()),
    }
    window_s = int((window_min or times[-1] / 60) * 60)
    result["contacts"] = contacts(run, window_s, info["dcs"], info["t_cells"])
    result["contacts_sampled_10s"] = contacts(run, window_s, info["dcs"], info["t_cells"], 10)
    faces = "contacts_faces.csv"
    result["contacts_faces"] = contacts(run, window_s, info["dcs"], info["t_cells"], 1, faces)
    result["contacts_faces_10s"] = contacts(run, window_s, info["dcs"], info["t_cells"], 10, faces)
    result["contacts"]["window_min"] = window_s / 60
    if "--fast" not in sys.argv:
        result["angles_space"] = angles_space(p)
        result["angles_time"] = angles_time(p)
        result["velocity_series"] = velocity_series(times, p)
    out.write_text(json.dumps(result))
    mo = result["motility"]
    c = result["contacts"]
    print(
        f"{info['name']} seed {info['seed']}: speed {mo['mean_speed_um_per_min']:.1f} µm/min, "
        f"M(slope) {mo.get('M_slope', float('nan')):.0f}, M(msd) {mo.get('M_msd_10_25min', float('nan')):.0f}, "
        f"P {mo['furth_P_min']:.1f} min, disp(25 min) {mo.get('mean_displacement_25min', float('nan')):.0f} µm; "
        f"contacts {c['duration_mean_min']:.2f} min, DC {c['dc_total_per_h']:.0f}/{c['dc_unique_per_h']:.0f} /h, "
        f"T {c['t_total_per_h']:.0f}/{c['t_unique_per_h']:.0f} /h, "
        f"{result['dc_contact']['t_cells_per_dc']:.0f} T/DC, {result['dc_contact']['surface_fraction_t']:.2f} of DC surface"
    )


if __name__ == "__main__":
    main()
