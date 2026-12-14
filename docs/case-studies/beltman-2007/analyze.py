#!/usr/bin/env python3
"""Observables and figures of the Beltman et al. (2007) case study.

Reads the run directories written by `examples/beltman_2007.rs` (tracks.csv,
contacts.csv, dcs.csv, *.tsnap) and writes, into OUT_DIR:

* figures/fig1.png       — Fig. 1c–f: tracks, mean displacement, velocities, contact
                           durations without antigen;
* figures/fig2.png       — Fig. 2a: turning angles without antigen;
* figures/fig3ab.png,
  figures/fig3cd.png     — Fig. 3a–d: the four combinations of stop signals and adhesion;
* figures/fig4ab.png,
  figures/fig4c.png      — Fig. 4a–c: retraction speed, length of the measurement window,
                           contact and intercontact times over 2.5 days;
* figures/fig4ab-vs-paper.png — Fig. 4a, b next to the paper's curves, traced from its
                           figure into data/paper_fig4ab.csv by digitize_fig4.py;
* figures/snapshots.png  — Fig. 1a–b: antigen-bearing DCs in 3D, and a top view of
                           specific T cells and antigen-bearing DCs;
* figures/summary.md     — every number compared with the paper;
* data/*.csv             — the curves of the figures.

    python3 analyze.py OUT_DIR RUNS_DIR

RUNS_DIR holds one directory per run, named as in the case study's README
(no-antigen, adhesion, stop, stop-adhesion-600, stop-adhesion-500,
stop-adhesion-600-slow, stop-adhesion-500-slow, and the Fig. 4 runs with seeds 2 and
3 as NAME-seed2, NAME-seed3); missing and unfinished runs are skipped.
Needs numpy and matplotlib.
"""

import csv
import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

START = 5000  # MCS of time 00:00
HOUR = 3600

# The paper's numbers (Figs. 1-4 and their legends; curve values read by eye are
# marked ~ in summary.md).
PAPER = {
    "velocity": {"no-antigen": 10.1, "adhesion": 10.4, "stop": 7.7, "stop-adhesion-600": 3.4},
    "angle": {"no-antigen": 28.7, "adhesion": 28.5, "stop": 46.9, "stop-adhesion-600": 79.8},
    "cos_no_antigen": 0.82,
    # Fig. 4a: percentage of contacts lasting 60 min, 1-h and 10-h windows (read by eye).
    "remaining_60": {
        ("stop-adhesion-500", "1h"): 40, ("stop-adhesion-500-slow", "1h"): 78,
        ("stop-adhesion-500", "10h"): 24, ("stop-adhesion-500-slow", "10h"): 38,
        ("stop-adhesion-600", "1h"): 89, ("stop-adhesion-600-slow", "1h"): 96,
        ("stop-adhesion-600", "10h"): 22, ("stop-adhesion-600-slow", "10h"): 43,
    },
    # Fig. 4b: percentage lasting 600 min in the 10-h window (read by eye).
    "remaining_600": {
        "stop-adhesion-500": 0, "stop-adhesion-500-slow": 6,
        "stop-adhesion-600": 4, "stop-adhesion-600-slow": 26,
    },
    "contact_mean_min": 80.0,
    "intercontact_mean_min": 38.3,
}

COLOURS = {
    "no-antigen": "black",
    "adhesion": "#d62728",
    "stop": "#2ca02c",
    "stop-adhesion-600": "#3b3bb3",
}
LABELS = {
    "no-antigen": "no stop signal, weak adhesion (γ = −2)",
    "adhesion": "no stop signal, strong adhesion (γ = −800)",
    "stop": "stop signal, weak adhesion (γ = −2)",
    "stop-adhesion-600": "stop signal, strong adhesion (γ = −600)",
}


# ------------------------------------------------------------------ reading


def read_tracks(run, types=("st",), window=(START, START + HOUR)):
    """Positions per cell, {id: (t array, xyz array)}, within the window (inclusive)."""
    cells = {}
    with open(run / "tracks.csv") as f:
        for row in csv.DictReader(f):
            t = int(row["t"])
            if t < window[0] or t > window[1] or row["type"] not in types:
                continue
            cells.setdefault(int(row["id"]), []).append(
                (t, float(row["x"]), float(row["y"]), float(row["z"]))
            )
    out = {}
    for cid, rows in cells.items():
        a = np.array(sorted(rows))
        out[cid] = (a[:, 0].astype(int), a[:, 1:])
    return out


def read_contacts(run, ttypes=("st",), dctypes=("agdc",)):
    """Contact episodes (tcell, dc, start, end); end = None while still in contact."""
    eps = []
    with open(run / "contacts.csv") as f:
        for row in csv.DictReader(f):
            if row["ttype"] in ttypes and row["dctype"] in dctypes:
                end = int(row["end"])
                eps.append((int(row["tcell"]), int(row["dc"]), int(row["start"]),
                            None if end < 0 else end))
    return eps


def run_end(run):
    done = run / "done.json"
    if done.exists():
        return json.loads(done.read_text())["until_mcs"]
    return None


# ------------------------------------------------------------------ observables


def velocities(tracks):
    """Speeds over 10-s intervals (µm/min)."""
    v = []
    for t, p in tracks.values():
        ok = np.diff(t) == 10
        d = np.linalg.norm(np.diff(p, axis=0), axis=1)[ok]
        v.extend(d / 10.0 * 60.0)
    return np.array(v)


def turning_angles(tracks):
    """Angles (degrees) between successive 20-s displacements."""
    out = []
    for t, p in tracks.values():
        keep = (t - t[0]) % 20 == 0
        t2, p2 = t[keep], p[keep]
        if len(t2) < 3:
            continue
        d = np.diff(p2, axis=0)
        ok = np.diff(t2) == 20
        for k in range(len(d) - 1):
            if not (ok[k] and ok[k + 1]):
                continue
            a, b = d[k], d[k + 1]
            na, nb = np.linalg.norm(a), np.linalg.norm(b)
            if na == 0 or nb == 0:
                continue
            c = np.clip(np.dot(a, b) / (na * nb), -1, 1)
            out.append(math.degrees(math.acos(c)))
    return np.array(out)


def mean_displacement(tracks, max_lag=960):
    """Mean |x(t0 + τ) − x(t0)| and mean square over cells and all t0, τ in 10-s steps."""
    lags = np.arange(0, max_lag + 1, 10)
    md, msd = [], []
    for lag in lags:
        ds = []
        for t, p in tracks.values():
            k = lag // 10
            if k >= len(t):
                continue
            ok = (t[k:] - t[:len(t) - k]) == lag
            ds.append(np.linalg.norm(p[k:] - p[:len(p) - k], axis=1)[ok])
        d = np.concatenate(ds) if ds else np.array([0.0])
        md.append(d.mean())
        msd.append((d ** 2).mean())
    return lags, np.array(md), np.array(msd)


def motility_coefficient(lags, msd, fit=(300, 960)):
    """M = slope of the mean square displacement / 6 (µm²/min), over the fit range (s)."""
    sel = (lags >= fit[0]) & (lags <= fit[1])
    slope = np.polyfit(lags[sel] / 60.0, msd[sel], 1)[0]
    return slope / 6.0


def window_durations(eps, w0, w1):
    """Contact durations (MCS) observed in the window [w0, w1]: episodes that start and
    end inside it, plus those that last the whole window (counted as its length)."""
    out = []
    for _, _, s, e in eps:
        e_ = e if e is not None else math.inf
        if s > w0 and e_ <= w1:
            out.append(e_ - s)
        elif s <= w0 and e_ > w1:
            out.append(w1 - w0)
    return np.array(out, dtype=float)


def remaining(durations, grid):
    """Percentage of contacts lasting at least each duration of the grid (MCS); a contact
    over the whole window counts at the window's length."""
    if len(durations) == 0:
        return np.full(len(grid), np.nan)
    return np.array([100.0 * np.mean(durations >= g) for g in grid])


def intercontact(eps, w0, w1):
    """Times (MCS) a T cell spends without any contact between two contacts."""
    by_cell = {}
    for tc, _, s, e in eps:
        by_cell.setdefault(tc, []).append((s, e if e is not None else math.inf))
    gaps = []
    for spans in by_cell.values():
        spans.sort()
        merged = []
        for s, e in spans:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        for a, b in zip(merged, merged[1:]):
            if a[1] > w0 and b[0] <= w1:
                gaps.append(b[0] - a[1])
    return np.array(gaps, dtype=float)


def same_dc_share(eps, w0, w1):
    """Share of a T cell's consecutive contacts (gaps inside [w0, w1]) whose second
    contact is with the same DC as the first."""
    by_cell = {}
    for tc, dc, s, e in eps:
        by_cell.setdefault(tc, []).append((s, e if e is not None else math.inf, dc))
    same = total = 0
    for spans in by_cell.values():
        spans.sort()
        for (s0, e0, d0), (s1, e1, d1) in zip(spans, spans[1:]):
            if e0 <= s1 and e0 > w0 and s1 <= w1:
                total += 1
                same += d0 == d1
    return same / max(total, 1)


AGE_BINS_MIN = [0, 15, 60, 120, 240, 480, 960, 1920]


def end_rates(eps, w0, w1):
    """Rate (per hour) at which contacts of each age end: endings in an age bin over the
    contact time spent in it, for contacts that start inside [w0, w1] (those still going at
    w1 are censored)."""
    edges = np.array(AGE_BINS_MIN, dtype=float) * 60
    exposure = np.zeros(len(edges) - 1)
    ends = np.zeros(len(edges) - 1)
    for _, _, s, e in eps:
        if s <= w0 or s > w1:
            continue
        age = (min(e, w1) if e is not None else w1) - s
        for k in range(len(edges) - 1):
            exposure[k] += max(0.0, min(age, edges[k + 1]) - edges[k])
        if e is not None and e <= w1:
            k = np.searchsorted(edges, age, side="right") - 1
            if k < len(ends):
                ends[k] += 1
    return ends, exposure / 3600


def long_run_details(eps, w0, w1):
    """Tables of the long run: the rate at which contacts end by age, and the Fig. 4a, b
    percentages in consecutive 10-h windows."""
    ends, hours = end_rates(eps, w0, w1)
    rows = []
    for k in range(len(ends)):
        a, b = AGE_BINS_MIN[k], AGE_BINS_MIN[k + 1]
        span = f"{a}–{b} min" if b <= 60 else f"{a // 60}–{b // 60} h"
        rate = ends[k] / hours[k] if hours[k] > 0 else float("nan")
        rows.append(f"| {span} | {rate:.2f} | {int(ends[k])} | {hours[k]:.0f} |")
    out = ["Rate at which contacts end, by their age (contacts that start after 00:00; a "
           "constant rate r per hour gives a mean contact time of 60/r min):", "",
           "| Age of the contact | Ends per hour | Endings | Contact time (h) |",
           "|---|---|---|---|", *rows, ""]
    rows = []
    t = w0
    while t + 10 * HOUR <= w1:
        d1 = window_durations(eps, t, t + HOUR)
        d10 = window_durations(eps, t, t + 10 * HOUR)
        h = (t - w0) // HOUR
        rows.append(f"| {h:02d}:00–{h + 10:02d}:00 | {100 * np.mean(d1 >= HOUR):.0f}% "
                    f"| {100 * np.mean(d10 >= HOUR):.0f}% | {100 * np.mean(d10 >= 10 * HOUR):.0f}% "
                    f"| {len(d1)}, {len(d10)} |")
        t += 10 * HOUR
    out += ["The Fig. 4a, b percentages of the same run in consecutive 10-h windows (paper, "
            "from 00:00: 78%, 38%, 6%):", "",
            "| Window | 1 h: 60 min | 10 h: 60 min | 10 h: 600 min | n (1 h, 10 h) |",
            "|---|---|---|---|---|", *rows, ""]
    return out


# ------------------------------------------------------------------ figures


def expected_random(bins):
    """Distribution of the angle between two random directions in 3D: sin(θ)/2."""
    lo, hi = np.radians(bins[:-1]), np.radians(bins[1:])
    return (np.cos(lo) - np.cos(hi)) / 2.0


def hist(ax, values, bins, colour, mean=None, unit=""):
    w = np.ones_like(values) / max(len(values), 1)
    ax.hist(values, bins=bins, weights=w, histtype="step", color=colour, lw=1.2)
    if mean is not None:
        h, _ = np.histogram(values, bins=bins, weights=w)
        k = min(np.searchsorted(bins, mean) - 1, len(h) - 1)
        ax.annotate("", xy=(mean, h[k]), xytext=(mean, h[k] + 0.25 * max(h.max(), 1e-9)),
                    arrowprops=dict(arrowstyle="->", color=colour))


def write_csv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def main():
    out, runs_dir = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    data = out / "data"
    figs = out / "figures"
    figs.mkdir(parents=True, exist_ok=True)
    # Finished runs only: open contacts are written at the end of a run.
    runs = {p.name: p for p in sorted(runs_dir.iterdir()) if (p / "done.json").exists()}
    lines = ["# Beltman et al. (2007): results of the reproduction", ""]
    vbins = np.arange(0, 41, 1.0)
    abins = np.arange(0, 181, 5.0)

    # ---------------------------------------------------------- Fig. 1 and 2a
    if "no-antigen" in runs:
        run = runs["no-antigen"]
        all_t = read_tracks(run, types=("nst", "st"))
        st = read_tracks(run, types=("st",))
        v = velocities(all_t)
        ang = turning_angles(all_t)
        lags, md, msd = mean_displacement(all_t)
        m = motility_coefficient(lags, msd)
        eps = read_contacts(run, ("nst", "st"), ("dc", "agdc"))
        dur = window_durations(eps, START, START + HOUR)
        grid = np.arange(0, 15 * 60 + 1, 20)
        rem = remaining(dur, grid)
        fig, axs = plt.subplots(2, 2, figsize=(10, 8))
        ax = axs[0, 0]
        for k, (t, p) in enumerate(list(all_t.values())[:40]):
            ax.plot(p[:, 0] - p[0, 0], p[:, 1] - p[0, 1], lw=0.8)
        ax.set_aspect("equal")
        ax.set_xlim(-200, 200)
        ax.set_ylim(-200, 200)
        ax.set_title("c  60-min tracks (xy), 40 T cells")
        ax.set_xlabel("µm")
        ax = axs[0, 1]
        ax.plot(np.sqrt(lags / 60.0), md, color="black")
        ax.set_xlabel("square root of time (min$^{1/2}$)")
        ax.set_ylabel("mean displacement (µm)")
        ax.set_xlim(0, 4)
        ax.set_ylim(0, 100)
        ax.set_title(f"d  mean displacement (M = {m:.0f} µm²/min)")
        ax = axs[1, 0]
        hist(ax, v, vbins, "#b22222", v.mean())
        ax.set_xlabel("velocity (µm/min)")
        ax.set_ylabel("relative frequency")
        ax.set_title(f"e  velocities: mean {v.mean():.1f} µm/min (paper 10.1)")
        ax = axs[1, 1]
        ax.plot(grid / 60.0, rem, color="black")
        ax.set_xlabel("contact time (min)")
        ax.set_ylabel("remaining contacts (%)")
        ax.set_ylim(0, 100)
        ax.set_xlim(0, 15)
        ax.set_title(f"f  T cell–DC contacts (n = {len(dur)})")
        fig.tight_layout()
        fig.savefig(figs / "fig1.png", dpi=120)
        plt.close(fig)
        write_csv(data / "fig1d_displacement.csv", ["lag_s", "mean_displacement_um", "msd_um2"],
                  zip(lags, md.round(4), msd.round(3)))
        write_csv(data / "fig1f_remaining.csv", ["contact_time_s", "remaining_percent"],
                  zip(grid, rem.round(3)))

        fig, ax = plt.subplots(figsize=(5, 4))
        hist(ax, ang, abins, "black", ang.mean())
        ax.plot((abins[:-1] + abins[1:]) / 2, expected_random(abins), "k--", lw=1)
        ax.set_xlabel("turning angle (deg)")
        ax.set_ylabel("relative frequency")
        cosm = np.mean(np.cos(np.radians(ang)))
        ax.set_title(f"in silico: mean {ang.mean():.1f}° (paper 28.7°), ⟨cos⟩ {cosm:.2f}")
        fig.tight_layout()
        fig.savefig(figs / "fig2.png", dpi=120)
        plt.close(fig)

        long = max((d for d in dur), default=0) / 60
        lines += [
            "## Without antigen (Figs. 1 and 2a)", "",
            "All 3530 T cells over the first hour after 00:00.", "",
            "| Observable | Paper | Here |", "|---|---|---|",
            f"| Mean velocity (µm/min) | 10.1 | {v.mean():.1f} |",
            f"| Mean turning angle (20 s) | 28.7° | {ang.mean():.1f}° |",
            f"| Mean cos of the turning angle | 0.82 | {cosm:.2f} |",
            f"| Mean displacement after 16 min (µm) | ~70 | {md[-1]:.0f} |",
            f"| Motility coefficient (µm²/min, 5–16 min) | — | {m:.0f} |",
            f"| T cell–DC contacts left after 5 min | ~1% | {remaining(dur, [300])[0]:.1f}% |",
            f"| Longest T cell–DC contact (min) | ~10 | {long:.1f} |",
            f"| Specific T cells: mean velocity (µm/min) | 10.1 | {velocities(st).mean():.1f} |",
            "",
        ]

    # ---------------------------------------------------------- Fig. 3
    fig3 = [k for k in COLOURS if k in runs]
    if fig3:
        fig, axs = plt.subplots(len(fig3), 2, figsize=(10, 2.6 * len(fig3)), squeeze=False)
        fig_a, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10, 4))
        lines += ["## Stop signals and adhesion (Fig. 3)", "",
                  "The 30 specific T cells over the first hour after 00:00; contacts with "
                  "antigen-bearing DCs.", "",
                  "| Run | Mean velocity (paper) | Mean turning angle (paper) | M (µm²/min) |"
                  " Contacts left after 30 min | 60 min |",
                  "|---|---|---|---|---|---|"]
        for row, name in enumerate(fig3):
            run = runs[name]
            tr = read_tracks(run, types=("st",))
            v = velocities(tr)
            ang = turning_angles(tr)
            lags, md, msd = mean_displacement(tr)
            m = motility_coefficient(lags, msd)
            eps = read_contacts(run)
            dur = window_durations(eps, START, START + HOUR)
            grid = np.arange(0, HOUR + 1, 20)
            rem = remaining(dur, grid)
            c = COLOURS[name]
            ax_a.plot(np.sqrt(lags / 60.0), md, color=c, label=LABELS[name])
            ax_b.plot(grid / 60.0, rem, color=c)
            hist(axs[row, 0], v, vbins, c, v.mean())
            axs[row, 0].set_title(f"c  {v.mean():.1f} µm/min (paper {PAPER['velocity'][name]})",
                                  fontsize=9)
            hist(axs[row, 1], ang, abins, c, ang.mean())
            axs[row, 1].plot((abins[:-1] + abins[1:]) / 2, expected_random(abins), "k--", lw=1)
            axs[row, 1].set_title(f"d  {ang.mean():.1f}° (paper {PAPER['angle'][name]}°)",
                                  fontsize=9)
            write_csv(data / f"fig3_{name}.csv", ["contact_time_s", "remaining_percent"],
                      zip(grid, rem.round(3)))
            lines.append(
                f"| {name} | {v.mean():.1f} ({PAPER['velocity'][name]}) | {ang.mean():.1f}°"
                f" ({PAPER['angle'][name]}°) | {m:.0f} | {remaining(dur, [1800])[0]:.0f}%"
                f" | {remaining(dur, [HOUR])[0]:.0f}% (n = {len(dur)}) |")
        axs[-1, 0].set_xlabel("velocity (µm/min)")
        axs[-1, 1].set_xlabel("turning angle (deg)")
        fig.tight_layout()
        fig.savefig(figs / "fig3cd.png", dpi=120)
        plt.close(fig)
        ax_a.set_xlabel("square root of time (min$^{1/2}$)")
        ax_a.set_ylabel("mean displacement (µm)")
        ax_a.set_xlim(0, 4)
        ax_a.set_ylim(0, 100)
        ax_a.legend(fontsize=7)
        ax_a.set_title("a")
        ax_b.set_xlabel("contact time (min)")
        ax_b.set_ylabel("remaining contacts (%)")
        ax_b.set_xlim(0, 60)
        ax_b.set_ylim(0, 100)
        ax_b.set_title("b  specific T cell–agDC contacts")
        fig_a.tight_layout()
        fig_a.savefig(figs / "fig3ab.png", dpi=120)
        plt.close(fig_a)
        lines.append("")

    # ---------------------------------------------------------- Fig. 4
    fig4 = [k for k in ("stop-adhesion-500", "stop-adhesion-600") if k in runs]
    if fig4:
        fig, axs = plt.subplots(2, 2, figsize=(10, 8), squeeze=False)
        ours = {}
        lines += ["## Retraction speed and measurement window (Fig. 4a, b)", "",
                  "Specific T cell–agDC contacts lasting 60 min (percentage), in a 1-h window "
                  "(the first hour after 00:00) and a 10-h window (00:00–10:00); and lasting "
                  "600 min in the 10-h window. Paper values read from Fig. 4 by eye.", "",
                  "| Run | 1 h: 60 min (paper) | 10 h: 60 min (paper) | 10 h: 600 min (paper) |"
                  " n (1 h, 10 h) |", "|---|---|---|---|---|"]
        for col, base in enumerate(fig4):
            for name, style in ((base, "-"), (base + "-slow", "--")):
                if name not in runs:
                    continue
                eps = read_contacts(runs[name])
                end = run_end(runs[name]) or START + HOUR
                d1 = window_durations(eps, START, START + HOUR)
                g1 = np.arange(0, HOUR + 1, 20)
                axs[0, col].plot(g1 / 60, remaining(d1, g1), "r" + style)
                ours[(0, col, "1h", style)] = (g1 / 60, remaining(d1, g1))
                cells = [f"{remaining(d1, [HOUR])[0]:.0f}%"
                         f" ({PAPER['remaining_60'][(name, '1h')]})"]
                n10 = "—"
                if end >= START + 10 * HOUR:
                    d10 = window_durations(eps, START, START + 10 * HOUR)
                    g10 = np.arange(0, 10 * HOUR + 1, 20)
                    r10 = remaining(d10, g10)
                    axs[0, col].plot(g1 / 60, remaining(d10, g1), "b" + style)
                    axs[1, col].plot(g10 / 60, r10, "b" + style)
                    ours[(0, col, "10h", style)] = (g1 / 60, remaining(d10, g1))
                    ours[(1, col, "10h", style)] = (g10 / 60, r10)
                    write_csv(data / f"fig4_{name}_10h.csv", ["contact_time_s", "remaining_percent"],
                              zip(g10, r10.round(3)))
                    cells += [f"{remaining(d10, [HOUR])[0]:.0f}%"
                              f" ({PAPER['remaining_60'][(name, '10h')]})",
                              f"{remaining(d10, [10 * HOUR])[0]:.0f}%"
                              f" ({PAPER['remaining_600'][name]})"]
                    n10 = str(len(d10))
                else:
                    cells += ["—", "—"]
                write_csv(data / f"fig4_{name}_1h.csv", ["contact_time_s", "remaining_percent"],
                          zip(g1, remaining(d1, g1).round(3)))
                lines.append(f"| {name} | " + " | ".join(cells) + f" | {len(d1)}, {n10} |")
            gamma = base.split("-")[-1]
            for r, xmax in ((0, 60), (1, 600)):
                axs[r, col].set_title(f"γ_sT,agDC = −{gamma}")
                axs[r, col].set_xlim(0, xmax)
                axs[r, col].set_ylim(0, 100)
                axs[r, col].set_xlabel("contact time (min)")
                axs[r, col].set_ylabel("remaining contacts (%)")
        # The 1-h value rests on few contacts (the paper's 1-h curves fall in steps of
        # 4-11 %, i.e. 9-27 contacts): the ten consecutive 1-h windows of each 10-h run.
        lines += ["", "The same 60-min percentage in each of the ten consecutive 1-h windows "
                  "of the 10-h runs (00:00–01:00, …, 09:00–10:00), and pooled over them:", "",
                  "| Run | 60 min, per 1-h window | pooled (n) | paper (1 h) |", "|---|---|---|---|"]
        for base in fig4:
            for name in (base, base + "-slow"):
                if name not in runs or (run_end(runs[name]) or 0) < START + 10 * HOUR:
                    continue
                eps = read_contacts(runs[name])
                per, pooled = [], []
                for k in range(10):
                    d = window_durations(eps, START + k * HOUR, START + (k + 1) * HOUR)
                    per.append(f"{remaining(d, [HOUR])[0]:.0f}")
                    pooled.extend(d)
                pooled = np.array(pooled)
                lines.append(f"| {name} | {', '.join(per)} | "
                             f"{remaining(pooled, [HOUR])[0]:.0f}% ({len(pooled)}) | "
                             f"{PAPER['remaining_60'][(name, '1h')]}% |")
        # Seed 1 against seeds 2 and 3 (NAME-seedN): how much one run of 30 specific T
        # cells varies.
        lines += ["", "Seeds 1–3 (60 min in the 1-h window; 60 and 600 min in the 10-h "
                  "window), their mean, and the paper:", "",
                  "| Run | 1 h: 60 min | 10 h: 60 min | 10 h: 600 min | mean (1 h; 10 h) | paper |",
                  "|---|---|---|---|---|---|"]
        for base in fig4:
            for name in (base, base + "-slow"):
                seeds = [runs.get(name)] + [runs.get(f"{name}-seed{k}") for k in (2, 3)]
                seeds = [r for r in seeds if r and (run_end(r) or 0) >= START + 10 * HOUR]
                if len(seeds) < 2:
                    continue
                vals = []
                for r in seeds:
                    eps = read_contacts(r)
                    d1 = window_durations(eps, START, START + HOUR)
                    d10 = window_durations(eps, START, START + 10 * HOUR)
                    vals.append((remaining(d1, [HOUR])[0], *remaining(d10, [HOUR, 10 * HOUR])))
                vals = np.array(vals)
                col = lambda k: ", ".join(f"{v:.0f}" for v in vals[:, k])  # noqa: E731
                m = vals.mean(axis=0)
                lines.append(
                    f"| {name} | {col(0)} | {col(1)} | {col(2)} | "
                    f"{m[0]:.0f}; {m[1]:.0f}, {m[2]:.0f} | "
                    f"{PAPER['remaining_60'][(name, '1h')]}; "
                    f"{PAPER['remaining_60'][(name, '10h')]}, {PAPER['remaining_600'][name]} |")
        fig.suptitle("red: 1-h window, blue: 10-h window; solid: p_retr,sp = 0.1, "
                     "dashed: p_retr,sp = 0.01", fontsize=9)
        fig.tight_layout()
        fig.savefig(figs / "fig4ab.png", dpi=120)
        plt.close(fig)
        lines.append("")
        compare_fig4(figs, ours, [base.split("-")[-1] for base in fig4])

    long_run = runs.get("stop-adhesion-500-slow")
    if long_run is not None and (run_end(long_run) or 0) > START + 10 * HOUR:
        end = run_end(long_run)
        eps = read_contacts(long_run)
        dur = window_durations(eps, START, end) / 60
        gaps = intercontact(eps, START, end) / 60
        fig, axs = plt.subplots(1, 2, figsize=(10, 4))
        b = np.arange(0, 560, 10)
        for ax, x, name, paper in ((axs[0], dur, "contact", 80.0),
                                   (axs[1], gaps, "intercontact", 38.3)):
            w = np.ones_like(x) / max(len(x), 1)
            ax.hist(np.clip(x, 0, 549), bins=b, weights=w, histtype="step", color="black")
            ax.set_xlabel(f"{name} time (min)")
            ax.set_ylabel("relative frequency")
            ax.set_title(f"mean {x.mean():.1f} min (paper {paper}), n = {len(x)}")
        fig.tight_layout()
        fig.savefig(figs / "fig4c.png", dpi=120)
        plt.close(fig)
        hours = (end - START) / 3600
        lines += ["## Contact and intercontact times over a long run (Fig. 4c)", "",
                  f"γ_sT,agDC = −500 with slow retraction, {hours:.1f} h after 00:00.", "",
                  "| Observable | Paper | Here |", "|---|---|---|",
                  f"| Mean contact time (min) | 80.0 | {dur.mean():.1f} (n = {len(dur)}) |",
                  f"| Median contact time (min) | — | {np.median(dur):.1f} |",
                  f"| Contacts shorter than 10 min | ~50% | {100 * np.mean(dur < 10):.0f}% |",
                  f"| Mean intercontact time (min) | 38.3 | {gaps.mean():.1f} (n = {len(gaps)}) |",
                  f"| Contacts longer than 550 min (the end of the paper's axis) | none visible "
                  f"| {100 * np.mean(dur > 550):.1f}% (n = {int(np.sum(dur > 550))}), "
                  f"up to {dur.max():.0f} min |",
                  f"| Mean contact time without them (min) | — | {dur[dur <= 550].mean():.1f} |",
                  f"| Intercontacts shorter than 10 min | ~58% | {100 * np.mean(gaps < 10):.0f}% |",
                  f"| Next contact with the same agDC | — | {100 * same_dc_share(eps, START, end):.0f}% |",
                  ""]
        lines += long_run_details(eps, START, end)

    # ---------------------------------------------------------- DC shapes
    rows = []
    for name, run in runs.items():
        p = run / "dcs.csv"
        if not p.exists():
            continue
        vol, surf = [], []
        with open(p) as f:
            for r in csv.DictReader(f):
                if int(r["t"]) >= START:
                    vol.append(int(r["volume"]))
                    surf.append(int(r["surface"]))
        if vol:
            rows.append(f"| {name} | {np.mean(vol):.0f} | {np.mean(surf):.0f} |")
    if rows:
        lines += ["## Dendritic cells", "",
                  "Surface: face neighbour pairs joining a DC to another cell or the ECM "
                  "(the paper: about 1800 µm², in vivo 1800–2400 µm²).", "",
                  "| Run | Mean volume (µm³) | Mean surface (µm²) |", "|---|---|---|", *rows, ""]

    (figs / "summary.md").write_text("\n".join(lines) + "\n")
    snapshots(figs, runs)


def compare_fig4(figs, ours, gammas):
    """Fig. 4a, b side by side: the paper's curves (data/paper_fig4ab.csv) and ours."""
    path = Path(__file__).resolve().parent / "data" / "paper_fig4ab.csv"
    if not path.exists():
        return
    paper = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            key = (r["panel"], r["gamma"].lstrip("-"), r["window"], r["retraction"])
            paper.setdefault(key, []).append((float(r["t_min"]), float(r["percent"])))
    style = {"normal": "-", "slow": "--"}
    colour = {"1h": "r", "10h": "b"}
    fig, axs = plt.subplots(2, 2 * len(gammas), figsize=(5 * len(gammas), 7), squeeze=False)
    for col, gamma in enumerate(gammas):
        for row, (panel, xmax) in enumerate((("a", 60), ("b", 600))):
            left, right = axs[row, 2 * col], axs[row, 2 * col + 1]
            for (p, g, w, rt), pts in sorted(paper.items()):
                if p == panel and g == gamma:
                    t, v = zip(*([(0.0, 100.0)] + pts))
                    left.plot(t, v, colour[w] + style[rt], lw=1.2)
            for (r, c, w, st), (t, v) in sorted(ours.items()):
                if r == row and c == col:
                    right.plot(t, v, colour[w] + st, lw=1.2)
            for ax, who in ((left, "paper"), (right, "TissueSim")):
                ax.set_title(f"{who}: γ_sT,agDC = −{gamma}", fontsize=10)
                ax.set_xlim(0, xmax)
                ax.set_ylim(0, 100)
                ax.set_xlabel("contact time (min)")
            left.set_ylabel("remaining contacts (%)")
    fig.suptitle("Fig. 4a (top) and 4b (bottom). Red: 1-h window, blue: 10-h window; "
                 "solid: p_retr,sp = 0.1, dashed: p_retr,sp = 0.01.\n"
                 "Paper curves traced from its Fig. 4 (data/paper_fig4ab.csv).", fontsize=9)
    fig.tight_layout()
    fig.savefig(figs / "fig4ab-vs-paper.png", dpi=120)
    plt.close(fig)


def snapshots(out, runs):
    """Fig. 1a-b: the antigen-bearing DCs in 3D (a point cloud of their surface sites),
    and a top view (compressed along z) of specific T cells and antigen-bearing DCs."""
    run = runs.get("stop-adhesion-600") or runs.get("no-antigen")
    if run is None:
        return
    snaps = sorted(run.glob("t*.tsnap"))
    if not snaps:
        return
    raw = snaps[-1].read_bytes()
    raw = raw[raw.index(b"{"):]  # after the magic bytes
    nl = raw.index(b"\n")
    header = json.loads(raw[:nl])
    ids = np.frombuffer(raw[nl + 1:], dtype="<u4")
    w, h, d = header["width"], header["height"], header["depth"]
    types = np.array(header["cell_types"], dtype=np.uint8)
    names = ["medium"] + header["type_names"]
    grid_t = types[ids].reshape(d, h, w)
    code = {n: i for i, n in enumerate(names)}
    ag = grid_t == code["agdc"]
    stc = grid_t == code["st"]
    fig = plt.figure(figsize=(10, 5))
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    surf = ag & ~(np.roll(ag, 1, 0) & np.roll(ag, -1, 0) & np.roll(ag, 1, 1)
                  & np.roll(ag, -1, 1) & np.roll(ag, 1, 2) & np.roll(ag, -1, 2))
    z, y, x = np.nonzero(surf)
    ax.scatter(x, y, z, s=0.3, c="#2ca02c", alpha=0.4)
    ax.set_title(f"a  antigen-bearing DCs at {snaps[-1].stem}")
    ax2 = fig.add_subplot(1, 2, 2)
    img = np.ones((h, w, 3))
    img[ag.any(axis=0)] = [0.2, 0.7, 0.2]
    img[stc.any(axis=0)] = [0.85, 0.1, 0.1]
    ax2.imshow(img, origin="lower")
    ax2.set_title("b  top view: specific T cells (red), agDCs (green)")
    fig.tight_layout()
    fig.savefig(out / "snapshots.png", dpi=120)
    plt.close(fig)


if __name__ == "__main__":
    main()
