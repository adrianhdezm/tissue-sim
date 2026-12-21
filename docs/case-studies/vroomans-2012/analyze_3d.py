#!/usr/bin/env python3
"""Fig. 5C and 5D of Vroomans et al. (2012) from the 3D runs of run-3d.sh:
figures/fig5-rare-3d.png (the runs with fixed DCs) and data/fig5_rare_3d.csv (all runs).

    python3 analyze_3d.py CASE_STUDY_DIR RUNS_DIR
"""
import csv
import glob
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import metrics
import paper

# Initialization period before the tracked T cells enter (MCS after 00:00): the cells
# have grown from their blocks.
AFTER = 600
NAME = re.compile(r"(?:fixed-(?P<fixed>ret|ext)-k(?P<fk>[\d.]+)|(?:k(?P<k>[\d.]+)-)?s(?P<seed>\d+))"
                  r"-(?P<mu>[\d.]+)")


def producer_height(run):
    """The height y of the producing DC at the start and the end (exit at y = 100)."""
    y = [float(r["y"]) for r in metrics._rows(os.path.join(run, "dcs.csv"))
         if r["type"] == "agdc"]
    return y[0], y[-1]


def load(runs):
    """One row per finished run, and its finders' distances (µm) and search times (min)."""
    rows = []
    for done in sorted(glob.glob(os.path.join(runs, "*", "done.json"))):
        run = os.path.dirname(done)
        m = NAME.fullmatch(os.path.basename(run))
        if not m:
            continue
        r = metrics.rare(run, n=100, after=AFTER)
        many = metrics.rare(run, n=5000, after=AFTER)
        t0, t1 = metrics.window(run)
        y0, y1 = producer_height(run)
        rows.append({
            "dcs": "fixed" if m["fixed"] else "free",
            "persistence": "extensions" if m["fixed"] == "ext" else "both",
            "scale": float(m["fk"] or m["k"] or 1), "mu": float(m["mu"]),
            "seed": int(m["seed"] or 1), "hours": (t1 - t0) / 3600,
            "producer_y_start": y0, "producer_y_end": y1,
            "entered_per_h": metrics.entered(run, 1.0),
            "found_pct_100": r["found_pct"], "in_tissue_100": r["in_tissue"],
            "tracked": many["tracked"], "found_pct": many["found_pct"],
            "in_tissue": many["in_tissue"],
            "median_search_min": 60 * float(np.median(many["search_h"])),
            "finders": (many["distance"], 60 * many["search_h"]),
        })
    rows.sort(key=lambda r: (r["dcs"], r["persistence"], r["scale"], r["mu"], r["seed"]))
    return rows


def main():
    here, runs = sys.argv[1], sys.argv[2]
    rows = load(runs)
    fixed = [r for r in rows if r["dcs"] == "fixed"]
    if not fixed:
        sys.exit("no finished runs with fixed DCs")
    os.makedirs(os.path.join(here, "data"), exist_ok=True)
    with open(os.path.join(here, "data", "fig5_rare_3d.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, [k for k in rows[0] if k != "finders"], extrasaction="ignore")
        w.writeheader()
        w.writerows({k: f"{v:.4g}" if isinstance(v, float) else v for k, v in r.items()}
                    for r in rows)

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
    a = ax[0]
    pm = sorted(paper.FOUND_3D)
    a.fill_between(pm, [paper.FOUND_3D_RANGE[m][0] for m in pm],
                   [paper.FOUND_3D_RANGE[m][1] for m in pm], color="0.88",
                   label="paper, range of 10 runs")
    a.plot(pm, [paper.FOUND_3D[m] for m in pm], "--", color="0.35", label="paper, mean")
    for persistence, k, style, colour in (
            ("both", 50, "-o", "#eb6834"), ("extensions", 50, "-^", "#1baf7a"),
            ("both", 1, "-s", "#2a78d6")):
        # μc = 0 is the same at every scale.
        sel = [r for r in fixed if r["persistence"] == persistence
               and (r["scale"] == k or r["mu"] == 0)]
        how = "" if persistence == "both" else ", persistence on extensions only"
        a.plot([r["mu"] for r in sel], [r["found_pct"] for r in sel], style, color=colour,
               lw=2, ms=6, label=f"here, production × {k}{how}")
    a.set(xlabel="strength of chemoattraction μc", ylim=(0, 85),
          ylabel="T cells that find the producing DC (%)", title="Fig. 5C")
    a.legend(frameon=False, fontsize=8, loc="upper left")
    b = ax[1]
    bins = np.arange(0, 90, 10)
    for persistence, k, mu, style, colour, label in (
            ("both", 1, 0, "-", "#2a78d6", "here, random"),
            ("both", 50, 50, "-", "#eb6834", "here, μc = 50, production × 50"),
            ("extensions", 1, 0, ":", "#2a78d6", "same, persistence on extensions only"),
            ("extensions", 50, 50, ":", "#eb6834", "same, persistence on extensions only")):
        for r in fixed:
            if (r["persistence"], r["scale"], r["mu"]) != (persistence, k, mu):
                continue
            d, t = r["finders"]
            at = np.digitize(d, bins)
            ok = [i for i in range(1, len(bins)) if np.sum(at == i) >= 5]
            b.plot([np.mean(d[at == i]) for i in ok], [np.mean(t[at == i]) / 60 for i in ok],
                   style, marker="o", ms=4, lw=2, color=colour, label=label)
    for y, colour, label in ((paper.SEARCH_3D_RANDOM, "#2a78d6", "random"),
                             (paper.SEARCH_3D_STRONG, "#eb6834", "strong chemotaxis")):
        b.plot(paper.SEARCH_3D_DISTANCE, y, "--", color=colour, label=f"paper, {label}")
    b.set(xlabel="Starting distance from the producing DC (µm)", yscale="log",
          ylim=(0.0008, 60), ylabel="Mean search time (h)", title="Fig. 5D")
    b.legend(frameon=False, fontsize=8, loc="lower right")
    for x in ax:
        x.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(here, "figures", "fig5-rare-3d.png"), dpi=150)
    for r in rows:
        print(f"{r['dcs']} {r['persistence']} K {r['scale']:g} mu {r['mu']:g} s{r['seed']}: "
              f"producer y {r['producer_y_start']:.0f}->{r['producer_y_end']:.0f}  "
              f"n=100 {r['found_pct_100']:.0f}%  n={r['tracked']} {r['found_pct']:.1f}% "
              f"({r['in_tissue']} still in)  entered/h {r['entered_per_h']}  "
              f"median search {r['median_search_min']:.1f} min")


if __name__ == "__main__":
    main()
