#!/usr/bin/env python3
"""Fig. 5C and 5D of Vroomans et al. (2012) from the weak-flow 3D runs of run-3d.sh, finished
or not (distances are from the mean position of the producing DC, so meaningless where it
drifted): figures/fig5-rare-3d-weak-flow.png and data/fig5_rare_3d_weak_flow.csv.

    python3 analyze_3d_weak_flow.py CASE_STUDY_DIR RUNS_DIR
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

BLUE, ORANGE = "#2a78d6", "#eb6834"
# The T cells of Fig. 5C here: the first ones to enter, so followed the longest.
TRACKED = 1000
# A producing DC that ends more than this far (µm) from where it started has drifted.
DRIFT = 15


def main():
    here, runs = sys.argv[1], sys.argv[2]
    rows = []
    for run in sorted(glob.glob(os.path.join(runs, "slow-k*-*"))):
        m = re.fullmatch(r"slow-k([\d.]+)-([\d.]+)", os.path.basename(run))
        if not m or not os.path.exists(os.path.join(run, "runner.json")):
            continue
        distance, fate, hours, window = metrics.fates(run)
        y = [float(q["y"]) for q in metrics._rows(os.path.join(run, "dcs.csv"))
             if q["type"] == "agdc" and int(q["t"]) <= metrics.START + window * 3600]
        row = {"scale": float(m[1]), "mu": float(m[2]), "hours": window,
               "producer_y_start": y[0], "producer_y_end": y[-1]}
        for name, f in (("100", fate[:100]), (str(TRACKED), fate[:TRACKED]), ("all", fate)):
            found, left = int(np.sum(f == 1)), int(np.sum(f == 0))
            row |= {f"tracked_{name}": len(f), f"found_{name}": found, f"left_{name}": left,
                    f"searching_{name}": len(f) - found - left,
                    f"found_pct_of_settled_{name}": 100 * found / max(found + left, 1)}
        row["median_search_h"] = float(np.nanmedian(hours))
        rows.append(row | {"finders": (distance[fate == 1], hours[fate == 1])})
    if not rows:
        sys.exit("no runs")
    rows.sort(key=lambda r: (r["scale"], r["mu"]))
    with open(os.path.join(here, "data", "fig5_rare_3d_weak_flow.csv"), "w", newline="") as f:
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
    for k, colour in ((1, BLUE), (50, ORANGE)):
        sel = [r for r in rows if r["scale"] == k or r["mu"] == 0]
        mu = [r["mu"] for r in sel]
        a.plot(mu, [r[f"found_pct_of_settled_{TRACKED}"] for r in sel], "-o", color=colour,
               lw=2, label=f"here, production × {k}: % of those that found it or left")
        a.plot(mu, [100 * r[f"found_{TRACKED}"] / r[f"tracked_{TRACKED}"] for r in sel], ":o",
               color=colour, mfc="none", label=f"here, production × {k}: % of all tracked")
    for r in rows:
        if abs(r["producer_y_end"] - r["producer_y_start"]) > DRIFT:
            a.annotate("producing DC\ndrifted to the exit",
                       (r["mu"], r[f"found_pct_of_settled_{TRACKED}"]), (-12, -38),
                       textcoords="offset points", ha="right", fontsize=8,
                       arrowprops={"arrowstyle": "-", "color": "0.4"})
    a.set(xlabel="strength of chemoattraction μc", ylim=(0, 100),
          ylabel="T cells that find the producing DC (%)",
          title=f"Fig. 5C, first {TRACKED} T cells, {min(r['hours'] for r in rows):.0f} h")
    a.legend(frameon=False, fontsize=8, loc="upper left")
    b = ax[1]
    bins = np.arange(0, 90, 10)
    for k, mu, colour, label in ((1, 0, BLUE, "random"), (50, 10, ORANGE, "μc = 10, × 50")):
        for r in rows:
            if (r["scale"], r["mu"]) != (k, mu):
                continue
            d, t = r["finders"]
            b.plot(d, t, ".", ms=4, alpha=0.3, color=colour)
            at = np.digitize(d, bins)
            ok = [i for i in range(1, len(bins)) if np.sum(at == i) >= 5]
            b.plot([np.mean(d[at == i]) for i in ok], [np.mean(t[at == i]) for i in ok], "-",
                   lw=2, color=colour, label=f"here, {label}")
    for y, colour, label in ((paper.SEARCH_3D_RANDOM, BLUE, "random"),
                             (paper.SEARCH_3D_STRONG, ORANGE, "strong chemotaxis")):
        b.plot(paper.SEARCH_3D_DISTANCE, y, "--", color=colour, label=f"paper, {label}")
    b.set(xlabel="Starting distance from the producing DC (µm)", ylim=(0, None),
          ylabel="Search time (h)",
          title="Fig. 5D, all T cells that found it")
    b.legend(frameon=False, fontsize=8, loc="upper left")
    for x in ax:
        x.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(here, "figures", "fig5-rare-3d-weak-flow.png"), dpi=150)
    for r in rows:
        print({k: round(v, 2) if isinstance(v, float) else v for k, v in r.items()
               if k != "finders"})


if __name__ == "__main__":
    main()
