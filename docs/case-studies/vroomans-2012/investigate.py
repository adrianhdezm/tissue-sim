#!/usr/bin/env python3
"""Figure and table of the readings tested for the open deviations (investigate.sh).

    python3 investigate.py OUT_DIR RUNS_DIR

Writes OUT_DIR/figures/investigate.png and prints the table of README.md
("Investigation of the open deviations"). Runs are seed 1; the projects' own curve is
data/fig3_scanning.csv (seeds 1 and 2).
"""
import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import metrics as m  # noqa: E402
import paper as P  # noqa: E402

# Paper's Fig. S1 at μc = 0 (all contacts per DC per hour, read off the figure).
PAPER_TOTAL_RANDOM = 1100


def measure(run):
    if not os.path.exists(os.path.join(run, "done.json")):
        return None
    s = m.scanning(run)
    s["entered"] = m.entered(run)
    if os.path.exists(os.path.join(run, "tracks.csv")):
        s["speed"] = m.speeds(m.tracks(run))[0]
    return s


def main():
    out, runs = sys.argv[1], sys.argv[2]
    base = {}
    with open(os.path.join(HERE, "data", "fig3_scanning.csv")) as f:
        for r in csv.DictReader(f):
            base[(r["mechanism"], float(r["mu_c"]))] = r
    res = {name: measure(os.path.join(runs, name)) for name in sorted(os.listdir(runs))
           if os.path.isdir(os.path.join(runs, name)) and name != "bin"}
    res = {k: v for k, v in res.items() if v}

    print("| Run | unique / DC / h | all / DC / h | contact (s) | entered / h | speed (µm/min) |")
    print("|---|---|---|---|---|---|")
    for k, s in res.items():
        sp = f"{s['speed']:.1f}" if "speed" in s else "–"
        print(f"| {k} | {s['unique_per_dc']:.0f} | {s['contacts_per_dc']:.0f} | "
              f"{s['duration_s']:.1f} | {s['entered']} | {sp} |")

    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    mech = {"nd": ("no desensitization", P.NO_DESENS_UNIQUE, P.ENTERED_NO_DESENS, "tab:orange"),
            "dc900": ("DC contact, 15 min", P.DC_UNIQUE[15], P.ENTERED_DC_15, "tab:blue")}
    for key, (label, pu, pe, col) in mech.items():
        xs = sorted(pu)
        ax[0].plot(xs, [pu[x] for x in xs], "o--", color=col, mfc="none", label=f"paper, {label}")
        bx = [0.0] + [x for (mm, x) in base if mm == label]
        by = [float(base[("random", 0.0)]["unique_per_dc"])] + \
             [float(base[(label, x)]["unique_per_dc"]) for x in bx[1:]]
        be = [float(base[("random", 0.0)]["entered"])] + \
             [float(base[(label, x)]["entered"]) for x in bx[1:]]
        ax[0].plot(bx, by, "s-", color=col, label=f"projects, {label}")
        ax[1].plot(sorted(pe), [pe[x] for x in sorted(pe)], "o--", color=col, mfc="none")
        ax[1].plot(bx, be, "s-", color=col)
        for prefix, mk, ls in (("decay", "^", ":"), ("moore", "v", "-.")):
            pts = [(0.0, res.get(f"{prefix}-random"))] + [
                (float(n.split(key)[1].lstrip("-")), s) for n, s in res.items()
                if n.startswith(f"{prefix}-{key}")]
            pts = sorted((x, s) for x, s in pts if s)
            ax[0].plot([x for x, _ in pts], [s["unique_per_dc"] for _, s in pts], mk + ls,
                       color=col, label=f"{prefix}: {label}")
            ax[1].plot([x for x, _ in pts], [s["entered"] for _, s in pts], mk + ls, color=col)
    ax[0].set_ylabel("unique T cells per DC per hour")
    ax[1].set_ylabel("T cells entering per hour")
    for a in ax[:2]:
        a.set_xlabel("μc")
    ax[0].legend(fontsize=6.5)
    ax[0].set_title("Fig. 3A: dashed paper, solid projects,\n"
                    "dotted per-substep decay, dash-dot diagonal contacts", fontsize=9)
    ax[1].set_title("Fig. 4A: influx", fontsize=9)
    b = [(4, base[("random", 0.0)])] + [(n, res.get(f"b{n}-random")) for n in (8, 20, 40)]
    b = [(n, s) for n, s in b if s]
    uq = [float(s["unique_per_dc"]) for _, s in b]
    tot = [float(s["contacts_per_dc"]) for _, s in b]
    ax[2].plot([n for n, _ in b], uq, "s-", color="k", label="unique (here)")
    ax[2].plot([n for n, _ in b], tot, "s-", color="grey", label="all (here)")
    ax[2].axhline(P.NO_DESENS_UNIQUE[0.0], color="k", ls="--", label="unique (paper, Fig. 3)")
    ax[2].axhline(PAPER_TOTAL_RANDOM, color="grey", ls="--", label="all (paper, Fig. S1)")
    ax[2].set_xscale("log")
    ax[2].set_xticks([4, 8, 20, 40], ["4", "8", "20", "40"])
    ax[2].minorticks_off()
    ax[2].set_xlabel("dendrites per DC")
    ax[2].set_ylabel("contacts per DC per hour, μc = 0")
    ax[2].legend(fontsize=7)
    ax[2].set_title("Without chemotaxis: number of dendrites", fontsize=9)
    fig.tight_layout()
    os.makedirs(os.path.join(out, "figures"), exist_ok=True)
    fig.savefig(os.path.join(out, "figures", "investigate.png"), dpi=130)


if __name__ == "__main__":
    main()
