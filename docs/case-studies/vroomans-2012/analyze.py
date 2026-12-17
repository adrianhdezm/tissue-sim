"""Figures and tables of the Vroomans et al. (2012) case study.

usage: python3 analyze.py CASE_DIR RESULTS_DIR

CASE_DIR is docs/case-studies/vroomans-2012 (figures/ and data/ are written there),
RESULTS_DIR the directory run.sh fills (results/vroomans-2012). Runs that are missing
are left out of the figures. Needs numpy, scipy, matplotlib and Pillow.
"""
import csv
import os
import sys
from collections import defaultdict

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics as M  # noqa: E402
import paper as P  # noqa: E402

CASE, RES = sys.argv[1], sys.argv[2]
FIG = os.path.join(CASE, "figures")
DATA = os.path.join(CASE, "data")
os.makedirs(FIG, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

MU_ND = [0.5, 1, 1.5, 2]
MU_DC = [0.5, 1, 1.5, 2, 2.5]
RECOVERY = {5: 300, 15: 900, 30: 1800}
SEEDS = [1, 2]
COLOURS = {"nd": "#7a5195", 5: "#222222", 15: "#d62728", 30: "#2ca02c", "random": "#1f77b4"}
DIMS = (500, 500, 1)
PERIODIC = (True, False, False)

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})


def run(name):
    path = os.path.join(RES, name)
    return path if os.path.exists(os.path.join(path, "done.json")) else None


def fmt(m):
    return f"{m:g}"


def mean_sem(values):
    v = np.array([x for x in values if x is not None and np.isfinite(x)], float)
    if len(v) == 0:
        return np.nan, np.nan, 0
    sem = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
    return v.mean(), sem, len(v)


summary = ["# Vroomans et al. (2012): summary of the runs", ""]

# ---------------------------------------------------------------- Fig. 3, S1, 4A
rows = []


def condition(label, names):
    out = defaultdict(list)
    for n in names:
        r = run(n)
        if not r:
            continue
        s = M.scanning(r)
        out["unique"].append(s["unique_per_dc"])
        out["contacts"].append(s["contacts_per_dc"])
        out["duration"].append(s["duration_s"])
        out["entered"].append(M.entered(r))
    return out


table = {}
table[("random", 0.0)] = condition("random", [f"s{s}-random" for s in SEEDS])
for m in MU_ND:
    table[("nd", m)] = condition("nd", [f"s{s}-nd{fmt(m)}" for s in SEEDS])
for rec, mcs in RECOVERY.items():
    for m in MU_DC:
        table[(rec, m)] = condition(rec, [f"s{s}-dc{mcs}-{fmt(m)}" for s in SEEDS])

with open(os.path.join(DATA, "fig3_scanning.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["mechanism", "mu_c", "runs", "unique_per_dc", "unique_sem", "contacts_per_dc",
                "contacts_sem", "duration_s", "duration_sem", "entered", "entered_sem",
                "paper_unique", "paper_duration", "paper_entered"])
    for (mech, m), d in table.items():
        u, us, n = mean_sem(d["unique"])
        c, cs, _ = mean_sem(d["contacts"])
        du, dus, _ = mean_sem(d["duration"])
        e, es, _ = mean_sem(d["entered"])
        if mech == "random":
            pu, pd, pe = P.NO_DESENS_UNIQUE[0.0], P.NO_DESENS_DURATION[0.0], P.ENTERED_NO_DESENS[0.0]
        elif mech == "nd":
            pu, pd, pe = P.NO_DESENS_UNIQUE.get(m), P.NO_DESENS_DURATION.get(m), P.ENTERED_NO_DESENS.get(m)
        else:
            pu, pd = P.DC_UNIQUE[mech].get(m), P.DC_DURATION[mech].get(m)
            pe = P.ENTERED_DC_15.get(m) if mech == 15 else None
        name = {"random": "random", "nd": "no desensitization"}.get(mech, f"DC contact, {mech} min")
        w.writerow([name, m, n, f"{u:.1f}", f"{us:.1f}", f"{c:.1f}", f"{cs:.1f}", f"{du:.1f}",
                    f"{dus:.1f}", f"{e:.0f}", f"{es:.0f}", pu, pd, pe])
        rows.append((name, m, n, u, us, du, dus, c, e, pu, pd, pe))


def series(mech, key, mus):
    xs, ys, es = [0.0], [], []
    base = mean_sem(table[("random", 0.0)][key])
    ys.append(base[0])
    es.append(base[1])
    for m in mus:
        v = mean_sem(table[(mech, m)][key])
        xs.append(m)
        ys.append(v[0])
        es.append(v[1])
    return np.array(xs), np.array(ys), np.array(es)


fig, ax = plt.subplots(2, 3, figsize=(11, 6.4))
specs = [("nd", "No desensitization", MU_ND, P.NO_DESENS_UNIQUE, P.NO_DESENS_DURATION)] + [
    (rec, f"DC contact, recovery {rec} min", MU_DC, P.DC_UNIQUE[rec], P.DC_DURATION[rec])
    for rec in (5, 15, 30)
]
for mech, label, mus, pu, pd in specs:
    c = COLOURS[mech]
    col = 0 if mech == "nd" else 1
    for row, key, pv in ((0, "unique", pu), (1, "duration", pd)):
        a = ax[row, col]
        x, y, e = series(mech, key, mus)
        a.errorbar(x, y, e, color=c, marker="o", ms=4, capsize=2, lw=1.2, label=f"{label} (here)")
        px = sorted(pv)
        a.plot(px, [pv[k] for k in px], color=c, ls="--", marker="x", ms=5, lw=0.9,
               label=f"{label} (paper)")
for col, title in ((0, "No desensitization"), (1, "DC-contact mechanism")):
    ax[0, col].set_title(title)
    ax[0, col].set_ylabel("Unique contacts per DC per hour")
    ax[1, col].set_ylabel("Mean contact duration (s)")
    ax[1, col].set_xlabel("Strength of chemoattraction μc")
    ax[0, col].set_ylim(0, 1000)
    ax[1, col].set_ylim(0, 50)
    ax[0, col].legend(fontsize=6.5, frameon=False, loc="lower right")
# Fig. S1 (total contacts) and Fig. 4A (entered)
a = ax[0, 2]
for mech, label, mus, _, _ in specs:
    x, y, e = series(mech, "contacts", mus)
    a.errorbar(x, y, e, color=COLOURS[mech], marker="o", ms=4, capsize=2, lw=1.2, label=label)
a.set_title("Fig. S1: all contacts")
a.set_ylabel("Contacts per DC per hour")
a.set_ylim(0, None)
a.legend(fontsize=6.5, frameon=False)
a = ax[1, 2]
for mech, label, mus, _, _ in specs:
    x, y, e = series(mech, "entered", mus)
    a.errorbar(x, y, e, color=COLOURS[mech], marker="o", ms=4, capsize=2, lw=1.2, label=f"{label} (here)")
for pv, c, label in ((P.ENTERED_NO_DESENS, COLOURS["nd"], "No desensitization (paper)"),
                     (P.ENTERED_DC_15, COLOURS[15], "DC contact, 15 min (paper)")):
    px = sorted(pv)
    a.plot(px, [pv[k] for k in px], color=c, ls="--", marker="x", ms=5, lw=0.9, label=label)
a.set_title("Fig. 4A: influx")
a.set_ylabel("T cells entering per hour")
a.set_xlabel("Strength of chemoattraction μc")
a.set_ylim(0, 4000)
a.legend(fontsize=6, frameon=False, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig3-scanning.png"), dpi=150)
plt.close(fig)

summary += ["## Fig. 3, Fig. S1 and Fig. 4A: 1-h runs", "",
            "Means over seeds (n runs); paper values in brackets.", "",
            "| Mechanism | μc | n | Unique contacts / DC / h | Contact duration (s) | All contacts / DC / h | Entered / h |",
            "|---|---|---|---|---|---|---|"]
for name, m, n, u, us, du, dus, c, e, pu, pd, pe in rows:
    fmtp = lambda v: f" ({v:g})" if v is not None else ""
    summary.append(f"| {name} | {m:g} | {n} | {u:.0f} ± {us:.0f}{fmtp(pu)} | {du:.1f} ± {dus:.1f}{fmtp(pd)} | {c:.0f} | {e:.0f}{fmtp(pe)} |")
summary.append("")

# ---------------------------------------------------------------- Fig. 1: motility
motility = {"random": ["s1-random", "s2-random"], "no desensitization": ["F1-nd2"],
            "DC contact": ["F1-dc900-2"]}
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
summary += ["## Fig. 1: motility (μc = 2 for the chemotaxis runs)", "",
            "| Mechanism | Speed (µm/min) | M (µm²/min) | P (min) | MSD at 30 min (µm²) |",
            "|---|---|---|---|---|"]
mrows = []
for k, (label, names) in enumerate(motility.items()):
    runs = [run(n) for n in names if run(n)]
    if not runs:
        continue
    tr = {}
    for i, r in enumerate(runs):
        for cid, d in M.tracks(r).items():
            tr[(i, cid)] = d
    v, _ = M.speeds(tr)
    t, m, sem = M.msd(tr, max_lag_min=30)
    Mc, Pc = M.furth(t, m)
    c = ["#1f77b4", COLOURS["nd"], COLOURS[15]][k]
    ax[0].plot(t, m, color=c, lw=1.5, label=f"{label}: M {Mc:.0f}, P {Pc:.1f} (here)")
    ax[0].fill_between(t, m - sem, m + sem, color=c, alpha=0.2, lw=0)
    pm = P.MOTILITY[label]
    f = 4 * pm["M"] * (t - pm["P"] * (1 - np.exp(-t / pm["P"])))
    ax[0].plot(t, f, color=c, ls="--", lw=1, label=f"{label}: M {pm['M']}, P {pm['P']} (paper fit)")
    m30 = float(m[np.argmin(abs(t - 30))])
    mrows.append((label, v, Mc, Pc, m30))
    summary.append(f"| {label} | {v:.1f} ({pm['speed']}) | {Mc:.0f} ({pm['M']}) | {Pc:.1f} ({pm['P']}) | {m30:.0f} ({P.MSD_30[label]}) |")
    # Fig. 1B: 10-min tracks from the origin
    if label == "random":
        rng = np.random.default_rng(1)
        keys = list(tr)
        for key in rng.choice(len(keys), 60, replace=False):
            d = tr[keys[key]]
            d = d[d[:, 0] >= d[0, 0] + 60]
            if len(d) < 61:
                continue
            p = d[:61, 1:3] - d[0, 1:3]
            ax[1].plot(p[:, 0], p[:, 1], lw=0.7)
ax[0].set_xlabel("Time (min)")
ax[0].set_ylabel("Mean square displacement (µm²)")
ax[0].legend(fontsize=6.5, frameon=False)
ax[0].set_title("Fig. 1C: MSD and Fürth fits")
ax[1].set_aspect("equal")
ax[1].set_xlim(-120, 120)
ax[1].set_ylim(-120, 120)
ax[1].set_title("Fig. 1B: 10-min tracks, random migration")
ax[1].set_xlabel("x (µm)")
ax[1].set_ylabel("y (µm)")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig1-motility.png"), dpi=150)
plt.close(fig)
summary.append("")

# ---------------------------------------------------------------- Fig. 2: angles
f2 = {"Random migration": "F2-random", "Chemotaxis + no desens.": "F2-nd2",
      "Chemotaxis + DC-contact mechanism": "F2-dc900-2"}
bins = np.arange(0, 181, 10)
ranges = [("Up to 25 µm away", 0, 25), ("25–100 µm away", 25, 100), ("More than 100 µm", 100, 1e9)]
if all(run(n) for n in f2.values()):
    fig, ax = plt.subplots(3, 3, figsize=(10, 7.5))
    for i, (label, name) in enumerate(f2.items()):
        r = run(name)
        th, dist, rec = M.angles(r, M.tracks(r), DIMS, PERIODIC)
        for j, (title, lo, hi) in enumerate(ranges):
            sel = (dist >= lo) & (dist < hi)
            a = ax[i, j]
            for mask, c, lab in ((sel, "#3050d0", "All cells"),
                                 (sel & ~rec, "#20a040", "Without recent DC contact"),
                                 (sel & rec, "#d03030", "With recent DC contact")):
                h, _ = np.histogram(th[mask], bins)
                a.stairs(h, bins, color=c, lw=1.3, label=lab)
            a.set_xticks([0, 90, 180])
            if i == 0:
                a.set_title(title)
            if j == 0:
                a.set_ylabel(f"{label}\nmigration steps", fontsize=8)
            if i == 2:
                a.set_xlabel("Angle towards nearest DC (°)")
    ax[0, 0].legend(fontsize=6.5, frameon=False, loc="lower left")
    fig.suptitle("Fig. 2: migration angles towards the nearest DC (half density, μc = 2)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2-angles.png"), dpi=150)
    plt.close(fig)

# ---------------------------------------------------------------- Fig. 4B: long runs
long = {0.0: "L-random", 0.5: "L-dc900-0.5", 1.5: "L-dc900-1.5"}
if any(run(n) for n in long.values()):
    fig, a = plt.subplots(figsize=(4.8, 3.6))
    summary += ["## Fig. 4B: unique contacts per DC over 6 h (DC contact, 15 min)", "",
                "| μc | Unique contacts per DC after 6 h | Rate (per h) | Paper rate (24-h value / 24) |",
                "|---|---|---|---|"]
    for m, name in long.items():
        r = run(name)
        if not r:
            continue
        t, u = M.unique_over_time(r)
        c = {0.0: "black", 0.5: "#e8603c", 1.5: "#2ca02c"}[m]
        lab = "random" if m == 0 else f"μc {m:g}"
        a.plot(t, u, color=c, lw=1.8, label=f"{lab} (here)")
        rate = P.UNIQUE_24H[m] / 24
        a.plot(t, rate * t, color=c, ls="--", lw=1, label=f"{lab} (paper)")
        summary.append(f"| {lab} | {u[-1]:.0f} | {u[-1] / t[-1]:.0f} | {rate:.0f} |")
    a.set_xlabel("Time (h)")
    a.set_ylabel("Unique contacts per DC")
    a.legend(fontsize=7, frameon=False)
    a.set_title("Fig. 4B: long-term scanning")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4b-long.png"), dpi=150)
    plt.close(fig)
    summary.append("")

# ---------------------------------------------------------------- Fig. S3: rare antigen
MU_R = [0, 0.5, 1, 1.5, 2, 2.5]
res = {m: [] for m in MU_R}
for m in MU_R:
    for s in SEEDS:
        r = run(f"R-s{s}-{fmt(m)}")
        if r:
            res[m].append(M.rare(r))
if any(res.values()):
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    summary += ["## Fig. S3 (2D) and Fig. 5C (3D): finding a single producing DC", "",
                "First 1000 T cells entering after 00:00, followed for 6 h. Found: % of the",
                "cells whose fate is known (found the DC or left); in brackets the % of all 1000.", "",
                "| μc | Runs | Found (%) | Still in the tissue at 6 h | Median search time (h) |",
                "|---|---|---|---|---|"]
    xs, ys = [], []
    for m in MU_R:
        for d in res[m]:
            ax[0].plot(m, d["found_pct_known"], "o", mfc="none", color="#d03030")
        if res[m]:
            v = [d["found_pct_known"] for d in res[m]]
            xs.append(m)
            ys.append(np.mean(v))
            st = np.concatenate([d["search_h"] for d in res[m]])
            summary.append(
                f"| {m:g} | {len(res[m])} | {np.mean(v):.1f} ({np.mean([d['found_pct'] for d in res[m]]):.1f}) | "
                f"{np.mean([d['in_tissue'] for d in res[m]]):.0f} | {np.median(st) if len(st) else float('nan'):.2f} |")
    ax[0].plot(xs, ys, "-x", color="#2ca02c", label="mean (here, 2D)")
    ax[0].set_xlabel("Strength of chemoattraction μc (2D)")
    ax[0].set_ylabel("% of T cells that find the producing DC")
    ax[0].set_ylim(0, 100)
    ax[0].set_title("Single producing DC, 2D (Fig. S3A)")
    # The paper's 3D values on their own μc axis
    a2 = ax[0].twiny()
    px = sorted(P.FOUND_3D)
    a2.plot(px, [P.FOUND_3D[k] for k in px], "--", color="0.5", marker="x", label="paper, 3D (Fig. 5C)")
    a2.set_xlabel("μc of the paper's 3D runs", color="0.5")
    a2.tick_params(axis="x", colors="0.5")
    h1, l1 = ax[0].get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    ax[0].legend(h1 + h2, l1 + l2, fontsize=7, frameon=False, loc="upper left")
    for m, c in ((0, "black"), (2, "#2ca02c")):
        if not res[m]:
            continue
        dist = np.concatenate([d["distance"] for d in res[m]])
        st = np.concatenate([d["search_h"] for d in res[m]])
        ax[1].plot(dist, st, "o", ms=2, alpha=0.4, color=c)
        edges = np.arange(0, 301, 25)
        k = np.digitize(dist, edges)
        mx = [(edges[i - 1] + edges[i]) / 2 for i in range(1, len(edges)) if np.sum(k == i) >= 5]
        my = [st[k == i].mean() for i in range(1, len(edges)) if np.sum(k == i) >= 5]
        ax[1].plot(mx, my, color=c, lw=2, label="random" if m == 0 else f"μc {m}")
    ax[1].set_xlabel("Starting distance from the producing DC (µm)")
    ax[1].set_ylabel("Search time (h)")
    ax[1].set_title("Search time (Fig. S3B)")
    ax[1].legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "figS3-rare.png"), dpi=150)
    plt.close(fig)
    summary.append("")

# ---------------------------------------------------------------- snapshots
try:
    from PIL import Image

    shots = [(n, f) for n, f in (("s1-random", "t003700.ppm"), ("F1-dc900-2", "t003700.ppm"),
                                 ("R-s1-2", "t021700.ppm")) if run(n)
             and os.path.exists(os.path.join(RES, n, f))]
    for n, f in shots:
        Image.open(os.path.join(RES, n, f)).save(os.path.join(FIG, f"snapshot-{n}.png"))
except ImportError:
    pass

with open(os.path.join(FIG, "summary.md"), "w") as f:
    f.write("\n".join(summary) + "\n")
print("\n".join(summary))
