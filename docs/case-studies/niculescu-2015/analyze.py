"""Figures and tables of the Niculescu, Textor & de Boer (2015) case study.

usage: python3 analyze.py CASE_DIR RESULTS_DIR [--paper PAPER.pdf --compare OUT_DIR]

CASE_DIR is docs/case-studies/niculescu-2015 (figures/ and data/ are written there),
RESULTS_DIR the directory run.py fills (results/niculescu-2015). Experiments that have
not been run are left out. With --paper and --compare, side-by-side images of the
paper's figures (cropped from the PDF, which is not in the repository; needs pdftoppm)
and ours are written to OUT_DIR. Needs numpy, scipy, matplotlib and Pillow.
"""
import csv
import glob
import os
import subprocess
import sys

import numpy as np
from PIL import Image

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics as M  # noqa: E402
import paper as P  # noqa: E402

CASE, RES = sys.argv[1], sys.argv[2]
OPTS = dict(zip(sys.argv[3::2], sys.argv[4::2]))
FIG = os.path.join(CASE, "figures")
DATA = os.path.join(CASE, "data")
os.makedirs(FIG, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

LAMBDAS = [50, 100, 150, 200]
MAXES = [20, 40, 60, 80]
COLOURS = {0: "#1f3fbf", 50: "#2a8a2a", 100: "#e02020", 150: "#20b0b0", 200: "#b020b0"}
ACT_CMAP = LinearSegmentedColormap.from_list("act", ["#00c800", "#ffdc00", "#ff0000"])

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

summary = ["# Niculescu et al. (2015): summary of the runs", ""]


def runs(pattern):
    return sorted(d for d in glob.glob(os.path.join(RES, pattern))
                  if os.path.exists(os.path.join(d, "timing.txt")))


def single_track(d):
    tr = M.read_tracks(os.path.join(d, "tracks.csv"))
    return tr[min(tr)]


def mean_sd(values):
    v = np.array([x for x in values if np.isfinite(x)], float)
    if len(v) == 0:
        return np.nan, np.nan
    return float(v.mean()), float(v.std(ddof=1)) if len(v) > 1 else 0.0


# ------------------------------------------------------------ Figs 4A and 5: the sweep
sweep = {}
for d in runs("sweep/*/s*"):
    variant = d.split(os.sep)[-2]
    sweep.setdefault(variant, []).append(M.track_measures(single_track(d)))

KEYS = ["orientation", "persistence", "motility", "length", "turning", "speed"]


def stat(variant, key, transform=lambda x: x):
    rs = sweep.get(variant, [])
    return mean_sd([transform(r[key]) for r in rs]) + (len(rs),)


def log1(x):
    return np.log10(x + 1)


if sweep:
    rows = []
    for lam in [0] + LAMBDAS:
        for mx in MAXES if lam else [None]:
            v = "noact" if lam == 0 else f"l{lam}-m{mx}"
            if v not in sweep:
                continue
            row = {"lambda_act": lam, "max_act": mx or "", "runs": len(sweep[v])}
            for k in KEYS:
                f = log1 if k in ("persistence", "motility") else (lambda x: x)
                m, s, _ = stat(v, k, f)
                name = {"persistence": "log10_P_plus_1", "motility": "log10_M_plus_1"}.get(k, k)
                row[name] = round(m, 4)
                row[name + "_sd"] = round(s, 4)
            rows.append(row)
    with open(os.path.join(DATA, "fig4-5_sweep.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    panels = [
        ("orientation", "Orientation-direction angle (°)", None, P.ORIENTATION, None, "Fig. 4A"),
        ("persistence", "log10(persistence + 1) (MCS)", log1, P.LOG_PERSISTENCE,
         P.LOG_PERSISTENCE_NO_ACT, "Fig. 5A"),
        ("motility", "log10(motility + 1) (sites²/MCS)", log1, P.LOG_MOTILITY,
         P.LOG_MOTILITY_NO_ACT, "Fig. 5B"),
        ("length", "Mean cell length (sites)", None, P.LENGTH, P.LENGTH_NO_ACT, "Fig. 5C"),
        ("turning", "Mean turning angle (°)", None, P.TURNING, P.TURNING_NO_ACT, "Fig. 5D"),
        ("speed", "Mean speed (sites/MCS)", None, P.SPEED, P.SPEED_NO_ACT, "Fig. 5E"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(12, 7))
    for ax, (key, label, tf, ref, ref0, title) in zip(axes.flat, panels):
        tf = tf or (lambda x: x)
        xs0 = [0] if key != "orientation" else []
        for lam in LAMBDAS:
            xs, ms, ss = [], [], []
            if key != "orientation":
                m, s, _ = stat("noact", key, tf)
                xs.append(0), ms.append(m), ss.append(s)
            for mx in MAXES:
                m, s, n = stat(f"l{lam}-m{mx}", key, tf)
                if n:
                    xs.append(mx), ms.append(m), ss.append(s)
            ms, ss = np.array(ms), np.array(ss)
            ax.plot(xs, ms, "-o", color=COLOURS[lam], ms=4, label=f"λ_Act = {lam}")
            ax.fill_between(xs, ms - ss, ms + ss, color=COLOURS[lam], alpha=0.15, lw=0)
            px = xs0 + MAXES
            py = ([ref0] if key != "orientation" else []) + [ref[lam][mx] for mx in MAXES]
            ax.plot(px, py, "--", color=COLOURS[lam], lw=1.2, alpha=0.8)
        if key == "orientation":
            m, s, _ = stat("noact", key)
            ax.plot(MAXES, [m] * 4, "-*", color=COLOURS[0], label="λ_Act = 0")
            ax.plot(MAXES, [P.ORIENTATION[0][mx] for mx in MAXES], "--", color=COLOURS[0])
            ax.axhspan(25, 40, color="#2a8a2a", alpha=0.08)
            ax.axhspan(50, 70, color="#d0c000", alpha=0.1)
        ax.set_xticks([0] + MAXES if key != "orientation" else MAXES)
        if key != "orientation":
            ax.set_xticklabels(["no Act"] + [str(m) for m in MAXES])
        ax.set_xlabel("Max_Act")
        ax.set_ylabel(label)
        ax.set_title(title, loc="left", fontsize=9)
    axes[0, 0].legend(fontsize=7, frameon=False)
    fig.text(0.5, 0.005, "Solid: TissueSim (10 runs of 30 000 MCS, mean ± SD); dashed: the paper.",
             ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(FIG, "fig4-5-sweep.png"), dpi=150)
    plt.close(fig)

    summary += ["## Figs 4A and 5: single cells, 10 runs of 30 000 MCS (paper in brackets)", "",
                "| λ_Act | Max_Act | orientation (°) | log10(P+1) | log10(M+1) | length | "
                "turning (°) | speed |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lam, mx = r["lambda_act"], r["max_act"]
        if lam == 0:
            ref = [P.ORIENTATION[0][20], P.LOG_PERSISTENCE_NO_ACT, P.LOG_MOTILITY_NO_ACT,
                   P.LENGTH_NO_ACT, P.TURNING_NO_ACT, P.SPEED_NO_ACT]
        else:
            ref = [P.ORIENTATION[lam][mx], P.LOG_PERSISTENCE[lam][mx], P.LOG_MOTILITY[lam][mx],
                   P.LENGTH[lam][mx], P.TURNING[lam][mx], P.SPEED[lam][mx]]
        vals = [r["orientation"], r["log10_P_plus_1"], r["log10_M_plus_1"], r["length"],
                r["turning"], r["speed"]]
        fm = ["{:.1f}", "{:.2f}", "{:.2f}", "{:.1f}", "{:.1f}", "{:.3f}"]
        cells = [f"{f.format(v)} ({f.format(p)})" for f, v, p in zip(fm, vals, ref)]
        summary.append(f"| {lam or 'no Act'} | {mx} | " + " | ".join(cells) + " |")
    summary.append("")


# ------------------------------------------------------------ cell pictures
def read_activity(path):
    a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return a  # x, y, id, activity


def draw_cells(ax, frames, max_act, w, h, track=None, crop=None):
    """Draws the cells of `frames` (activity arrays) on one canvas, activity coloured,
    and the track (unwrapped centroids, shifted like the frames)."""
    canvas = np.ones((h, w, 3))
    for a in frames:
        xs, ys, act = a[:, 0].astype(int), a[:, 1].astype(int), a[:, 3] / max_act
        colours = ACT_CMAP(act)[:, :3]
        colours[act <= 0] = (0.0, 0.78, 0.0)
        canvas[ys % h, xs % w] = colours
        occupied = np.zeros((h, w), bool)
        occupied[ys % h, xs % w] = True
        edge = occupied & ~(np.roll(occupied, 1, 0) & np.roll(occupied, -1, 0)
                            & np.roll(occupied, 1, 1) & np.roll(occupied, -1, 1))
        canvas[edge] = 0.0
    ax.imshow(canvas, origin="upper", interpolation="nearest")
    if track is not None:
        ax.plot(track[:, 0] % w, track[:, 1] % h, ",", color="red")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    if crop:
        ax.set_xlim(crop[0], crop[1])
        ax.set_ylim(crop[3], crop[2])


def unwrapped_frames(d, times, margin=40, width=200):
    """The cell at each time, placed at its unwrapped centroid, on a canvas that holds the
    track over the times (as the paper's Fig. 3A/B). Returns frames, track (canvas
    coordinates) and the canvas size."""
    tr = single_track(d)
    sel = (tr[:, 0] >= min(times)) & (tr[:, 0] <= max(times))
    lo = tr[sel, 1:3].min(axis=0) - margin
    hi = tr[sel, 1:3].max(axis=0) + margin
    size = np.ceil(hi - lo).astype(int)
    frames = []
    for t in times:
        p = os.path.join(d, f"activity-{t:06d}.csv")
        if not os.path.exists(p):
            continue
        b = read_activity(p).copy()
        k = np.searchsorted(tr[:, 0], t)
        cx, cy = tr[k, 1], tr[k, 2]
        # Sites relative to the wrapped centroid (minimum image), at the unwrapped one.
        dx = (b[:, 0] - cx % width + width / 2) % width - width / 2
        dy = (b[:, 1] - cy % width + width / 2) % width - width / 2
        b[:, 0] = np.round(cx + dx - lo[0])
        b[:, 1] = np.round(cy + dy - lo[1])
        frames.append(b)
    return frames, tr[sel, 1:3] - lo, size


fig3 = {mx: os.path.join(RES, f"fig3/m{mx}") for mx in (20, 80)}
if all(os.path.exists(os.path.join(d, "timing.txt")) for d in fig3.values()):
    fig = plt.figure(figsize=(12, 9.5))
    gs = fig.add_gridspec(5, 2, height_ratios=[3.2, 1, 1, 1, 1])
    times = list(range(500, 3501, 500))
    for col, (mx, d) in enumerate(fig3.items()):
        tr = single_track(d)
        frames, track, size = unwrapped_frames(d, times)
        ax = fig.add_subplot(gs[0, col])
        draw_cells(ax, frames, mx, size[0], size[1])
        ax.plot(track[:, 0], track[:, 1], "-", color="red", lw=0.8)
        ax.set_title(f"{'A' if mx == 20 else 'B'}  Max_Act = {mx} (λ_Act = 200)", loc="left",
                     fontsize=9)
        m = M.track_measures(tr[(tr[:, 0] >= 500)])
        t = tr[1:, 0]
        d_ = np.diff(tr[:, 1:3], axis=0)
        speed = np.linalg.norm(d_, axis=1) / 20
        a, b = d_[:-1], d_[1:]
        turn = np.degrees(np.arccos(np.clip(np.sum(a * b, 1) / np.maximum(
            np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1), 1e-12), -1, 1)))
        ax_ = np.stack([np.cos(tr[1:, 5]), np.sin(tr[1:, 5])], 1)
        orient = np.degrees(np.arccos(np.clip(np.abs(np.sum(ax_ * d_, 1)) / np.maximum(
            np.linalg.norm(d_, axis=1), 1e-12), 0, 1)))
        series = [
            (tr[:, 0], tr[:, 3], "Length (sites)", "#1f3fbf", (20, 60), "length"),
            (t, speed, "Speed (sites/MCS)", "#2a8a2a", (0, 0.5), "speed"),
            (t, orient, "Angle (°)", "#e02020", (0, 90), "orientation"),
            (t[1:], turn, "Turning angle (°)", "#b020b0", (0, 180), "turning"),
        ]
        for row, (x, y, label, colour, ylim, key) in enumerate(series):
            ax = fig.add_subplot(gs[row + 1, col])
            s = (x >= 500) & (x <= 3500)
            ax.plot(x[s], y[s], color=colour, lw=0.8)
            ax.axhline(m[key], color="red", ls="--", lw=0.8)
            ref = P.FIG3["amoeboid" if mx == 20 else "keratocyte"][key]
            ax.axhline(ref, color="k", ls=":", lw=0.8)
            for tt in times:
                ax.axvline(tt, color="0.8", lw=0.5, zorder=0)
            ax.set_ylim(*ylim)
            ax.set_xlim(500, 3500)
            ax.set_ylabel(label, fontsize=8)
            if row == 3:
                ax.set_xlabel("Time (MCS)")
    fig.text(0.5, 0.005, "Red dashed: mean over the track (500–3500 MCS); black dotted: the "
             "paper's mean (Fig. 3 and text).", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(FIG, "fig3-cells.png"), dpi=150)
    plt.close(fig)

morpho = {(lam, mx): os.path.join(RES, f"morpho/l{lam}-m{mx}")
          for lam in (10, 100, 200) for mx in (20, 40, 80)}
if all(os.path.exists(os.path.join(d, "timing.txt")) for d in morpho.values()):
    fig, axes = plt.subplots(3, 3, figsize=(7.5, 7.5))
    for (lam, mx), d in morpho.items():
        ax = axes[[200, 100, 10].index(lam), [20, 40, 80].index(mx)]
        frames, track, size = unwrapped_frames(d, [1000, 3000])
        if np.linalg.norm(track[-1] - track[0]) < 30:
            frames = frames[-1:]  # a cell that stays put is shown once
        draw_cells(ax, frames, mx, size[0], size[1])
        ax.plot(track[:, 0], track[:, 1], "-", color="red", lw=0.6)
        if mx == 20:
            ax.set_ylabel(f"λ_Act = {lam}")
        if lam == 10:
            ax.set_xlabel(f"Max_Act = {mx}")
    fig.suptitle("Fig. 4B: the cell at 1000 and 3000 MCS and its track over 3000 MCS",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4b-morphospace.png"), dpi=150)
    plt.close(fig)


# ------------------------------------------------------------ Figs 6–8: chemotaxis
CHEMO_LAMBDA = [0, 2.5, 5, 10, 15, 20, 25, 50, 75, 100, 150]
CELLS = {"cpm": ("basic CPM cell", "#1f3fbf"), "amoeboid": ("amoeboid: λ_Act 200, Max_Act 20",
                                                             "#2a8a2a"),
         "keratocyte": ("keratocyte: λ_Act 200, Max_Act 80", "#e02020")}
Y_STOP = (50.0, 250.0)  # the window ends when the centroid leaves 50 < y < 250


def chemo_measures(tr):
    """Speed, directed speed (velocity projected on +y) and chemotactic index (distance
    up the gradient / path length), from t = 0 (y = 150) until the cell leaves the band
    Y_STOP."""
    stop = np.nonzero((tr[:, 2] >= Y_STOP[1]) | (tr[:, 2] <= Y_STOP[0]))[0]
    tr = tr[: stop[0] + 1] if len(stop) else tr
    if len(tr) < 3:
        return None
    d = np.diff(tr[:, 1:3], axis=0)
    dt = np.diff(tr[:, 0])
    path = np.linalg.norm(d, axis=1).sum()
    up = tr[-1, 2] - tr[0, 2]
    return {"speed": float(np.mean(np.linalg.norm(d, axis=1) / dt)),
            "directed": float(np.mean(d[:, 1] / dt)),
            "index": float(up / path) if path > 0 else 0.0}


chemo = {}
for cell in CELLS:
    for c in CHEMO_LAMBDA:
        ms = [chemo_measures(single_track(d)) for d in runs(f"chemotaxis/{cell}-c{c}/s*")]
        ms = [m for m in ms if m]
        if ms:
            chemo[(cell, c)] = {k: mean_sd([m[k] for m in ms]) for k in ms[0]} | {"n": len(ms)}
if chemo:
    with open(os.path.join(DATA, "fig8_chemotaxis.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "lambda_chemotaxis", "runs", "speed", "speed_sd", "directed_speed",
                    "directed_speed_sd", "chemotactic_index", "chemotactic_index_sd"])
        for (cell, c), m in chemo.items():
            w.writerow([cell, c, m["n"], *(round(x, 4) for k in ("speed", "directed", "index")
                                            for x in m[k])])
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    refs = {"speed": P.CHEMO_SPEED, "directed": P.CHEMO_DIRECTED, "index": P.CHEMO_INDEX}
    labels = {"speed": "Speed (sites/MCS)", "directed": "Directed speed (sites/MCS)",
              "index": "Chemotactic index"}
    for ax, key, title in zip(axes.flat[:3], ("speed", "directed", "index"),
                              ("A  Speed", "B  Speed up the gradient", "C  Response")):
        for cell, (label, colour) in CELLS.items():
            xs = [c for c in CHEMO_LAMBDA if (cell, c) in chemo]
            m = np.array([chemo[(cell, c)][key][0] for c in xs])
            s = np.array([chemo[(cell, c)][key][1] for c in xs])
            ax.plot(xs, m, "-o", ms=3, color=colour, label=label)
            ax.fill_between(xs, m - s, m + s, color=colour, alpha=0.12, lw=0)
            ref = refs[key][cell]
            ax.plot(list(ref), list(ref.values()), "--", color=colour, lw=1.1)
        ax.set_xlabel("λ_Chemotaxis")
        ax.set_ylabel(labels[key])
        ax.set_title(title, loc="left", fontsize=9)
    axes[0, 0].legend(fontsize=7, frameon=False)
    axes[1, 0].axhline(1, color="0.6", lw=0.8)
    axes[1, 0].axhline(0, color="0.6", lw=0.8)
    ax = axes[1, 1]
    for cell, (label, colour) in CELLS.items():
        xs = [c for c in CHEMO_LAMBDA if (cell, c) in chemo]
        ax.plot([chemo[(cell, c)]["speed"][0] for c in xs],
                [chemo[(cell, c)]["directed"][0] for c in xs], "-o", ms=3, color=colour)
        ref_s, ref_d = P.CHEMO_SPEED[cell], P.CHEMO_DIRECTED[cell]
        common = [c for c in ref_s if c in ref_d]
        ax.plot([ref_s[c] for c in common], [ref_d[c] for c in common], "--", color=colour,
                lw=1.1)
    ax.plot([0, 0.3], [0, 0.3], color="0.6", lw=0.8)
    ax.set_xlabel("Speed (sites/MCS)")
    ax.set_ylabel("Directed speed (sites/MCS)")
    ax.set_title("D  Speed vs directed speed", loc="left", fontsize=9)
    n = min(m["n"] for m in chemo.values())
    fig.text(0.5, 0.005, f"Solid: TissueSim ({n} runs of 5000 MCS per point, mean ± SD, until "
             f"the cell leaves {Y_STOP[0]:.0f} < y < {Y_STOP[1]:.0f}); dashed: the paper (300 runs).", ha="center",
             fontsize=8)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(FIG, "fig8-chemotaxis.png"), dpi=150)
    plt.close(fig)
    summary += ["## Fig. 8: chemotaxis (paper in brackets)", "",
                "| cell | λ_Chemotaxis | speed | directed speed | chemotactic index |",
                "|---|---|---|---|---|"]
    for (cell, c), m in chemo.items():
        def ref(table):
            v = table[cell].get(c)
            return f" ({v:.3g})" if v is not None else ""
        summary.append(f"| {cell} | {c:g} | {m['speed'][0]:.3f}{ref(P.CHEMO_SPEED)} | "
                       f"{m['directed'][0]:.3f}{ref(P.CHEMO_DIRECTED)} | "
                       f"{m['index'][0]:.2f}{ref(P.CHEMO_INDEX)} |")
    summary.append("")

# Fig. 6: an amoeboid and a keratocyte-like cell at λ_Chemotaxis = 150, from y = 37,
# shown at the last snapshot before the centroid passes y = 260.
f6 = [os.path.join(RES, f"fig6/{c}") for c in ("amoeboid", "keratocyte")]
if all(os.path.exists(os.path.join(d, "timing.txt")) for d in f6):
    fig, axes = plt.subplots(1, 2, figsize=(5, 7))
    for ax, d, mx, title in zip(axes, f6, (20, 80), ("A  amoeboid", "B  keratocyte-like")):
        tr = single_track(d)
        snaps = sorted(glob.glob(os.path.join(d, "activity-*.csv")))
        times = [int(os.path.basename(p)[9:15]) for p in snaps]
        y_at = {t: tr[np.argmin(np.abs(tr[:, 0] - t)), 2] for t in times}
        t_show = max([t for t in times if y_at[t] <= 260] or times[:1])
        grad = np.linspace(1, 0.0, 300)[:, None] * np.ones((300, 100))
        ax.imshow(np.dstack([grad] * 3), origin="upper", interpolation="nearest")
        a = read_activity(os.path.join(d, f"activity-{t_show:06d}.csv"))
        canvas = np.zeros((300, 100, 4))
        act = a[:, 3] / mx
        col = ACT_CMAP(act)
        col[act <= 0, :3] = (0.0, 0.78, 0.0)
        canvas[a[:, 1].astype(int), a[:, 0].astype(int)] = col
        ax.imshow(canvas, origin="upper", interpolation="nearest")
        sel = tr[:, 0] <= t_show
        # The track, wrapped into the lattice, with a break where it crosses x = 0.
        x, y = tr[sel, 1] % 100, tr[sel, 2].copy()
        cut = np.nonzero(np.abs(np.diff(x)) > 50)[0] + 1
        for xs, ys in zip(np.split(x, cut), np.split(y, cut)):
            ax.plot(xs, ys, "-", color="red", lw=0.7)
        ax.set_xlim(-0.5, 99.5)
        ax.set_ylim(299.5, -0.5)
        ax.set_title(f"{title}, {t_show} MCS", fontsize=9, loc="left")
        for sp in ax.spines.values():
            sp.set_visible(True)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.suptitle("Fig. 6: λ_Chemotaxis = 150, C = y/3 (white C = 0, black C = 100);\n"
                 "the cell before it reaches y = 260 and its track from y = 37", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig6-chemotaxis-cells.png"), dpi=150)
    plt.close(fig)


# ------------------------------------------------------------ Fig. 7: protrusions
def protrusions(path, min_sites=10, width=100):
    """Active patches (8-connected sites with activity > 0, ≥ min_sites) of the cell and
    the angle between +y (up the gradient) and centre → patch centroid."""
    a = read_activity(path)
    x, y, act = a[:, 0].astype(int), a[:, 1].astype(int), a[:, 3]
    ref = x[0]
    ux = ref + ((x - ref + width // 2) % width) - width // 2
    centre = np.array([ux.mean(), y.mean()])
    active = {(int(xx), int(yy)) for xx, yy, aa in zip(ux, y, act) if aa > 0}
    seen, angles = set(), []
    for s in active:
        if s in seen:
            continue
        comp, stack = [], [s]
        seen.add(s)
        while stack:
            p = stack.pop()
            comp.append(p)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    q = (p[0] + dx, p[1] + dy)
                    if q in active and q not in seen:
                        seen.add(q)
                        stack.append(q)
        if len(comp) >= min_sites:
            c = np.mean(comp, axis=0) - centre
            n = np.linalg.norm(c)
            if n > 0:
                angles.append(np.degrees(np.arccos(np.clip(c[1] / n, -1, 1))))
    return angles


prot = {}
for c in (0, 75, 150):
    per_cell = [protrusions(p) for d in runs(f"protrusions/c{c}/s*")
                if os.path.exists(p := os.path.join(d, "activity-000300.csv"))]
    if per_cell:
        prot[c] = per_cell
if prot:
    fig, ax = plt.subplots(figsize=(5, 4))
    data = [[np.mean(a) for a in prot[c] if a] for c in prot]
    ax.boxplot(data, positions=range(len(prot)), widths=0.4)
    for k, c in enumerate(prot):
        q1, med, q3 = P.PROTRUSION_ANGLE[c]
        ax.add_patch(plt.Rectangle((k + 0.25, q1), 0.3, q3 - q1, fill=False, ec="#1f3fbf",
                                   ls="--"))
        ax.plot([k + 0.25, k + 0.55], [med, med], color="#e02020", ls="--")
    ax.axhline(90, color="#2a8a2a", ls="--", lw=0.8)
    ax.set_xticks(range(len(prot)))
    ax.set_xticklabels([str(c) for c in prot])
    ax.set_xlim(-0.5, len(prot) - 0.3)
    ax.set_ylim(0, 180)
    ax.set_xlabel("λ_Chemotaxis")
    ax.set_ylabel("Mean angle between protrusion and gradient (°)")
    ax.set_title("Fig. 7: TissueSim (black boxes) and the paper's quartiles (dashed)",
                 fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig7-protrusions.png"), dpi=150)
    plt.close(fig)
    summary += ["## Fig. 7: protrusions of amoeboid cells at 300 MCS", "",
                "| λ_Chemotaxis | cells | protrusions per cell | median angle (°) | quartiles "
                "| paper median (quartiles) |", "|---|---|---|---|---|---|"]
    for c, per_cell in prot.items():
        means = [np.mean(a) for a in per_cell if a]
        q = np.percentile(means, [25, 50, 75])
        r = P.PROTRUSION_ANGLE[c]
        summary.append(f"| {c} | {len(per_cell)} | {np.mean([len(a) for a in per_cell]):.2f} | "
                       f"{q[1]:.0f} | {q[0]:.0f}–{q[2]:.0f} | {r[1]} ({r[0]}–{r[2]}) |")
    summary.append("")

# ------------------------------------------------------------ Fig. 9: collective migration
COVERAGE = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
ADHESION = ["neutral", "medium", "high"]
order = {}
for mx in (20, 80):
    for adh in ADHESION:
        for c in COVERAGE:
            vals = []
            for d in runs(f"collective/m{mx}-{adh}-f{c}/s*"):
                tr = M.read_tracks(os.path.join(d, "tracks.csv"))
                t_end = max(t[-1, 0] for t in tr.values())
                vals.append(M.order_index(tr, 0.75 * t_end))
            if vals:
                order[(mx, adh, c)] = mean_sd(vals) + (len(vals),)
if order:
    with open(os.path.join(DATA, "fig9_order.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["max_act", "adhesion", "coverage", "runs", "order_index", "sd"])
        for (mx, adh, c), (m, s, n) in order.items():
            w.writerow([mx, adh, c, n, round(m, 4), round(s, 4)])
    fig, axes = plt.subplots(3, 2, figsize=(11, 7), gridspec_kw={"width_ratios": [1, 1.2]})
    for col, mx in enumerate((20, 80)):
        ax = axes[0 if mx == 20 else 1, 0] if False else None
    fig.clf()
    gs = fig.add_gridspec(6, 2, width_ratios=[1, 1.3])
    for k, mx in enumerate((20, 80)):
        ax = fig.add_subplot(gs[3 * k:3 * k + 3, 0])
        grid = np.full((3, len(COVERAGE)), np.nan)
        for i, adh in enumerate(reversed(ADHESION)):
            for j, c in enumerate(COVERAGE):
                if (mx, adh, c) in order:
                    grid[i, j] = order[(mx, adh, c)][0]
        im = ax.imshow(grid, cmap="YlOrRd", vmin=0, vmax=0.8, aspect="auto")
        ax.set_yticks(range(3))
        ax.set_yticklabels(list(reversed(ADHESION)))
        ax.set_xticks(range(len(COVERAGE)))
        ax.set_xticklabels([f"{c:g}" for c in COVERAGE], rotation=45)
        ax.set_title(f"{'A' if mx == 20 else 'B'}  Max_Act = {mx}", loc="left", fontsize=9)
        if k == 1:
            ax.set_xlabel("Fraction of lattice coverage")
        for i, adh in enumerate(ADHESION):
            ax2 = fig.add_subplot(gs[3 * k + i, 1])
            xs = [c for c in COVERAGE if (mx, adh, c) in order]
            m = np.array([order[(mx, adh, c)][0] for c in xs])
            s = np.array([order[(mx, adh, c)][1] for c in xs])
            ax2.plot(xs, m, "-", color="#1f3fbf", label=adh)
            ax2.fill_between(xs, m - s, m + s, color="#1f3fbf", alpha=0.2, lw=0)
            if mx == 80:
                ax2.plot(COVERAGE, P.ORDER_80[adh], "--", color="k", lw=1)
            else:
                ax2.axhline(P.ORDER_20_MAX, color="k", ls=":", lw=1)
            ax2.set_ylim(0, 1.05)
            ax2.set_yticks([0.1, 0.4, 0.7, 1.0])
            ax2.set_title(adh, loc="left", fontsize=8, pad=2)
            if adh == "neutral" and mx == 80:
                ax2.set_facecolor("#e3f5e0")
            if i == 1:
                ax2.set_ylabel("Order index")
            if k == 1 and i == 2:
                ax2.set_xlabel("Fraction of lattice coverage")
    fig.colorbar(im, ax=fig.axes[0], fraction=0.04)
    n20 = min(v[2] for key, v in order.items() if key[0] == 20)
    n80 = min(v[2] for key, v in order.items() if key[0] == 80)
    fig.text(0.5, 0.005, f"TissueSim: {n80} runs (Max_Act = 80) and {n20} (Max_Act = 20) "
             "of 20 000 MCS on 500 × 500 per point, order index "
             "averaged over the last quarter (solid, ± SD); dashed: the paper (Max_Act = 80); "
             "dotted: the paper's upper level for Max_Act = 20.", ha="center", fontsize=7)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(FIG, "fig9-collective.png"), dpi=150)
    plt.close(fig)
    summary += ["## Fig. 9: order index (paper in brackets, Max_Act = 80)", "",
                "| Max_Act | adhesion | " + " | ".join(f"{c:g}" for c in COVERAGE) + " |",
                "|---|---|" + "---|" * len(COVERAGE)]
    for mx in (20, 80):
        for adh in ADHESION:
            cells = []
            for j, c in enumerate(COVERAGE):
                v = order.get((mx, adh, c))
                if v is None:
                    cells.append("")
                    continue
                ref = f" ({P.ORDER_80[adh][j]:.2f})" if mx == 80 else ""
                cells.append(f"{v[0]:.2f}{ref}")
            summary.append(f"| {mx} | {adh} | " + " | ".join(cells) + " |")
    summary.append("")
    snaps = [(f"collective/m20-high-f1.0/s1", "S8: Max_Act 20, high adhesion, 100%"),
             (f"collective/m80-high-f0.3/s1", "S9: Max_Act 80, high adhesion, 30%"),
             (f"collective/m80-neutral-f0.8/s1", "S10: Max_Act 80, neutral, 80%")]
    have = [(os.path.join(RES, p), t) for p, t in snaps
            if glob.glob(os.path.join(RES, p, "t*.ppm"))]
    if have:
        fig, axes = plt.subplots(1, len(have), figsize=(4 * len(have), 4.2))
        for ax, (d, t) in zip(np.atleast_1d(axes), have):
            ax.imshow(Image.open(sorted(glob.glob(os.path.join(d, "t*.ppm")))[-1]),
                      interpolation="nearest")
            ax.set_title(t, fontsize=8)
            ax.set_xticks([])
            ax.set_yticks([])
        fig.suptitle("Fig. 9C: snapshots at 20 000 MCS", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fig9c-snapshots.png"), dpi=150)
        plt.close(fig)


# ------------------------------------------------------------ Figs 10 and 11: tissue
def scanned_fraction(d):
    sim = os.path.join(d, "input.yaml")
    import yaml  # noqa: PLC0415
    with open(sim) as f:
        p = yaml.safe_load(f)
    cells = p["simulation"]["initialization"]["scatter"]["cells"]
    n_skin = cells[0]["count"] - len(cells[0].get("except", []))
    with open(os.path.join(d, "scan.csv")) as f:
        touched = {r["other"] for r in csv.DictReader(f)}
    return len(touched) / n_skin


tissue = {}
for mx in (20, 80):
    for tag in [f"d{x}" for x in (0.25, 0.5, 0.75, 1.0)] + [f"r{x}" for x in (0.0, 5.0, 10.0)]:
        rs = runs(f"tissue/m{mx}-{tag}/s*")
        if not rs:
            continue
        ms = []
        for d in rs:
            tr = single_track(d)
            m = M.track_measures(tr)
            m["scanned"] = scanned_fraction(d)
            ms.append(m)
        tissue[(mx, tag)] = {k: mean_sd([m[k] for m in ms]) for k in
                             ("speed", "persistence", "scanned")} | {"n": len(ms)}
if tissue:
    for mx in (20, 80):
        if (mx, "d1.0") in tissue:
            tissue[(mx, "r2.0")] = tissue[(mx, "d1.0")]
    with open(os.path.join(DATA, "fig11_tissue.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["max_act", "variant", "runs", "speed", "speed_sd", "log10_persistence",
                    "log10_persistence_sd", "scanned", "scanned_sd"])
        for (mx, tag), m in sorted(tissue.items()):
            lp = mean_sd([np.log10(max(m["persistence"][0], 1e-9))])
            w.writerow([mx, tag, m["n"], round(m["speed"][0], 4), round(m["speed"][1], 4),
                        round(lp[0], 3), "", round(m["scanned"][0], 3),
                        round(m["scanned"][1], 3)])
    fig, axes = plt.subplots(3, 2, figsize=(10, 9))
    cols = {20: "#1f3fbf", 80: "#b020b0"}
    for col, (kind, xs, tags, xlabel) in enumerate([
            ("density", P.DENSITY, [f"d{x}" for x in (0.25, 0.5, 0.75, 1.0)],
             "Density (% of lattice covered)"),
            ("rigidity", P.RIGIDITY, [f"r{x}" for x in (0.0, 2.0, 5.0, 10.0)],
             "λ_Perimeter of the tissue")]):
        for row, (key, label, ref, tf) in enumerate([
                ("persistence", "log10(persistence) (MCS)", P.TISSUE_LOG_PERSISTENCE,
                 lambda v: np.log10(v)),
                ("speed", "Speed (sites/MCS)", P.TISSUE_SPEED, lambda v: v),
                ("scanned", "Fraction of tissue cells scanned\nin 20 000 MCS", P.TISSUE_SCANNED,
                 lambda v: v)]):
            ax = axes[row, col]
            for mx in (20, 80):
                pts = [(x, tissue[(mx, t)]) for x, t in zip(xs, tags) if (mx, t) in tissue]
                if not pts:
                    continue
                px = [p[0] for p in pts]
                m = np.array([tf(p[1][key][0]) for p in pts])
                ax.plot(px, m, "-o", ms=4, color=cols[mx], label=f"Max_Act {mx}")
                if key != "persistence":
                    s = np.array([p[1][key][1] for p in pts])
                    ax.fill_between(px, m - s, m + s, color=cols[mx], alpha=0.15, lw=0)
                ax.plot(xs, ref[mx][kind], "--", color=cols[mx], lw=1.1)
            ax.set_ylabel(label)
            if row == 2:
                ax.set_xlabel(xlabel)
            ax.set_title("ABC"[row] if col == 0 else "EFG"[row], loc="left", fontsize=9)
    axes[0, 0].legend(fontsize=7, frameon=False)
    nmin = min(m["n"] for m in tissue.values())
    fig.text(0.5, 0.005, f"Solid: TissueSim ({nmin} runs of 20 000 MCS, mean ± SD); dashed: "
             "the paper (20 runs).", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(FIG, "fig11-tissue.png"), dpi=150)
    plt.close(fig)
    summary += ["## Fig. 11: one Act cell in tissue (paper in brackets)", "",
                "| Max_Act | tissue | speed | log10 P | scanned |", "|---|---|---|---|---|"]
    for (mx, tag), m in sorted(tissue.items()):
        kind, x = ("density", float(tag[1:]) * 100) if tag[0] == "d" else ("rigidity",
                                                                          float(tag[1:]))
        i = (P.DENSITY if kind == "density" else P.RIGIDITY).index(int(x))
        name = f"{int(x)}% dense" if kind == "density" else f"λ_P = {x:g}"
        summary.append(
            f"| {mx} | {name} | {m['speed'][0]:.3f} ({P.TISSUE_SPEED[mx][kind][i]}) | "
            f"{np.log10(m['persistence'][0]):.2f} ({P.TISSUE_LOG_PERSISTENCE[mx][kind][i]}) | "
            f"{m['scanned'][0]:.2f} ({P.TISSUE_SCANNED[mx][kind][i]}) |")
    summary.append("")
    pics = [(os.path.join(RES, f"tissue/m{mx}-d{x}/s1/t020000.ppm"), mx, x)
            for mx in (20, 80) for x in (0.25, 0.5, 0.75, 1.0)]
    pics = [p for p in pics if os.path.exists(p[0])]
    if pics:
        fig, axes = plt.subplots(2, 4, figsize=(10, 5.9))
        for ax in axes.flat:
            ax.axis("off")
        for path, mx, x in pics:
            ax = axes[0 if mx == 20 else 1, [0.25, 0.5, 0.75, 1.0].index(x)]
            ax.imshow(Image.open(path), interpolation="nearest")
            ax.set_title(f"Max_Act {mx}, {int(x * 100)}%", fontsize=8)
        fig.suptitle("Fig. 11D: the tissue at 20 000 MCS; scanned cells magenta", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "fig11d-tissue-snapshots.png"), dpi=150)
        plt.close(fig)

f10 = os.path.join(RES, "fig10/t002000.ppm")
if os.path.exists(f10):
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.imshow(Image.open(f10), interpolation="nearest")
    ax.axis("off")
    ax.set_title("Fig. 10: 20 T cells (green to red) among skin cells, 2000 MCS", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig10-skin.png"), dpi=150)
    plt.close(fig)

# ------------------------------------------------------------ the connectivity rule
CONN = {"none": "no rule", "tcell": "T cell only (projects)", "hard": "every cell",
        "soft": "every cell, penalty 1000 (authors' code)"}
conn_rows = []
for suffix, skin in (("", 2), ("-r0", 0)):
    for tag, label in CONN.items():
        rs = runs(f"connectivity/{tag}{suffix}/s*")
        if not rs:
            continue
        ms = []
        for d in rs:
            tr = single_track(d)
            m = M.track_measures(tr)
            m["net"] = float(np.linalg.norm(tr[-1, 1:3] - tr[0, 1:3]))
            m["scanned"] = (scanned_fraction(d)
                            if os.path.exists(os.path.join(d, "scan.csv")) else float("nan"))
            ms.append(m)
        conn_rows.append((skin, label, len(ms), *(np.mean([m[k] for m in ms]) for k in
                                                  ("speed", "persistence", "net", "scanned"))))
if conn_rows:
    summary += ["## The connectivity rule in full skin (Max_Act = 20, 20 000 MCS)", "",
                "| skin λ_P | rule | runs | speed | persistence (MCS) | net displacement | "
                "scanned |", "|---|---|---|---|---|---|---|"]
    for skin, label, n, sp, p, net, sc in conn_rows:
        summary.append(f"| {skin} | {label} | {n} | {sp:.3f} | {p:.0f} | {net:.0f} | "
                       f"{sc:.2f} |")
    summary.append("")


# ------------------------------------------------------------ Fig. 12: performance
perf = {}
for d in runs("performance/*/s*"):
    kind, n = d.split(os.sep)[-2].split("-n")
    with open(os.path.join(d, "timing.txt")) as f:
        secs, mcs = f.read().split()
    perf.setdefault((kind, int(n)), []).append(1000 * float(secs) / float(mcs))
if perf:
    ns = sorted({n for _, n in perf})
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for kind, colour, label in (("cpm", "#1f3fbf", "CPM"), ("act", "#e02020", "CPM with Act")):
        xs = [n for n in ns if (kind, n) in perf]
        m = np.array([np.mean(perf[(kind, n)]) for n in xs])
        s = np.array([np.std(perf[(kind, n)]) for n in xs])
        axes[0].errorbar(xs, m, yerr=s, fmt="-o", ms=4, color=colour, label=label)
    ratio = [(n, np.mean(perf[("act", n)]) / np.mean(perf[("cpm", n)])) for n in ns
             if ("act", n) in perf and ("cpm", n) in perf]
    axes[1].plot([r[0] for r in ratio], [r[1] for r in ratio], "-o", ms=4, color="#1f3fbf")
    axes[1].axhline(P.CPU_RATIO, color="k", ls="--", lw=1, label="paper (≈ 1.1)")
    axes[1].set_ylim(0.5, 2.0)
    axes[0].set_xlabel("Number of cells")
    axes[1].set_xlabel("Number of cells")
    axes[0].set_ylabel("Wall time per MCS (ms)")
    axes[1].set_ylabel("Time with Act / time without")
    axes[0].legend(frameon=False, fontsize=8)
    axes[1].legend(frameon=False, fontsize=8)
    axes[0].set_title("A  Performance (200 × 200, 3000 MCS)", loc="left", fontsize=9)
    axes[1].set_title("B  Scalability", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig12-performance.png"), dpi=150)
    plt.close(fig)
    summary += ["## Fig. 12: wall time per MCS (ms)", "", "| cells | CPM | CPM + Act | ratio |",
                "|---|---|---|---|"]
    for n, r in ratio:
        summary.append(f"| {n} | {np.mean(perf[('cpm', n)]):.3f} | "
                       f"{np.mean(perf[('act', n)]):.3f} | {r:.2f} |")
    summary.append("")

with open(os.path.join(FIG, "summary.md"), "w") as f:
    f.write("\n".join(summary) + "\n")
print("\n".join(summary))
