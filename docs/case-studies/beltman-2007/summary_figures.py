#!/usr/bin/env python3
"""Two summary figures of the Beltman et al. (2007) case study, from data/runs and
data/paper.json: what TissueSim reproduces (figures/matches.png) and what it does not
(figures/mismatches.png). Paper values are open black circles, TissueSim lines or bars.

    python3 summary_figures.py

Needs numpy and matplotlib.
"""

import glob
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
PAPER = json.loads((HERE / "data/paper.json").read_text())
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
S1, S2, S3 = "#257de0", "#f47230", "#00b894"  # validated categorical slots 1-3
C = "contacts_faces_10s"

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True,
    "lines.linewidth": 2, "legend.frameon": False, "legend.fontsize": 8,
})
PAPER_STYLE = dict(ls="none", marker="o", ms=6, mfc="white", mew=1.4)


def runs(name):
    return [json.loads(Path(f).read_text()) for f in sorted(glob.glob(str(HERE / f"data/runs/{name}-s*.json")))]


def curve(rs, *keys):
    ys = []
    for r in rs:
        v = r
        for k in keys:
            v = v[k]
        ys.append(np.array([np.nan if x is None else x for x in v], float))
    n = min(map(len, ys))
    return np.nanmean([y[:n] for y in ys], 0)


def matches(out):
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))

    # A: Fig. 2A, the switch: default model, all four intervals.
    ax = axes[0, 0]
    ref = PAPER["fig2a_mean_displacement_um"]
    for key, name, col, label in [("dt20", "default", S1, "Δt = 20 s"), ("dt15", "dt15", S2, "Δt = 15 s"),
                                  ("dt10", "dt10", S3, "Δt = 10 s"), ("dt5", "dt5", INK2, "Δt = 5 s")]:
        rs = runs(name)
        t = np.array(rs[0]["msd"]["t_s"]) / 60
        y = curve(rs, "msd", "mean_displacement")
        keep = t[:len(y)] <= 25.01
        ax.plot(np.sqrt(t[:len(y)][keep]), y[keep], color=col)
        ax.plot(ref["sqrt_t"], ref[key], color=col, **PAPER_STYLE)
        if key in ("dt20", "dt15"):
            ax.annotate(label, (5, y[keep][-1]), xytext=(4, 0), textcoords="offset points", va="center",
                        color=INK, fontsize=8)
    ax.annotate("Δt = 5, 10 s", (5, 1), xytext=(4, 4), textcoords="offset points", va="bottom",
                color=INK, fontsize=8)
    ax.set_xlim(0, 5.9)
    ax.set_xticks(range(6))
    ax.set_ylim(0, 120)
    ax.set_xlabel("square root of time (min$^{1/2}$)")
    ax.set_ylabel("mean displacement (µm)")
    ax.set_title("A  Fig. 2A: persistent motion switches on at Δt = 15 s", loc="left", fontsize=10, color=INK)
    ax.text(0.03, 0.97, "Match: Δt = 15 and 20 s within 3–10 %.\nΔt = 5, 10 s stay slow, but lower\nthan the paper's (1 vs 20–24 µm).",
            transform=ax.transAxes, va="top", fontsize=7.5, color=INK2)

    # B, C: Fig. 3A, B, streams in steady state at three network densities.
    ra, rb = PAPER["fig3a_angle_vs_distance_deg"], PAPER["fig3b_angle_vs_lag_deg"]
    dens = [("rods3000", "long-default-late", S1, "3000 rods"), ("rods1000", "long-rods1000-late", S2, "1000 rods"),
            ("rods0", "long-rods0-late", S3, "no rods")]
    for ax, block, xkey, scale, refb, refx, title, xlabel, xmax in [
        (axes[0, 1], "angles_space", "distance_diam", 1, ra, "x", "B  Fig. 3A: streams in space", "distance between T cells (cell diameters)", 10),
        (axes[0, 2], "angles_time", "lag_s", 60, rb, "x_min", "C  Fig. 3B: streams in time", "time lag (min)", 15),
    ]:
        for key, name, col, label in dens:
            r = runs(name)[0]
            x = np.array(r[block][xkey]) / scale
            y = np.array([np.nan if v is None else v for v in r[block]["angle_deg"]])
            if block == "angles_space":
                y[np.array(r[block]["pairs"]) < 2000] = np.nan
            else:
                y[0] = np.nan
            ax.plot(x, y, color=col, label=label)
            ax.plot(refb[refx][1:], refb[key][1:], color=col, **PAPER_STYLE)
        ax.axhline(90, color=INK2, lw=1, ls=(0, (4, 3)))
        ax.text(xmax * 0.99, 91.5, "no correlation", ha="right", fontsize=7.5, color=INK2)
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 100)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("angle between displacements (°)")
        ax.set_title(title, loc="left", fontsize=10, color=INK)
        ax.legend(loc="lower right")

    # D: Fig. 4B x-axis: speed against mu_max (exact centres, the paper's mu).
    ax = axes[1, 0]
    mu = np.arange(7)
    speed = [runs(f"exact-mu{k}")[0]["motility"]["mean_speed_um_per_min"] for k in mu]
    ax.plot(mu, speed, color=S1, marker="o", ms=6, mec="white", mew=1.5, label="TissueSim (exact centres)")
    ax.plot(mu, PAPER["fig4bc_scan_vs_velocity"]["velocity_um_per_min"], color=INK, label="paper", **PAPER_STYLE)
    ax.set_xlabel("μ_max (10⁶)")
    ax.set_ylabel("mean T cell speed (µm/min)")
    ax.set_ylim(0, 12)
    ax.set_title("D  Fig. 4B: speed rises with the directional drive", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left")

    # E: Fig. 4A: contact durations (exact centres, dt = 20 s, the paper's mu).
    ax = axes[1, 1]
    h = np.array(runs("exact-dt20")[0][C]["duration_hist_10s"], float)[1:]
    ph = np.array(PAPER["fig4a_contact_duration_histogram"]["counts"], float)
    n = len(ph)
    h = h[:n] / h[:n].sum()
    ph = ph / ph.sum()
    x = np.arange(n) * 10 + 5
    ax.bar(x, h, width=8, color=S1, label="TissueSim (exact centres)")
    ax.plot(x, ph, color=INK, label="paper", **PAPER_STYLE)
    ax.set_xlim(0, 300)
    ax.set_xlabel("contact duration (s)")
    ax.set_ylabel("fraction of T cell–DC contacts")
    ax.set_title("E  Fig. 4A: brief contacts and a hump near 90 s", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper right")

    # F: key numbers as TissueSim / paper.
    ax = axes[1, 2]
    d = runs("default")
    m6 = runs("mu6")[0]
    big = runs("surface24000")[0]
    t = PAPER["text_scanning_realistic_dc"]


    def avg(rs, *keys):
        vals = []
        for r in rs:
            v = r
            for k in keys:
                v = v[k]
            vals.append(v)
        return float(np.mean(vals))


    rows = [
        ("T cell speed", avg(d, "motility", "mean_speed_um_per_min"), 11.0),
        ("Motility coefficient M", avg(d, "motility", "M_slope"), 102.0),
        ("Displacement at 25 min", avg(d, "motility", "mean_displacement_25min"), 108.0),
        ("Persistence time", avg(d, "motility", "furth_P_min"), 2.0),
        ("Contacts > 1 min, mean", avg(d, C, "duration_mean_over_1min_min"), 1.9),
        ("T cells scanned per DC (unique)", m6[C]["dc_unique_per_h"], 1240.0),
        ("DCs scanned per T cell (unique)", m6[C]["t_unique_per_h"], 59.0),
        ("T cells touching a 3× DC", big["dc_contact"]["t_cells_per_dc"], t["t_cells_in_contact_per_dc"]),
        ("3× DC surface on T cells", big["dc_contact"]["surface_fraction_t"], t["dc_surface_fraction_t"]),
    ]
    labels = [r[0] for r in rows][::-1]
    ratios = [r[1] / r[2] for r in rows][::-1]
    ypos = np.arange(len(rows))
    ax.axvspan(0.9, 1.1, color="#eef5fd", zorder=0)
    ax.axvline(1, color=INK2, lw=1)
    ax.hlines(ypos, 1, ratios, color=S1, lw=2)
    ax.plot(ratios, ypos, "o", color=S1, ms=8, mec="white", mew=1.5)
    for y, r, row in zip(ypos, ratios, rows[::-1]):
        def num(v):
            return f"{v:,.0f}" if v >= 50 else (f"{v:.2f}" if v < 1 else f"{v:.1f}")

        ax.annotate(f"{num(row[1])} vs {num(row[2])}", (r, y), xytext=(8 if r >= 1 else -8, 0), textcoords="offset points",
                    ha="left" if r >= 1 else "right", va="center", fontsize=7.5, color=INK2)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels)
    ax.set_xlim(0.6, 1.5)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("TissueSim ÷ paper (band: ±10 %)\n3× DC = 3× a sphere's surface")
    ax.set_title("F  Key numbers, default model", loc="left", fontsize=10, color=INK)


    fig.suptitle("Beltman et al. (2007) reproduced with TissueSim: lines = TissueSim, open circles = paper",
                 fontsize=12, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def mismatches(out):
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    ref = PAPER["fig2a_mean_displacement_um"]

    # A: the slow branch of Fig. 2A in the default model, and a mixture estimate.
    ax = axes[0, 0]
    fast = runs("default")
    t = np.array(fast[0]["msd"]["t_s"]) / 60
    y_fast = curve(fast, "msd", "mean_displacement")
    sq = np.sqrt(t[:len(y_fast)])
    keep = sq <= 5.0001
    for key, name, col, label in [("dt10", "dt10", S3, "Δt = 10 s"), ("dt5", "dt5", INK2, "Δt = 5 s")]:
        y = curve(runs(name), "msd", "mean_displacement")
        n = min(len(y), len(y_fast))
        ax.plot(sq[:n][keep[:n]], y[:n][keep[:n]], color=col, label=f"TissueSim, {label}")
        ax.plot(ref["sqrt_t"], ref[key], color=col, **PAPER_STYLE)
        # Fraction f of cells in the fast state that best fits the paper's points.
        idx = [int(np.argmin(np.abs(sq[:n] - s0))) for s0 in ref["sqrt_t"]]
        a, b = y_fast[idx], y[:n][idx]
        p = np.array(ref[key], float)
        f = float(np.clip(((p - b) @ (a - b)) / ((a - b) @ (a - b)), 0, 1))
        mix = f * y_fast[:n] + (1 - f) * y[:n]
        ax.plot(sq[:n][keep[:n]], mix[keep[:n]], color=col, ls=(0, (4, 3)), lw=1.5,
                label=f"estimate: {f:.0%} of cells fast")
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 30)
    ax.set_xlabel("square root of time (min$^{1/2}$)")
    ax.set_ylabel("mean displacement (µm)")
    ax.set_title("A  Fig. 2A, slow branch: our stuck cells do not move", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left", fontsize=7.5)

    # B: exact centres have no switch.
    ax = axes[0, 1]
    for key, col, label in [("dt20", S1, "20 s"), ("dt15", S2, "15 s"), ("dt10", S3, "10 s"), ("dt5", INK2, "5 s")]:
        rs = runs(f"exact-{key}")
        t = np.array(rs[0]["msd"]["t_s"]) / 60
        y = curve(rs, "msd", "mean_displacement")
        k = t[:len(y)] <= 25.01
        ax.plot(np.sqrt(t[:len(y)][k]), y[k], color=col, label=f"TissueSim, Δt = {label}")
        ax.plot(ref["sqrt_t"], ref[key], color=col, **PAPER_STYLE)
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 120)
    ax.set_xlabel("square root of time (min$^{1/2}$)")
    ax.set_ylabel("mean displacement (µm)")
    ax.set_title("B  Fig. 2A with exact centres: no switch", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left", fontsize=7.5)

    # C: speed against mu_max in the default model switches.
    ax = axes[0, 2]
    mu = np.arange(7)
    sp_def = [runs(f"mu{k}")[0]["motility"]["mean_speed_um_per_min"] for k in mu]
    sp_ex = [runs(f"exact-mu{k}")[0]["motility"]["mean_speed_um_per_min"] for k in mu]
    ax.plot(mu, sp_def, color=S1, marker="o", ms=6, mec="white", mew=1.5, label="TissueSim, default model")
    ax.plot(mu, sp_ex, color=INK2, lw=1.2, ls=(0, (4, 3)), label="TissueSim, exact centres")
    ax.plot(mu, PAPER["fig4bc_scan_vs_velocity"]["velocity_um_per_min"], color=INK, label="paper", **PAPER_STYLE)
    ax.set_xlabel("μ_max (10⁶, paper's units)")
    ax.set_ylabel("mean T cell speed (µm/min)")
    ax.set_ylim(0, 12)
    ax.set_title("C  Fig. 4B: default model jumps, paper rises smoothly", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left", fontsize=7.5)

    # D: scanning against DC surface overshoots at large surfaces.
    ax = axes[1, 0]
    ref4 = PAPER["fig4de_scan_vs_dc_surface"]
    surf = np.array(ref4["surface"])
    for key, col, label in [("dc_total_per_h", S2, "total"), ("dc_unique_per_h", S1, "unique")]:
        ys = [runs(f"surface{a}")[0][C][key] for a in surf]
        ax.plot(surf, ys, color=col, marker="o", ms=5, mec="white", mew=1.2, label=f"TissueSim, {label}")
        ax.plot(surf, ref4[key.replace("_per_h", "")], color=col, **PAPER_STYLE)
    ax.set_xlabel("DC target surface")
    ax.set_ylabel("T cells scanned per DC per hour")
    ax.plot([], [], color=INK, label="paper (open, same colour)", **PAPER_STYLE)
    ax.set_title("D  Fig. 4D: too much scanning by large DCs", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left", fontsize=7.5)
    ax.text(0.98, 0.04, "our T cells speed up with the DC surface\n(9.7 → 14.7 µm/min); the paper gives no speeds here",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color=INK2)

    # E: unique scanning at low speed (exact centres, against speed).
    ax = axes[1, 1]
    refb = PAPER["fig4bc_scan_vs_velocity"]
    ex = [runs(f"exact-mu{k}")[0] for k in mu]
    ax.plot([r["motility"]["mean_speed_um_per_min"] for r in ex], [r[C]["dc_unique_per_h"] for r in ex],
            color=S1, marker="o", ms=6, mec="white", mew=1.5, label="TissueSim, exact centres")
    ax.plot(refb["velocity_um_per_min"], refb["dc_unique"], color=INK, label="paper", **PAPER_STYLE)
    ax.set_xlabel("mean T cell speed (µm/min)")
    ax.set_ylabel("distinct T cells scanned per DC per hour")
    ax.set_title("E  Fig. 4B: DCs scan too many T cells when T cells barely move", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left", fontsize=7.5)
    ax.annotate("133 vs 20 at μ = 0: DC tentacles\nsweep over T cells that barely move", (0.45, 133), xytext=(4.5, 60),
                fontsize=7.5, color=INK2, va="center", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))

    # F: contact durations in the default model, log scale.
    ax = axes[1, 2]
    d = runs("default")
    h = np.sum([r[C]["duration_hist_10s"] for r in d], 0)[1:].astype(float)
    ph = np.array(PAPER["fig4a_contact_duration_histogram"]["counts"], float)
    h = h / h.sum()
    ph = ph / ph.sum()
    ax.bar(np.arange(len(h)) * 10 + 5, h, width=8, color=S1, label="TissueSim, default model")
    ax.plot(np.arange(len(ph)) * 10 + 5, ph, color=INK, label="paper", **PAPER_STYLE)
    ax.set_yscale("log")
    ax.set_xlim(0, 600)
    ax.set_ylim(1e-5, 0.5)
    ax.set_xlabel("contact duration (s)")
    ax.set_ylabel("fraction of contacts (log scale)")
    longest = max(r[C]["duration_max_min"] for r in d)
    ax.set_title("F  Fig. 4A: hump too early, contacts too long", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper right", fontsize=7.5)
    ax.text(0.98, 0.70, f"longest contact {longest:.0f} min\n(paper: about 10 min):\nstuck T cells next to DCs\n\npaper's histogram read\nto 300 s only",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=INK2)

    fig.suptitle("Beltman et al. (2007): what TissueSim does not reproduce. Lines/bars = TissueSim, open circles = paper",
                 fontsize=12, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    matches(out / "matches.png")
    mismatches(out / "mismatches.png")
    print(out / "matches.png", out / "mismatches.png")
