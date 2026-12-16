#!/usr/bin/env python3
"""Two summary figures of the Beltman et al. (2007) case study, from data/runs and
data/paper.json: what TissueSim reproduces (figures/matches.png) and what it does not
(figures/mismatches.png). Paper values are open circles, TissueSim lines or bars;
several seeds are averaged.

    python3 summary_figures.py

Needs numpy and matplotlib.
"""

import glob
import json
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
REF2A = PAPER["fig2a_mean_displacement_um"]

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


def mean(rs, *keys):
    vals = []
    for r in rs:
        v = r
        for k in keys:
            v = v[k]
        vals.append(v)
    return float(np.mean(vals))


def displacement(ax, name, col, key, label=None, annotate=True):
    """Mean displacement against sqrt(t) up to 25 min, with the paper's points."""
    rs = runs(name)
    t = np.array(rs[0]["msd"]["t_s"]) / 60
    y = curve(rs, "msd", "mean_displacement")
    keep = t[:len(y)] <= 25.01
    ax.plot(np.sqrt(t[:len(y)][keep]), y[keep], color=col, label=label)
    ax.plot(REF2A["sqrt_t"], REF2A[key], color=col, **PAPER_STYLE)
    if annotate:
        ax.annotate(f"Δt = {key[2:]} s", (5, y[keep][-1]), xytext=(4, 0), textcoords="offset points",
                    va="center", color=INK, fontsize=8)
    return y[keep][-1]


def sampling_error():
    """Relative standard error of a 30-cell mean displacement at 25 min (the paper's
    curves average 30 labelled cells): the spread over cells divided by the mean, in the
    default runs, over √30. The spread of a random walk's distance scales with its mean."""
    rel = [r["motility"]["displacement_25min_sd_cells"] / r["motility"]["mean_displacement_25min"]
           for r in runs("default")]
    return float(np.mean(rel)) / np.sqrt(30)


def axes_2a(ax, title, ymax=120):
    ax.set_xlim(0, 5.9)
    ax.set_xticks(range(6))
    ax.set_ylim(0, ymax)
    ax.set_xlabel("square root of time (min$^{1/2}$)")
    ax.set_ylabel("mean displacement (µm)")
    ax.set_title(title, loc="left", fontsize=10, color=INK)


DENSITIES = [("rods3000", "long-default-late", S1, "3000 rods"), ("rods1000", "long-rods1000-late", S2, "1000 rods"),
             ("rods0", "long-rods0-late", S3, "no rods")]


def streams(ax, block, xkey, scale, refb, refx, title, xlabel, xmax, dens=DENSITIES):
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


def matches(out):
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))

    # A: Fig. 2A: the slow branch at 5 s and the fast branch at 15 and 20 s.
    ax = axes[0, 0]
    ends = {key: displacement(ax, name, col, key) for name, col, key in
            [("dt5", INK2, "dt5"), ("dt15", S2, "dt15"), ("default", S1, "dt20")]}
    err = sampling_error()
    for key, col in (("dt5", INK2), ("dt15", S2), ("dt20", S1)):
        ax.errorbar(5, REF2A[key][-1], yerr=2 * err * REF2A[key][-1], color=col, capsize=3, lw=1.2, zorder=1)
    axes_2a(ax, "A  Fig. 2A: slow at Δt = 5 s, persistent at 15 and 20 s", ymax=130)
    ax.text(0.03, 0.97, "Default model, 3 seeds, at 25 min (µm):\n" + "\n".join(
        f"Δt = {k[2:]} s: {ends[k]:.0f} vs {REF2A[k][-1]:g}" for k in ("dt5", "dt15", "dt20"))
        + f"\nbars: ±2 s.e. of the paper's\n30-cell means (±{200 * err:.0f} %)",
        transform=ax.transAxes, va="top", fontsize=7.5, color=INK2)

    # B, C: Fig. 3, streams in steady state.
    streams(axes[0, 1], "angles_space", "distance_diam", 1, PAPER["fig3a_angle_vs_distance_deg"], "x",
            "B  Fig. 3A: streams in space, 3000 rods", "distance between T cells (cell diameters)", 10,
            DENSITIES[:1])
    streams(axes[0, 2], "angles_time", "lag_s", 60, PAPER["fig3b_angle_vs_lag_deg"], "x_min",
            "C  Fig. 3B: streams in time, 3000 rods", "time lag (min)", 15, DENSITIES[:1])

    # D: Fig. 4B: speed against mu_max, both models, the paper's mu.
    ax = axes[1, 0]
    mu = np.arange(7)
    ax.plot(mu, [mean(runs(f"exact-mu{k}"), "motility", "mean_speed_um_per_min") for k in mu], color=S1,
            marker="o", ms=6, mec="white", mew=1.5, label="TissueSim, exact centres")
    ax.plot(mu, [mean(runs(f"mu{k}"), "motility", "mean_speed_um_per_min") for k in mu], color=S2,
            marker="o", ms=5, mec="white", mew=1.2, lw=1.5, label="TissueSim, default model")
    ax.plot(mu, PAPER["fig4bc_scan_vs_velocity"]["velocity_um_per_min"], color=INK, label="paper", **PAPER_STYLE)
    ax.set_xlabel("μ_max (10⁶), the paper's values")
    ax.set_ylabel("mean T cell speed (µm/min)")
    ax.set_ylim(0, 12)
    ax.set_title("D  Fig. 4B: speed against the directional drive", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left")

    # E: Fig. 4A: contact durations, default model.
    ax = axes[1, 1]
    d = runs("default")
    h = np.sum([r[C]["duration_hist_10s"] for r in d], 0)[1:].astype(float)
    ph = np.array(PAPER["fig4a_contact_duration_histogram"]["counts"], float)
    n = len(ph)
    h = h[:n] / h[:n].sum()
    ph = ph / ph.sum()
    x = np.arange(n) * 10 + 5
    ax.bar(x, h, width=8, color=S1, label="TissueSim, default model")
    ax.plot(x, ph, color=INK, label="paper", **PAPER_STYLE)
    ax.set_xlim(0, 300)
    ax.set_xlabel("contact duration (s)")
    ax.set_ylabel("fraction of T cell–DC contacts")
    ax.set_title("E  Fig. 4A: brief contacts and a hump near 90 s", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper right")

    # F: key numbers as TissueSim / paper.
    ax = axes[1, 2]
    m6 = runs("mu6")
    big = runs("surface24000")
    t = PAPER["text_scanning_realistic_dc"]
    rows = [
        ("T cell speed (µm/min)", mean(d, "motility", "mean_speed_um_per_min"), 11.0),
        ("Persistence time (min)", mean(d, "motility", "furth_P_min"), 2.0),
        ("Contacts > 1 min, mean (min)", mean(d, C, "duration_mean_over_1min_min"), 1.9),
        ("Contacts, mean (min)", mean(d, C, "duration_mean_min"), 1.3),
        ("T cells scanned per DC (unique)", mean(m6, C, "dc_unique_per_h"), 1240.0),
        ("DCs scanned per T cell (unique)", mean(m6, C, "t_unique_per_h"), 59.0),
        ("T cells touching a 3× DC", mean(big, "dc_contact", "t_cells_per_dc"), t["t_cells_in_contact_per_dc"]),
        ("3× DC surface on T cells", mean(big, "dc_contact", "surface_fraction_t"), t["dc_surface_fraction_t"]),
    ]
    labels = [r[0] for r in rows][::-1]
    ratios = [r[1] / r[2] for r in rows][::-1]
    ypos = np.arange(len(rows))
    ax.axvspan(0.9, 1.1, color="#eef5fd", zorder=0)
    ax.axvline(1, color=INK2, lw=1)
    ax.hlines(ypos, 1, ratios, color=S1, lw=2)
    ax.plot(ratios, ypos, "o", color=S1, ms=8, mec="white", mew=1.5)

    def num(v):
        return f"{v:,.0f}" if v >= 50 else (f"{v:.2f}" if v < 1 else f"{v:.1f}")

    for y, r, row in zip(ypos, ratios, rows[::-1]):
        ax.annotate(f"{num(row[1])} vs {num(row[2])}", (r, y), xytext=(8 if r >= 1 else -8, 0),
                    textcoords="offset points", ha="left" if r >= 1 else "right", va="center",
                    fontsize=7.5, color=INK2)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels)
    ax.set_xlim(0.6, 1.5)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("TissueSim ÷ paper (band: ±10 %)\n3× DC = 3× a sphere's surface")
    ax.set_title("F  Key numbers, default model", loc="left", fontsize=10, color=INK)

    fig.suptitle("Beltman et al. (2007) reproduced with TissueSim: lines/bars = TissueSim, open circles = paper",
                 fontsize=12, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=200)
    plt.close(fig)


def mismatches(out):
    fig, axes = plt.subplots(2, 2, figsize=(12, 9.5))
    axes = axes.ravel()

    # A: Delta t = 10 s is between the branches.
    ax = axes[0]
    end10 = displacement(ax, "dt10", S3, "dt10")
    displacement(ax, "dt5", INK2, "dt5")
    axes_2a(ax, "A  Fig. 2A: at Δt = 10 s many cells keep moving", ymax=70)
    ax.text(0.03, 0.97, f"Default model: {end10:.0f} vs 24 µm at 25 min.\nNo stop rule tried gets Δt = 10 s and\nthe fast branch together (panel B).",
            transform=ax.transAxes, va="top", fontsize=7.5, color=INK2)

    # B: the three ways of measuring a displacement, against the paper, for every dt.
    ax = axes[1]
    dts = [5, 10, 15, 20]
    err = sampling_error()
    for prefix, col, label in [("", S1, "default: exact centres, stop below 1.5 µm"),
                               ("rounded-", S2, "centres rounded to sites"),
                               ("exact-", S3, "exact centres, no stop rule")]:
        ys = [mean(runs("default" if (dt == 20 and not prefix) else f"{prefix}dt{dt}"), "motility",
                   "mean_displacement_25min") for dt in dts]
        ax.plot(dts, ys, color=col, marker="o", ms=5, mec="white", mew=1.2, label=label)
    ref = np.array([REF2A[f"dt{dt}"][-1] for dt in dts])
    ax.errorbar(dts, ref, yerr=2 * err * ref, color=INK, capsize=3, lw=1.2,
                label="paper (±2 s.e. of 30 cells)", **PAPER_STYLE)
    ax.set_xticks(dts)
    ax.set_xlim(3, 22)
    ax.set_ylim(0, 125)
    ax.set_xlabel("Δt, interval between target-direction updates (s)")
    ax.set_ylabel("mean displacement at 25 min (µm)")
    ax.set_title("B  Fig. 2A at 25 min: no rule fits all four Δt", loc="left", fontsize=10, color=INK)
    ax.legend(loc="lower right", fontsize=7.5)

    # C: streams in sparser networks, in time.
    streams(axes[2], "angles_time", "lag_s", 60, PAPER["fig3b_angle_vs_lag_deg"], "x_min",
            "C  Fig. 3B: streams too strong in sparser networks", "time lag (min)", 15, DENSITIES[1:])
    sp = [mean(runs(n), "motility", "mean_speed_um_per_min") for _, n, _, _ in DENSITIES[1:]]
    axes[2].text(0.98, 0.45, f"T cell speeds {sp[0]:.1f} and {sp[1]:.1f} µm/min at the paper's\n"
                 "μ_max = 4.5 and 4 × 10⁶; the paper gives none",
                 transform=axes[2].transAxes, ha="right", va="bottom", fontsize=7, color=INK2)

    # D: scanning by large DCs.
    ax = axes[3]
    ref4 = PAPER["fig4de_scan_vs_dc_surface"]
    surf = np.array(ref4["surface"])
    for key, col, label in [("dc_total_per_h", S2, "total"), ("dc_unique_per_h", S1, "unique")]:
        ys = [mean(runs(f"surface{a}"), C, key) for a in surf]
        ax.plot(surf, ys, color=col, marker="o", ms=5, mec="white", mew=1.2, label=f"TissueSim, {label}")
        ax.plot(surf, ref4[key.replace("_per_h", "")], color=col, **PAPER_STYLE)
    ax.plot([], [], color=INK, label="paper (open, same colour)", **PAPER_STYLE)
    sp = [mean(runs(f"surface{a}"), "motility", "mean_speed_um_per_min") for a in (8000, 24000)]
    ax.set_xlabel("DC target surface")
    ax.set_ylabel("T cells scanned per DC per hour")
    ax.set_title("D  Fig. 4D: too much scanning by large DCs", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left", fontsize=7.5)
    ax.text(0.98, 0.04, f"our T cells speed up with the DC surface\n({sp[0]:.1f} → {sp[1]:.1f} µm/min); the paper gives no speeds here",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color=INK2)

    fig.suptitle("Beltman et al. (2007): what TissueSim does not reproduce. Lines = TissueSim, open circles = paper",
                 fontsize=12, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    out = HERE / "figures"
    out.mkdir(exist_ok=True)
    matches(out / "matches.png")
    mismatches(out / "mismatches.png")
    print(out / "matches.png", out / "mismatches.png")
