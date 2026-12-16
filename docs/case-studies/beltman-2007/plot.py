#!/usr/bin/env python3
"""Figures of the Beltman et al. (2007) case study, against the paper's values
(`data/paper.json`).

    python3 plot.py OUT_DIR DATA_DIR [RUN_DIR]

DATA_DIR holds the JSON files written by `analyse.py`, named by run:

* `default-s*.json`              the default model (Figs. 1, 2, 4A, 5)
* `dt{5,10,15}-s*.json`          target-direction intervals (Fig. 2A)
* `rounded-dt{5,10,15,20}-s*.json`, `exact-dt{5,10,15,20}-s*.json` the same with
  rounded centres and with exact centres and no stop rule
* `long-{default,rods1000,rods0}-late-s*.json`  minutes 60–100 of 100-min runs with
                                 3000, 1000 and no rods (Fig. 3, Fig. S1A)
* `mu{0..6}-s*.json`             μ_max = 0..6 × 10⁶, 15 min (Fig. 4B, C)
* `surface{8000..24000}-s*.json` DC target surface, 15 min (Fig. 4D, E)

Several seeds of a run are averaged. Writes fig2.png, fig3.png, fig4.png, fig5.png and
summary.json into OUT_DIR, and with RUN_DIR (a run directory of the default model,
with its tracks and views) fig1.png: the top view of the labelled cells (Fig. 1A), the
slice z = 50 µm at 18:00 (Fig. 1B) and 10-min tracks of the labelled T cells (Fig. 2C).
Needs numpy and matplotlib.

The contact statistics are those of `CONTACTS` (see analyse.py).
"""

import glob
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).parent
# The contact definition compared with Fig. 4 (see analyse.py and the case study).
CONTACTS = "contacts_faces_10s"
PAPER = json.loads((HERE / "data" / "paper.json").read_text())
OURS = dict(color="C0", lw=1.6)
THEIRS = dict(color="k", ls="none", marker="o", mfc="white", ms=5)


def load(data, name):
    """The seeds of run `name`, or []."""
    return [json.loads(Path(f).read_text()) for f in sorted(glob.glob(f"{data}/{name}-s*.json"))]


def mean_curve(runs, *keys):
    ys = []
    for r in runs:
        v = r
        for k in keys:
            v = v[k]
        ys.append(np.array([np.nan if x is None else x for x in v], float))
    n = min(len(y) for y in ys)
    return np.nanmean([y[:n] for y in ys], 0)


def mean_value(runs, *keys):
    vals = []
    for r in runs:
        v = r
        for k in keys:
            v = v[k]
        vals.append(v)
    return float(np.mean(vals)), float(np.std(vals)) if len(vals) > 1 else 0.0


def fig2(data, out, summary):
    """Fig. 2A three times: the Δt series of the default model (exact centres, a stop
    below 1.5 µm), with rounded centres (`rounded-dt*`) and with exact centres and no
    stop rule (`exact-dt*`)."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), sharey=True)
    ref = PAPER["fig2a_mean_displacement_um"]
    colors = {"dt5": "k", "dt10": "C3", "dt15": "C2", "dt20": "C0"}
    for ax, prefix, title in [
        (axes[0], "", "A  Default model (stop below 1.5 µm)"),
        (axes[1], "rounded-", "B  Rounded centres"),
        (axes[2], "exact-", "C  Exact centres, no stop rule"),
    ]:
        for key in ["dt5", "dt10", "dt15", "dt20"]:
            name = "default" if (key == "dt20" and not prefix) else prefix + key
            runs = load(data, name)
            ax.plot(ref["sqrt_t"], ref[key], color=colors[key], ls="none", marker="o",
                    mfc="white", ms=5)
            if not runs:
                continue
            t = np.array(runs[0]["msd"]["t_s"]) / 60
            y = mean_curve(runs, "msd", "mean_displacement")
            n = min(len(t), len(y))
            keep = t[:n] <= 25.01
            ax.plot(np.sqrt(t[:n][keep]), y[keep], color=colors[key], lw=1.6,
                    label=f"Δt = {key[2:]} s")
            summary.setdefault("fig2a" + ("_" + prefix.rstrip("-") if prefix else ""), {})[key] = {
                "M_slope": mean_value(runs, "motility", "M_slope"),
                "M_msd_10_25min": mean_value(runs, "motility", "M_msd_10_25min"),
                "displacement_25min": mean_value(runs, "motility", "mean_displacement_25min"),
                "speed": mean_value(runs, "motility", "mean_speed_um_per_min"),
                "persistence_min": mean_value(runs, "motility", "furth_P_min"),
                "paper_M": PAPER["fig2a_motility_coefficient_um2_per_min"][key],
                "paper_displacement_25min": ref[key][-1],
            }
        ax.plot([], [], **THEIRS, label="paper (Fig. 2A)")
        ax.set_xlabel("square root of time (min$^{1/2}$)")
        ax.set_xlim(0, 5)
        ax.set_ylim(0, 120)
        ax.legend(fontsize=8, frameon=False, loc="upper left")
        ax.set_title(title, loc="left", fontsize=10)
    axes[0].set_ylabel("mean displacement (µm)")
    fig.tight_layout()
    fig.savefig(out / "fig2.png", dpi=150)
    plt.close(fig)


def fig3(data, out, summary):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    ref_a, ref_b = PAPER["fig3a_angle_vs_distance_deg"], PAPER["fig3b_angle_vs_lag_deg"]
    colors = {"rods3000": "C2", "rods1000": "C3", "rods0": "C0"}
    # The late window (60-100 min) of the 100-min runs: the streams in steady state.
    for key, name in [("rods3000", "long-default-late"), ("rods1000", "long-rods1000-late"),
                      ("rods0", "long-rods0-late")]:
        runs = load(data, name)
        if not runs or "angles_space" not in runs[0]:
            continue
        x = np.array(runs[0]["angles_space"]["distance_diam"])
        y = mean_curve(runs, "angles_space", "angle_deg")
        # Bins with few pairs (cells much closer than a diameter) are noise.
        y[np.array(runs[0]["angles_space"]["pairs"]) < 2000] = np.nan
        axes[0].plot(x, y, color=colors[key], lw=1.2, label=f"{key[4:]} rods")
        axes[0].plot(ref_a["x"], ref_a[key], color=colors[key], ls="none", marker="o",
                     mfc="white", ms=5)
        lag = np.array(runs[0]["angles_time"]["lag_s"]) / 60
        yb = mean_curve(runs, "angles_time", "angle_deg")
        # Lag 0 holds only pairs of different cells at the same time: not plotted.
        yb[0] = np.nan
        axes[1].plot(lag, yb, color=colors[key], lw=1.2)
        axes[1].plot(ref_b["x_min"], ref_b[key], color=colors[key], ls="none", marker="o",
                     mfc="white", ms=5)

        def at(xs, ys, x0):
            return float(np.nanmean(ys[(xs >= x0 - 0.15) & (xs <= x0 + 0.15)]))

        t = np.array(runs[0]["msd"]["t_s"]) / 60
        md = mean_curve(runs, "msd", "mean_displacement")
        keep = t <= 25.01
        axes[2].plot(np.sqrt(t[keep]), md[keep], color=colors[key], lw=1.6,
                     label=f"{key[4:]} rods, {mean_value(runs, 'motility', 'mean_speed_um_per_min')[0]:.1f} µm/min")
        summary.setdefault("fig3", {})[key] = {
            "space": {str(x0): at(x, y, x0) for x0 in ref_a["x"]},
            "time": {str(x0): at(lag, yb, x0) for x0 in ref_b["x_min"]},
            "paper_space": dict(zip(map(str, ref_a["x"]), ref_a[key])),
            "paper_time": dict(zip(map(str, ref_b["x_min"]), ref_b[key])),
        }
    for ax in axes[:2]:
        ax.axhline(90, color="k", ls="--", lw=0.8)
        ax.set_ylim(0, 100)
        ax.set_ylabel("angle between displacement vectors (°)")
    axes[0].plot([], [], **THEIRS, label="paper (Fig. 3A, B)")
    axes[0].legend(fontsize=8, frameon=False, loc="lower right")
    axes[0].set_xlim(0, 10)
    axes[0].set_xlabel("spatial distance (cell diameters)")
    axes[1].set_xlim(0, 15)
    axes[1].set_xlabel("temporal distance (min)")
    axes[0].set_title("A  Spatial correlation (Fig. 3A), 60–100 min", loc="left", fontsize=10)
    axes[1].set_title("B  Temporal correlation (Fig. 3B), 60–100 min", loc="left", fontsize=10)
    axes[2].set_title("C  Displacement and network density (Fig. S1A)", loc="left", fontsize=10)
    axes[2].set_xlabel("square root of time (min$^{1/2}$)")
    axes[2].set_ylabel("mean displacement (µm)")
    axes[2].set_xlim(0, 5)
    axes[2].set_ylim(bottom=0)
    axes[2].legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(out / "fig3.png", dpi=150)
    plt.close(fig)


def fig4(data, out, summary):
    fig, axes = plt.subplots(3, 2, figsize=(10, 11))
    ax = axes[0, 0]
    runs = load(data, "default")
    ref = PAPER["fig4a_contact_duration_histogram"]
    if runs:
        hist = np.sum([r[CONTACTS]["duration_hist_10s"] for r in runs], 0)
        if CONTACTS.endswith("10s"):
            # Sampled every 10 s, a contact seen in k samples lasts 10k s; the paper's
            # first bar holds the shortest contacts, so bar k is "seen in k + 1 samples".
            hist = hist[1:]
        hist = hist / hist.sum()
        edges = np.arange(len(hist)) * 10
        ax.bar(edges + 5, hist, width=9, color="C0", label="TissueSim")
        paper = np.array(ref["counts"], float)
        ax.plot(np.arange(len(paper)) * 10 + 5, paper / paper.sum(), **THEIRS,
                label="paper (Fig. 4A)")
        ax.set_xlim(0, 500)
        ax.set_xlabel("contact duration (s; bar k: seen in k + 1 samples 10 s apart)")
        ax.set_ylabel("fraction of contacts")
        ax.legend(fontsize=8, frameon=False)
        summary["fig4a"] = {
            "mean_min": mean_value(runs, CONTACTS, "duration_mean_min"),
            "mean_over_1min_min": mean_value(runs, CONTACTS, "duration_mean_over_1min_min"),
            "max_min": mean_value(runs, CONTACTS, "duration_max_min"),
            "paper_mean_min": ref["mean_min_text"],
            "paper_mean_over_1min_min": ref["mean_over_1min_min_text"],
            "t_cells_per_dc": mean_value(runs, "dc_contact", "t_cells_per_dc"),
            "dc_surface_fraction_t": mean_value(runs, "dc_contact", "surface_fraction_t"),
            "rates_1s": {k: mean_value(runs, "contacts", k) for k in
                         ["dc_total_per_h", "dc_unique_per_h", "t_total_per_h", "t_unique_per_h"]},
            "rates_10s": {k: mean_value(runs, "contacts_sampled_10s", k) for k in
                          ["dc_total_per_h", "dc_unique_per_h", "t_total_per_h", "t_unique_per_h"]},
        }
    ax.set_title("A  Contact durations (Fig. 4A)", loc="left", fontsize=10)
    axes[0, 1].axis("off")
    for row, (sweep, xkey, names, refkey) in enumerate([
        ("velocity", "velocity_um_per_min", [f"mu{k}" for k in range(7)], "fig4bc_scan_vs_velocity"),
        ("surface", "surface", [f"surface{s}" for s in range(8000, 24001, 2000)], "fig4de_scan_vs_dc_surface"),
    ], start=1):
        ref = PAPER[refkey]
        xs, cols = [], {k: [] for k in ["dc_total_per_h", "dc_unique_per_h", "t_total_per_h", "t_unique_per_h"]}
        for name in names:
            runs = load(data, name)
            if not runs:
                continue
            if sweep == "velocity":
                xs.append(mean_value(runs, "motility", "mean_speed_um_per_min")[0])
            else:
                xs.append(float(name.replace("surface", "")))
            for k in cols:
                cols[k].append(mean_value(runs, CONTACTS, k)[0])
        exact = None
        if sweep == "velocity":
            ex = [load(data, f"exact-mu{k}") for k in range(7)]
            if all(ex):
                exact = ([mean_value(r, "motility", "mean_speed_um_per_min")[0] for r in ex],
                         {k: [mean_value(r, CONTACTS, k)[0] for r in ex] for k in cols})
        for col, who in enumerate(["dc", "t"]):
            ax = axes[row, col]
            if xs:
                ax.plot(xs, cols[f"{who}_total_per_h"], "C0--v", label="total (TissueSim)")
                ax.plot(xs, cols[f"{who}_unique_per_h"], "C0-o", label="unique (TissueSim)")
            if exact:
                ax.plot(exact[0], exact[1][f"{who}_total_per_h"], "C1--v", ms=4, label="total (exact centres)")
                ax.plot(exact[0], exact[1][f"{who}_unique_per_h"], "C1-o", ms=4, label="unique (exact centres)")
            ax.plot(ref[xkey], ref[f"{who}_total"], "kv", mfc="white", ls="none", label="total (paper)")
            ax.plot(ref[xkey], ref[f"{who}_unique"], "ko", mfc="white", ls="none", label="unique (paper)")
            ax.set_xlabel("mean T cell velocity (µm/min)" if sweep == "velocity" else "DC target surface")
            ax.set_ylabel("T cells scanned per DC per hour" if who == "dc" else "DCs scanned per T cell per hour")
            ax.legend(fontsize=7, frameon=False)
            panel = "BCDE"[2 * (row - 1) + col]
            ax.set_title(f"{panel}  (Fig. 4{panel}, 15-min runs)", loc="left", fontsize=10)
        summary.setdefault("fig4_sweeps", {})[sweep] = {"x": xs, **cols}
    fig.tight_layout()
    fig.savefig(out / "fig4.png", dpi=150)
    plt.close(fig)


def fig5(data, out):
    runs = load(data, "default")
    if not runs or "velocity_series" not in runs[0]:
        return
    series = runs[0]["velocity_series"]
    colors = ["C3", "C2", "orange", "C0", "m", "c"]
    fig, axes = plt.subplots(3, 6, figsize=(14, 6), sharey="row")
    for k, s in enumerate(series):
        t = np.arange(len(s["speed"])) * 10 / 60
        axes[0, k].plot(t, s["speed"], color=colors[k], lw=0.8)
        axes[0, k].set_ylim(0, 35)
        for row, key in [(1, "acf_64"), (2, "acf_all")]:
            lag = np.arange(len(s[key])) * 10 / 60
            keep = lag <= 10.5
            axes[row, k].plot(lag[keep], np.array(s[key])[keep], color=colors[k], lw=0.8)
            axes[row, k].axhline(0, color="k", lw=0.5)
            axes[row, k].set_ylim(-0.5, 1)
    axes[0, 0].set_ylabel("velocity (µm/min)")
    axes[1, 0].set_ylabel("autocorrelation\n(first 64 points)")
    axes[2, 0].set_ylabel("autocorrelation\n(all points)")
    for k in range(6):
        axes[0, k].set_xlabel("time (min)")
        axes[2, k].set_xlabel("lag (min)")
    fig.suptitle("Velocity fluctuations of six simulated T cells (cf. Fig. 5B)", fontsize=11)
    fig.tight_layout()
    fig.savefig(out / "fig5.png", dpi=150)
    plt.close(fig)


def fig1(run, out):
    """Fig. 1A (top view of 30 labelled T cells and 10 labelled DCs), Fig. 1B (slice at
    18:00) and Fig. 2C (10-min tracks of the labelled T cells, starts aligned)."""
    info = json.loads((run / "run.json").read_text())
    start = info["start_mcs"]
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.3))
    view = np.genfromtxt(run / f"projection_{start}.csv", delimiter=",", names=True)
    img = np.zeros((100, 100, 3))
    for x, y, t in zip(view["x"].astype(int), view["y"].astype(int), view["type"].astype(int)):
        img[y, x] = (0.9, 0.1, 0.1) if t == 1 else (0.1, 0.8, 0.1)
    axes[0].imshow(img, origin="lower")
    axes[0].set_title("A  Top view, labelled cells, 00:00", loc="left", fontsize=10)
    t18 = start + 1080
    if (run / f"slice_{t18}.csv").exists():
        sl = np.loadtxt(run / f"slice_{t18}.csv", delimiter=",").astype(int)
        palette = np.array([(0, 0, 0), (0.1, 0.1, 0.85), (0.95, 0.85, 0.1), (1, 1, 1)])
        axes[1].imshow(palette[sl], origin="lower")
        axes[1].set_title("B  Slice z = 50 µm, 18:00", loc="left", fontsize=10)
    times, cells, p = _tracks(run)
    n = min(int(600 / 10) + 1, p.shape[1])
    for k in range(30):
        tr = p[k, :n] - p[k, 0]
        axes[2].plot(tr[:, 0], tr[:, 1], lw=0.8)
        axes[3].plot(tr[:, 0], tr[:, 2], lw=0.8)
    for ax, lab in [(axes[2], "C  Tracks, xy (10 min)"), (axes[3], "D  Tracks, xz (10 min)")]:
        ax.set_xlim(-100, 100)
        ax.set_ylim(-100, 100)
        ax.set_aspect("equal")
        ax.axhline(0, color="k", lw=0.5)
        ax.axvline(0, color="k", lw=0.5)
        ax.set_title(lab, loc="left", fontsize=10)
        ax.set_xlabel("µm")
    for ax in axes[:2]:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(out / "fig1.png", dpi=150)
    plt.close(fig)


def _tracks(run):
    sys.path.insert(0, str(HERE))
    from analyse import load_tracks  # noqa: E402

    return load_tracks(run)


def main():
    out, data = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    summary = {}
    if len(sys.argv) > 3:
        fig1(Path(sys.argv[3]), out)
    fig2(data, out, summary)
    fig3(data, out, summary)
    fig4(data, out, summary)
    fig5(data, out)
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1)[:4000])


if __name__ == "__main__":
    main()
