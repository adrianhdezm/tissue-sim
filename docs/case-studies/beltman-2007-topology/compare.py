#!/usr/bin/env python3
"""Side-by-side comparison of the runs with the paper's figures (data/paper.json).

    python3 compare.py OUT_DIR RUNS_DIR

RUNS_DIR holds the runs of run.sh, named NAME or NAME-seedN: dt-5, dt-10, dt-15,
default (Δt = 20 s), rods-1000, no-rods (40 min each), mu-0 … mu-5000 and surface-8000 …
surface-24000 (15 min), and the 3-h runs of Fig. 3 (long-default-sN, long-rods-1000-sN,
long-no-rods-sN). Seeds of one condition are averaged. Writes
figures/compare_fig2.png, compare_fig3.png, compare_fig4.png and figures/compare.md, and
prints the table.

Conventions (see the README):
* Fig. 3: the last 40 min of the 3-h runs, once the flow of the sparse networks has
  formed; displacements between consecutive 10-s records;
* Fig. 3B: every pair of records within 3 µm of a fixed location (a T cell's position at
  the start of the window), the same cell's included;
* scanning rates (Fig. 4B-E): contacts that begin in the first 15 min, per hour; unique:
  distinct T cell-DC pairs among them.
"""

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import analyze as A  # noqa: E402

HERE = Path(__file__).parent
PAPER = json.loads((HERE / "data" / "paper.json").read_text())
START = A.START


def seeds_of(runs, name):
    return [r for n, r in sorted(runs.items()) if n == name or n.startswith(name + "-seed")]


def displacement_curve(P):
    k = min(P.shape[1] - 1, 150)
    md = A.displacement_from_start(P, k)
    return np.arange(k + 1) * A.STEP / 60.0, md


def spatial(P, bin_d=0.05):
    # Displacement over one 10-s record, every 60 s.
    return A.spatial_correlation(P, lag_k=1, every_k=6, bin_d=bin_d)


def scans(run, window_s=900):
    eps = A.read_contacts(run)
    with open(run / "dcs.csv") as f:
        n_dc = len({r["id"] for r in csv.DictReader(f)})
    tr = A.read_tracks(run, until=START + window_s)
    ids, P = A.stack(tr)
    inside = [(a, b) for a, b, s, e in eps if START < s <= START + window_s]
    h = window_s / 3600.0
    total, unique = len(inside), len(set(inside))
    return {
        "speed": float(A.speeds(P).mean()),
        "dc_total": total / n_dc / h, "dc_unique": unique / n_dc / h,
        "t_total": total / len(ids) / h, "t_unique": unique / len(ids) / h,
        "surface": A.mean_dc_surface(run, until=START + window_s),
    }


def mean_of(dicts):
    return {k: float(np.mean([d[k] for d in dicts])) for k in dicts[0]}


def main():
    out, runs_dir = Path(sys.argv[1]), Path(sys.argv[2])
    figs = out / "figures"
    figs.mkdir(parents=True, exist_ok=True)
    runs = {p.name: p for p in runs_dir.iterdir() if (p / "done.json").exists()}
    rows = ["| Observable | Paper | TissueSim |", "|---|---|---|"]
    data = out / "data"
    curves3, curves4 = [], []
    stacks = {}

    def late(name):
        """Fig. 3: the last 40 min of the 3-h runs (long-NAME-sN), once the flow has
        formed; the 40-min runs if there are none."""
        rs = [r for n, r in sorted(runs.items()) if n.startswith(f"long-{name}-s")]
        if not rs:
            return tracks(name)
        return [A.stack(A.read_tracks(r))[1][:, -241:] for r in rs]

    def tracks(name):
        if name not in stacks:
            stacks[name] = [A.stack(A.read_tracks(r))[1] for r in seeds_of(runs, name)]
        return stacks[name]

    # ------------------------------------------------------------ Fig. 2A
    pa = PAPER["fig2a_mean_displacement_um"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    cols = {"dt5": "black", "dt10": "red", "dt15": "green", "dt20": "blue"}
    names = {"dt5": "dt-5", "dt10": "dt-10", "dt15": "dt-15", "dt20": "default"}
    for key, col in cols.items():
        ax[0].plot(pa["sqrt_t"], pa[key], "o-", color=col, mfc="none", label=f"Δt = {key[2:]} s")
        Ps = tracks(names[key])
        if not Ps:
            continue
        curves = [displacement_curve(P) for P in Ps]
        t, md = curves[0][0], np.mean([c[1] for c in curves], axis=0)
        ax[1].plot(np.sqrt(t), md, color=col, label=f"Δt = {key[2:]} s")
        i25 = np.argmin(np.abs(t - 25))
        msd = np.mean([A.msd_all_origins(P, min(P.shape[1] - 1, 150)) for P in Ps], axis=0)
        M = A.motility_coefficient(msd)
        sp = np.mean([A.speeds(P).mean() for P in Ps])
        rows.append(f"| Fig. 2A: displacement at 25 min, Δt = {key[2:]} s (µm) | {pa[key][-1]} | {md[i25]:.0f} |")
        rows.append(f"| Fig. 2A: M, Δt = {key[2:]} s (µm²/min) | {PAPER['fig2a_motility_coefficient_um2_per_min'][key]} | {M:.0f} (speed {sp:.1f} µm/min) |")
    for a, t in zip(ax, ("paper", "TissueSim")):
        a.set_title(f"Fig. 2A, {t}")
        a.set_xlabel("square root of time (min$^{1/2}$)")
        a.set_xlim(0, 5)
        a.legend(fontsize=8)
    ax[0].set_ylabel("mean displacement (µm)")
    fig.tight_layout()
    fig.savefig(figs / "compare_fig2.png", dpi=120)
    plt.close(fig)

    # ------------------------------------------------------------ Fig. 3
    topo = {"rods3000": ("default", "green", "3000 rods"), "rods1000": ("rods-1000", "red", "1000 rods"),
            "rods0": ("no-rods", "blue", "no rods")}
    fig, ax = plt.subplots(2, 2, figsize=(11, 8), sharey=True)
    p3a, p3b = PAPER["fig3a_angle_vs_distance_deg"], PAPER["fig3b_angle_vs_lag_deg"]
    for key, (name, col, lab) in topo.items():
        ax[0, 0].plot(p3a["x"], p3a[key], "o-", color=col, mfc="none", label=lab)
        ax[1, 0].plot(p3b["x_min"], p3b[key], "o-", color=col, mfc="none", label=lab)
        Ps = late(name)
        if not Ps:
            continue
        sp = [spatial(P) for P in Ps]
        x, a = sp[0][0], np.nanmean([s[1] for s in sp], axis=0)
        near = x >= 0.5  # closer pairs are mostly one cell with itself: lattice noise
        ax[0, 1].plot(x[near], a[near], color=col, lw=1, label=lab)
        tp = [A.temporal_correlation(P) for P in Ps]
        xt, at = tp[0][0], np.nanmean([s[1] for s in tp], axis=0)
        ax[1, 1].plot(xt, at, color=col, lw=1, label=lab)
        curves3 += [(name, "distance_diameters", float(u), float(w)) for u, w in zip(x, a)]
        curves3 += [(name, "lag_min", float(u), float(w)) for u, w in zip(xt, at)]
        far = np.nanmean(a[x > 5])
        lag_late = np.nanmean(at[(xt >= 5) & (xt <= 14)])
        rows.append(f"| Fig. 3A: angle beyond 5 diameters, {lab} (°) | {np.mean(p3a[key][-2:]):.0f} | {far:.0f} |")
        rows.append(f"| Fig. 3A: minimum near 1 diameter, {lab} (°) | {min(p3a[key]):.0f} | {np.nanmin(a[(x > 0.5) & (x < 2)]):.0f} |")
        rows.append(f"| Fig. 3B: angle at the shortest lag (20 s here), {lab} (°) | {p3b[key][0]} | {at[2]:.0f} |")
        rows.append(f"| Fig. 3B: angle at 5–14 min, {lab} (°) | {np.mean(p3b[key][-3:]):.0f} | {lag_late:.0f} |")
    for a in ax.ravel():
        a.axhline(90, ls="--", color="k", lw=0.6)
        a.set_ylim(0, 100)
        a.legend(fontsize=8, loc="lower right")
    ax[0, 0].set_title("Fig. 3A, paper")
    ax[0, 1].set_title("Fig. 3A, TissueSim")
    ax[1, 0].set_title("Fig. 3B, paper")
    ax[1, 1].set_title("Fig. 3B, TissueSim")
    for a in ax[0]:
        a.set_xlim(0, 10)
        a.set_xlabel("spatial distance (cell diameters)")
    for a in ax[1]:
        a.set_xlim(0, 15)
        a.set_xlabel("temporal distance (min)")
    for a in ax[:, 0]:
        a.set_ylabel("angle displacement vectors (°)")
    fig.tight_layout()
    fig.savefig(figs / "compare_fig3.png", dpi=120)
    plt.close(fig)

    # ------------------------------------------------------------ Fig. 4
    fig, ax = plt.subplots(1, 5, figsize=(24, 4.4))
    p4a = PAPER["fig4a_contact_duration_histogram"]
    pc = np.array(p4a["counts"], float)
    ax[0].bar(np.arange(len(pc)) * 10 + 5, pc / pc.sum(), width=9, color="none", edgecolor="k", label="paper")
    durs = []
    for r in seeds_of(runs, "default"):
        eps = A.read_contacts(r)
        durs.append(np.array([e - s for _, _, s, e in eps if START < s and e is not None and e <= START + 900]))
    if durs:
        d = np.concatenate(durs)
        # A contact seen in one 10-s sample lasts 10 s: the paper's first bar.
        h, _ = np.histogram(d, bins=np.arange(5, len(pc) * 10 + 15, 10))
        ax[0].step(np.arange(len(h) + 1) * 10, np.append(h, h[-1]) / len(d), where="post", color="C0", label="TissueSim")
        rows.append(f"| Fig. 4A: mean contact (min) | {p4a['mean_min_text']} | {d.mean() / 60:.2f} |")
        rows.append(f"| Fig. 4A: mean of contacts > 1 min (min) | {p4a['mean_over_1min_min_text']} | {d[d > 60].mean() / 60:.2f} |")
        rows.append(f"| Fig. 4A: share of contacts ≤ 10 s | {pc[0] / pc.sum():.2f} | {np.mean(d <= 10):.2f} |")
    ax[0].set_xlabel("contact duration (s)")
    ax[0].set_ylabel("fraction of contacts")
    ax[0].set_title("Fig. 4A (first 15 min)")
    ax[0].legend(fontsize=8)
    p4bc, p4de = PAPER["fig4bc_scan_vs_velocity"], PAPER["fig4de_scan_vs_dc_surface"]
    mus = []
    for mu in (0, 1000, 2000, 3000, 4000, 5000, 6000):
        name = "default" if mu == 6000 else f"mu-{mu}"
        rs = seeds_of(runs, name)
        if rs:
            mus.append(mean_of([scans(r) for r in rs]))
    surfs = []
    for s in p4de["surface"]:
        name = "default" if s == 12000 else f"surface-{s}"
        rs = seeds_of(runs, name)
        if rs:
            surfs.append(mean_of([dict(scans(r), target=float(s)) for r in rs]))
    for a, (pk, xs, xk, pxk, ylab) in zip(ax[1:], (
            ("dc", mus, "speed", "velocity_um_per_min", "scan rate DCs (T cells h$^{-1}$)"),
            ("t", mus, "speed", "velocity_um_per_min", "scan rate T cells (DCs h$^{-1}$)"),
            ("dc", surfs, "target", "surface", "scan rate DCs (T cells h$^{-1}$)"),
            ("t", surfs, "target", "surface", "scan rate T cells (DCs h$^{-1}$)"))):
        src = p4bc if xk == "speed" else p4de
        a.plot(src[pxk], src[f"{pk}_total"], "v--", color="k", mfc="none", label="paper total")
        a.plot(src[pxk], src[f"{pk}_unique"], "o-", color="k", mfc="none", label="paper unique")
        if xs:
            a.plot([r[xk] for r in xs], [r[f"{pk}_total"] for r in xs], "v--", color="C0", label="TissueSim total")
            a.plot([r[xk] for r in xs], [r[f"{pk}_unique"] for r in xs], "o-", color="C0", label="TissueSim unique")
        a.set_ylabel(ylab)
        a.set_xlabel("mean T cell velocity (µm min$^{-1}$)" if xk == "speed" else "target DC surface P")
        a.legend(fontsize=7)
    for a, t in zip(ax[1:], "BCDE"):
        a.set_title(f"Fig. 4{t} (15 min)")
    fig.tight_layout()
    fig.savefig(figs / "compare_fig4.png", dpi=120)
    plt.close(fig)
    for r in mus:
        curves4.append(("mu_max", "", r["speed"], r["dc_total"], r["dc_unique"], r["t_total"], r["t_unique"]))
    for r in surfs:
        curves4.append(("target_P", r["target"], r["surface"], r["dc_total"], r["dc_unique"], r["t_total"], r["t_unique"]))
    A.write_csv(data / "compare_fig3.csv", ["run", "x", "x_value", "mean_angle_deg"], curves3)
    A.write_csv(data / "compare_fig4bcde.csv", ["sweep", "target_P", "speed_or_surface",
                "ts_per_dc_total", "ts_per_dc_unique", "dcs_per_t_total", "dcs_per_t_unique"], curves4)
    if mus:
        sp = ", ".join(f"{r['speed']:.1f}" for r in mus)
        rows.append(f"| Fig. 4B: speed for μ_max = 0…6 × 10⁶ (µm/min) | {', '.join(map(str, p4bc['velocity_um_per_min']))} | {sp} |")
        top = mus[-1]
        rows.append(f"| Fig. 4B: T cells per DC per h at μ_max = 6 × 10⁶ (total / unique) | {p4bc['dc_total'][-1]} / {p4bc['dc_unique'][-1]} | {top['dc_total']:.0f} / {top['dc_unique']:.0f} |")
        rows.append(f"| Fig. 4C: DCs per T cell per h (total / unique) | {p4bc['t_total'][-1]} / {p4bc['t_unique'][-1]} | {top['t_total']:.0f} / {top['t_unique']:.0f} |")
        low = mus[0]
        rows.append(f"| Fig. 4B: T cells per DC per h at μ_max = 0 (total / unique) | {p4bc['dc_total'][0]} / {p4bc['dc_unique'][0]} | {low['dc_total']:.0f} / {low['dc_unique']:.0f} |")
    if surfs:
        big = surfs[-1]
        rows.append(f"| Fig. 4D: T cells per DC per h at P = 24 000 (total / unique) | {p4de['dc_total'][-1]} / {p4de['dc_unique'][-1]} | {big['dc_total']:.0f} / {big['dc_unique']:.0f} (surface {big['surface']:.0f}) |")
        rows.append(f"| Fig. 4E: DCs per T cell per h at P = 24 000 (total / unique) | {p4de['t_total'][-1]} / {p4de['t_unique'][-1]} | {big['t_total']:.0f} / {big['t_unique']:.0f} |")
        base = next((r for r in surfs if r["target"] == 12000.0), None)
        if base:
            ratio = big["dc_total"] / base["dc_total"]
            rows.append(f"| Fig. 4D: rise from P = 12 000 to 24 000 (T cells per DC, total) | ×{p4de['dc_total'][-1] / p4de['dc_total'][2]:.2f} | ×{ratio:.2f} (T-cell speed {base['speed']:.1f} → {big['speed']:.1f} µm/min) |")
    text = "\n".join(rows) + "\n"
    (figs / "compare.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
