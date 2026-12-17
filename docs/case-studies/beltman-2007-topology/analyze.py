#!/usr/bin/env python3
"""Observables and figures of the Beltman et al. (2007, J. Exp. Med.) case study.

Reads the run directories written by `examples/beltman_2007.rs` (tracks.csv,
contacts.csv, dcs.csv, *.tsnap) and writes, into OUT_DIR:

* figures/fig1.png      — Fig. 1A-B: top view of 30 "labelled" T cells and 10 DCs, and a
                          one-site cross section of every cell type;
* figures/fig2.png      — Fig. 2A, C: mean displacement against √t for Δt = 5, 10, 15,
                          20 s, and 10-min tracks in xy and xz;
* figures/fig5.png      — Fig. 5B: velocity of six T cells over 40 min and the
                          autocorrelation of their first 64 and of all their points;
* figures/summary.md    — the numbers of these figures (compare.py sets every figure
                          next to the paper's);
* data/*.csv            — the curves of the figures.

    python3 analyze.py OUT_DIR RUNS_DIR

RUNS_DIR holds one directory per run of run.sh (default, dt-5, dt-10, dt-15,
rods-1000, no-rods, extensions-only, mu-N, surface-N); missing runs are skipped.
Needs numpy and matplotlib.
"""

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

START = 400  # MCS: the paper's time 00:00
L = 100.0  # lattice side (µm), periodic
DIAMETER = 6.6  # µm: a sphere of 150 µm³ (the paper's T-cell diameter)
STEP = 10  # MCS between recorded positions


def read_tracks(run, until=None):
    """{id: (t[], p[n, 3])} of every tracked cell, unwrapped (µm), from 00:00 on."""
    rows = defaultdict(list)
    with open(run / "tracks.csv") as f:
        for r in csv.DictReader(f):
            t = int(r["t"])
            if t < START or (until is not None and t > until):
                continue
            rows[int(r["id"])].append((t, float(r["x"]), float(r["y"]), float(r["z"])))
    out = {}
    for i, v in rows.items():
        a = np.array(v)
        out[i] = (a[:, 0].astype(int), a[:, 1:])
    return out


def stack(tracks):
    """Positions as one array [cells, times, 3] (cells recorded at every time only)."""
    n = max(len(t) for t, _ in tracks.values())
    ids = [i for i, (t, _) in tracks.items() if len(t) == n]
    return ids, np.stack([tracks[i][1] for i in ids])


def read_contacts(run):
    """[(tcell, dc, start, end)] with end None while still in contact at the end."""
    out = []
    with open(run / "contacts.csv") as f:
        for r in csv.DictReader(f):
            e = int(r["end"])
            out.append((int(r["tcell"]), int(r["dc"]), int(r["start"]), None if e < 0 else e))
    return out


def run_end(run):
    return json.loads((run / "done.json").read_text())["until_mcs"]


def mean_dc_surface(run, until=None):
    s = []
    with open(run / "dcs.csv") as f:
        for r in csv.DictReader(f):
            t = int(r["t"])
            if t >= START and (until is None or t <= until):
                s.append(int(r["surface26"]))
    return float(np.mean(s))


def displacement_from_start(P, max_k):
    """Mean |x(t) − x(00:00)| over cells (Fig. 2A plots displacement from the start)."""
    return np.array([np.linalg.norm(P[:, k] - P[:, 0], axis=1).mean() for k in range(max_k + 1)])


def msd_all_origins(P, max_k):
    """Mean square displacement over cells and every time origin."""
    return np.array([
        (np.linalg.norm(P[:, k:] - P[:, : P.shape[1] - k], axis=2) ** 2).mean() if k else 0.0
        for k in range(max_k + 1)
    ])


def motility_coefficient(msd, fit=(10, 25)):
    """M = slope of the MSD against t (min) / 6 over the fit range (min)."""
    t = np.arange(len(msd)) * STEP / 60.0
    sel = (t >= fit[0]) & (t <= fit[1])
    return np.polyfit(t[sel], msd[sel], 1)[0] / 6.0


def persistence_time(P, M, speed):
    """Persistence time from M = v² P / 3 (3D random walk with persistence), min."""
    return 3.0 * M / speed ** 2


def speeds(P):
    """3D speed (µm/min) over every 10-s step: [cells, times − 1]."""
    return np.linalg.norm(np.diff(P, axis=1), axis=2) / STEP * 60.0


def min_image(d):
    return d - L * np.round(d / L)


def angle_deg(a, b):
    na = np.linalg.norm(a, axis=-1)
    nb = np.linalg.norm(b, axis=-1)
    c = np.einsum("...i,...i->...", a, b) / (na * nb)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def spatial_correlation(P, lag_k=1, every_k=6, bin_d=0.05, max_d=10.0):
    """Fig. 3A: mean angle between the displacement vectors (over lag_k steps) of all
    pairs of T cells at a time, against their distance in cell diameters; every
    `every_k` steps, pairs within one time only."""
    nb = int(max_d / bin_d)
    sums, counts = np.zeros(nb), np.zeros(nb)
    iu = np.triu_indices(P.shape[0], 1)
    for k in range(lag_k, P.shape[1], every_k):
        d = P[:, k] - P[:, k - lag_k]
        pos = P[:, k] % L
        dist = np.linalg.norm(min_image(pos[:, None, :] - pos[None, :, :]), axis=2)[iu] / DIAMETER
        ang = angle_deg(d[iu[0]], d[iu[1]])
        b = (dist / bin_d).astype(int)
        ok = b < nb
        sums += np.bincount(b[ok], ang[ok], nb)
        counts += np.bincount(b[ok], minlength=nb)
    x = (np.arange(nb) + 0.5) * bin_d
    with np.errstate(invalid="ignore"):
        return x, sums / counts, counts


def temporal_correlation(P, radius=3.0, max_s=900):
    """Fig. 3B: all pairs of records (displacement over the last 10 s) within `radius` of
    a fixed location, the same cell's included, against the time between them."""
    loc = P[:, 0] % L
    n_t = P.shape[1]
    x = (P[:, 1:] % L).reshape(-1, 3)
    v = (P[:, 1:] - P[:, :-1]).reshape(-1, 3)
    tt = np.tile(np.arange(1, n_t), P.shape[0])
    ok = np.linalg.norm(v, axis=1) > 0
    x, v, tt = x[ok], v[ok], tt[ok]
    v = v / np.linalg.norm(v, axis=1)[:, None]
    nb = max_s // STEP + 1
    s, c = np.zeros(nb), np.zeros(nb)
    # Bucket the records so each location looks only at nearby ones.
    nbk = int(L // radius)
    key = lambda p: ((np.floor(p / (L / nbk)).astype(int) % nbk) * [nbk * nbk, nbk, 1]).sum(-1)  # noqa: E731
    order = np.argsort(key(x), kind="stable")
    sk = key(x)[order]
    offs = [(a, b, d) for a in (-1, 0, 1) for b in (-1, 0, 1) for d in (-1, 0, 1)]
    for l_ in loc:
        b0 = np.floor(l_ / (L / nbk)).astype(int)
        cand = []
        for o in offs:
            q = (((b0 + o) % nbk) * [nbk * nbk, nbk, 1]).sum()
            lo, hi = np.searchsorted(sk, q), np.searchsorted(sk, q, "right")
            cand.append(order[lo:hi])
        idx = np.concatenate(cand)
        idx = idx[np.linalg.norm(min_image(x[idx] - l_), axis=1) < radius]
        if len(idx) < 2:
            continue
        i, j = np.triu_indices(len(idx), 1)
        a, b = idx[i], idx[j]
        lag = np.abs(tt[a] - tt[b])
        keep = lag < nb
        cos = np.clip((v[a[keep]] * v[b[keep]]).sum(1), -1, 1)
        s += np.bincount(lag[keep], np.degrees(np.arccos(cos)), nb)
        c += np.bincount(lag[keep], minlength=nb)
    with np.errstate(invalid="ignore"):
        return np.arange(nb) * STEP / 60.0, s / c, c


def contact_durations(eps, end):
    """Durations (s) of the contacts that start after 00:00 and end before the end."""
    return np.array([e - s for _, _, s, e in eps if s > START and e is not None and e <= end])


def scan_rates(eps, n_t, n_dc, w0, w1):
    """Per hour: DCs each T cell contacts (total, unique) and T cells each DC contacts,
    from the contacts that begin in (w0, w1]; unique counts distinct pairs."""
    hours = (w1 - w0) / 3600.0
    sel = [(a, b) for a, b, s, e in eps if w0 < s <= w1]
    total = len(sel)
    unique = len(set(sel))
    return (total / n_t / hours, unique / n_t / hours,
            total / n_dc / hours, unique / n_dc / hours)


def autocorrelation(v):
    v = v - v.mean()
    n = len(v)
    c = np.correlate(v, v, "full")[n - 1:]
    return c / c[0]


def write_csv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            w.writerow([f"{x:.6g}" if isinstance(x, float) else x for x in r])


def read_snapshot(path):
    raw = path.read_bytes()
    raw = raw[raw.index(b"{"):]
    nl = raw.index(b"\n")
    header = json.loads(raw[:nl])
    ids = np.frombuffer(raw[nl + 1:], dtype="<u4")
    w, h, d = header["width"], header["height"], header["depth"]
    types = np.array(header["cell_types"], dtype=np.uint8)
    names = ["medium"] + header["type_names"]
    return ids.reshape(d, h, w), types[ids].reshape(d, h, w), {n: i for i, n in enumerate(names)}


def fig1(figs, run):
    snaps = sorted(run.glob("t*.tsnap"))
    if not snaps:
        return
    ids, ty, code = read_snapshot(snaps[-1])
    fig, ax = plt.subplots(1, 2, figsize=(10, 5))
    t_ids = np.unique(ids[ty == code["t_cell"]])
    dc_ids = np.unique(ids[ty == code["dc"]])
    rng = np.random.default_rng(0)
    lab_t = rng.choice(t_ids, 30, replace=False)
    lab_dc = rng.choice(dc_ids, 10, replace=False)
    img = np.zeros((ids.shape[1], ids.shape[2], 3))
    img[np.isin(ids, lab_dc).any(axis=0)] = [0.2, 0.8, 0.2]
    img[np.isin(ids, lab_t).any(axis=0)] = [0.9, 0.1, 0.1]
    ax[0].imshow(img, origin="lower")
    ax[0].set_title("A  top view: 30 labelled T cells (red), 10 DCs (green)")
    z = ids.shape[0] // 2
    sl = ty[z]
    cols = np.zeros(sl.shape + (3,))
    cols[sl == code["t_cell"]] = [0.1, 0.1, 0.9]
    cols[sl == code["dc"]] = [1.0, 0.9, 0.1]
    cols[sl == code["rn"]] = [1.0, 1.0, 1.0]
    lab = np.isin(ids[z], lab_t)
    cols[lab] = [0.9, 0.1, 0.1]
    cols[np.isin(ids[z], lab_dc)] = [0.2, 0.8, 0.2]
    # Cell borders in black, as in the paper.
    border = (ids[z] != np.roll(ids[z], 1, 0)) | (ids[z] != np.roll(ids[z], 1, 1))
    cols[border & (sl != 0)] *= 0.55
    ax[1].imshow(cols, origin="lower")
    ax[1].set_title(f"B  cross section z = {z} at {snaps[-1].stem}: T (blue), DC (yellow),\n"
                    "RN (white), ECM (black)", fontsize=9)
    for a in ax:
        a.set_xticks([])
        a.set_yticks([])
    fig.tight_layout()
    fig.savefig(figs / "fig1.png", dpi=120)
    plt.close(fig)


def main():
    out, runs_dir = Path(sys.argv[1]), Path(sys.argv[2])
    figs, data = out / "figures", out / "data"
    figs.mkdir(parents=True, exist_ok=True)
    runs = {p.name: p for p in runs_dir.iterdir() if (p / "done.json").exists()}
    summary = ["# Beltman et al. (2007, J. Exp. Med.): numbers against the paper", ""]

    # ---------------------------------------------------------------- Fig. 2
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    colours = {"dt-5": "black", "dt-10": "red", "dt-15": "green", "default": "blue"}
    paper_m = {"dt-5": 3, "dt-10": 4, "dt-15": 55, "default": 102}
    rows, curve_rows = [], []
    stacks = {}
    for name, col in colours.items():
        if name not in runs:
            continue
        tr = read_tracks(runs[name])
        ids, P = stack(tr)
        stacks[name] = (ids, P)
        k_max = min(P.shape[1] - 1, 25 * 6)
        md = displacement_from_start(P, k_max)
        msd = msd_all_origins(P, k_max)
        M = motility_coefficient(msd)
        v = speeds(P).mean()
        dt = 20 if name == "default" else int(name.split("-")[1])
        t_min = np.arange(k_max + 1) * STEP / 60.0
        ax[0].plot(np.sqrt(t_min), md, color=col, label=f"Δt = {dt} s, M = {M:.0f} µm²/min")
        rows.append((dt, v, M, paper_m[name], persistence_time(P, M, v)))
        curve_rows += [(dt, float(a), float(b)) for a, b in zip(np.sqrt(t_min), md)]
    ax[0].set_xlabel("square root of time (min$^{1/2}$)")
    ax[0].set_ylabel("mean displacement (µm)")
    ax[0].set_title("A  mean displacement")
    ax[0].legend(fontsize=8)
    write_csv(data / "fig2a_displacement.csv", ["dt_s", "sqrt_t_min", "mean_displacement_um"], curve_rows)
    summary += ["## Fig. 2A: motility against the update time Δt", "",
                "| Δt (s) | Mean 3D speed (µm/min) | M (µm²/min, MSD 10–25 min) | Paper M | Persistence time (min) |",
                "|---|---|---|---|---|"]
    summary += [f"| {a} | {b:.1f} | {c:.0f} | ≈ {d} | {e:.1f} |" for a, b, c, d, e in rows]
    summary += ["", "Paper: realistic M = 50–100 µm²/min and persistence times of ~2 min for "
                "Δt = 15–20 s.", ""]
    if "default" in stacks:
        ids, P = stacks["default"]
        k = 60  # 10 min
        rng = np.random.default_rng(1)
        pick = rng.choice(len(ids), 25, replace=False)
        for i in pick:
            d = P[i, : k + 1] - P[i, 0]
            ax[1].plot(d[:, 0], d[:, 1], lw=0.8)
            ax[2].plot(d[:, 0], d[:, 2], lw=0.8)
        for a, lab in ((ax[1], "y"), (ax[2], "z")):
            a.set_xlim(-100, 100)
            a.set_ylim(-100, 100)
            a.axhline(0, color="k", lw=0.5)
            a.axvline(0, color="k", lw=0.5)
            a.set_aspect("equal")
            a.set_xlabel("x (µm)")
            a.set_ylabel(f"{lab} (µm)")
        ax[1].set_title("C  10-min tracks, xy")
        ax[2].set_title("C  10-min tracks, xz")
    fig.tight_layout()
    fig.savefig(figs / "fig2.png", dpi=120)
    plt.close(fig)

    # ---------------------------------------------------------------- contacts
    # Figs. 3 and 4 against the paper: compare.py. Here, the contacts at any time.
    for name, label in (("default", "default (P = 12 000)"), ("surface-24000", "P = 24 000")):
        if name not in runs:
            continue
        eps = read_contacts(runs[name])
        end = run_end(runs[name])
        with open(runs[name] / "dcs.csv") as f:
            n_dc = len({r["id"] for r in csv.DictReader(f)})
        at = [sum(1 for _, _, s, e in eps if s <= t and (e is None or e > t))
              for t in range(START + 300, end + 1, 300)]
        summary += [f"* {label}: {np.mean(at) / n_dc:.0f} T cells in contact with a DC at "
                    "any time (paper, for a DC surface ~3 times a sphere's: 75).", ""]

    # ---------------------------------------------------------------- Fig. 5
    if "default" in stacks:
        ids, P = stacks["default"]
        v = speeds(P)
        rng = np.random.default_rng(5)
        pick = rng.choice(len(ids), 6, replace=False)
        cols = ["red", "green", "orange", "blue", "magenta", "cyan"]
        fig, ax = plt.subplots(3, 6, figsize=(18, 7), sharex="row")
        t = (np.arange(v.shape[1]) + 1) * STEP / 60.0
        rows = []
        for j, (i, c) in enumerate(zip(pick, cols)):
            ax[0, j].plot(t, v[i], color=c, lw=0.8)
            a64 = autocorrelation(v[i, :64])
            aall = autocorrelation(v[i])
            lag = np.arange(len(aall)) * STEP / 60.0
            ax[1, j].plot(lag[:64], a64, color=c, lw=0.8)
            ax[2, j].plot(lag[: len(aall) // 2], aall[: len(aall) // 2], color=c, lw=0.8)
            ax[0, j].set_ylim(0, 40)
            for r_ in (1, 2):
                ax[r_, j].set_ylim(-0.5, 1)
                ax[r_, j].axhline(0, color="k", lw=0.4)
            rows += [(int(ids[i]), float(tt), float(vv)) for tt, vv in zip(t, v[i])]
        ax[0, 0].set_ylabel("velocity (µm min$^{-1}$)")
        ax[1, 0].set_ylabel("correlation, first 64 points")
        ax[2, 0].set_ylabel("correlation, all points")
        for j in range(6):
            ax[0, j].set_xlabel("time (min)")
            ax[2, j].set_xlabel("time (min)")
        fig.suptitle("Fig. 5B  velocity of six simulated T cells over 40 min, and autocorrelations")
        fig.tight_layout()
        fig.savefig(figs / "fig5.png", dpi=120)
        plt.close(fig)
        write_csv(data / "fig5_velocities.csv", ["id", "minutes", "speed_um_min"], rows)
        all_v = v.ravel()
        summary += ["## Fig. 5 and Fig. S2: velocity fluctuations", "",
                    f"* 3D speed over 10-s steps: mean {all_v.mean():.1f} µm/min, 5th–95th "
                    f"percentile {np.percentile(all_v, 5):.1f}–{np.percentile(all_v, 95):.1f}, "
                    f"max {all_v.max():.0f} (paper: 0–25 µm/min).", ""]
        fig1(figs, runs["default"])

    # ---------------------------------------------------------------- calibration
    if "extensions-only" in runs:
        _, P = stack(read_tracks(runs["extensions-only"]))
        _, Pd = stack(read_tracks(runs["default"], until=START + 900))
        summary += ["## Calibration: extensions only against extensions and retractions", "",
                    f"* Extensions only (the literal Eq. 2): mean speed {speeds(P).mean():.1f} µm/min, "
                    f"displacement after 10 min {displacement_from_start(P, 60)[-1]:.0f} µm.",
                    f"* With retractions (default): {speeds(Pd).mean():.1f} µm/min, "
                    f"{displacement_from_start(Pd, 60)[-1]:.0f} µm.", ""]

    (figs / "summary.md").write_text("\n".join(summary) + "\n")
    print("\n".join(summary))


if __name__ == "__main__":
    main()
