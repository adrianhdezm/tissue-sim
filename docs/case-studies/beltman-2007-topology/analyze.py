#!/usr/bin/env python3
"""Observables and figures of the Beltman et al. (2007, J. Exp. Med.) case study.

Reads the run directories written by `examples/beltman_2007.rs` (tracks.csv,
contacts.csv, dcs.csv, *.tsnap) and writes, into OUT_DIR:

* figures/fig1.png      — Fig. 1A-B: top view of 30 "labelled" T cells and 10 DCs, and a
                          one-site cross section of every cell type;
* figures/fig2.png      — Fig. 2A, C: mean displacement against √t for Δt = 5, 10, 15,
                          20 s, and 10-min tracks in xy and xz;
* figures/fig3.png      — Fig. 3A-B: mean angle between displacement vectors of T-cell
                          pairs against their spatial and temporal distance, for the
                          three network densities;
* figures/fig4.png      — Fig. 4A-E: contact durations, and scanning rates against the
                          mean T-cell velocity and the DC surface;
* figures/fig5.png      — Fig. 5B: velocity of six T cells over 40 min and the
                          autocorrelation of their first 64 and of all their points;
* figures/summary.md    — every number compared with the paper;
* data/*.csv            — the curves of the figures.

    python3 analyze.py OUT_DIR RUNS_DIR

RUNS_DIR holds one directory per run of run.sh (default, dt-5, dt-10, dt-15,
rods-1000, no-rods, extensions-only, mu-N, surface-N); missing runs are skipped.
Needs numpy and matplotlib.
"""

import csv
import json
import math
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


def spatial_correlation(P, lag_k=6, every_k=6, bin_d=0.05, max_d=10.0):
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


def temporal_correlation(P, lag_k=6, radius=3.0, bin_s=10, max_s=1500):
    """Fig. 3B: fixed locations are the positions of the cells at 00:00. Every record of a
    cell within `radius` of a location (with its displacement over the last lag_k steps)
    is paired with the records of other cells at the same location later on; the mean
    angle between their displacement vectors against the time between them."""
    loc = P[:, 0] % L
    # Locations in periodic buckets at least `radius` wide: a cell's locations within
    # `radius` lie in the 27 buckets around its own.
    nbk = int(L // radius)
    bkt = lambda p: np.floor(p / (L / nbk)).astype(int) % nbk  # noqa: E731
    key = lambda b: (b[..., 0] * nbk + b[..., 1]) * nbk + b[..., 2]  # noqa: E731
    lkey = key(bkt(loc))
    order = np.argsort(lkey, kind="stable")
    sorted_keys = lkey[order]
    events = defaultdict(list)  # location -> [(k, cell, displacement)]
    offsets = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)])
    for k in range(lag_k, P.shape[1]):
        pos = P[:, k] % L
        d = P[:, k] - P[:, k - lag_k]
        cb = bkt(pos)
        cells, locs = [], []
        for off in offsets:
            q = key((cb + off) % nbk)
            lo = np.searchsorted(sorted_keys, q, "left")
            hi = np.searchsorted(sorted_keys, q, "right")
            for j in range(int((hi - lo).max(initial=0))):
                has = lo + j < hi
                c = np.nonzero(has)[0]
                cells.append(c)
                locs.append(order[lo[has] + j])
        cells, locs = np.concatenate(cells), np.concatenate(locs)
        near = np.linalg.norm(min_image(pos[cells] - loc[locs]), axis=1) <= radius
        for c, l_ in zip(cells[near], locs[near]):
            events[l_].append((k, c, d[c]))
    nb = max_s // bin_s + 1
    sums, counts = np.zeros(nb), np.zeros(nb)
    for ev in events.values():
        if len(ev) < 2:
            continue
        ks = np.array([e[0] for e in ev])
        cs = np.array([e[1] for e in ev])
        ds = np.array([e[2] for e in ev])
        i, j = np.triu_indices(len(ev), 1)
        other = cs[i] != cs[j]
        i, j = i[other], j[other]
        dt = np.abs(ks[j] - ks[i]) * STEP
        b = dt // bin_s
        ok = b < nb
        ang = angle_deg(ds[i[ok]], ds[j[ok]])
        sums += np.bincount(b[ok], ang, nb)
        counts += np.bincount(b[ok], minlength=nb)
    x = np.arange(nb) * bin_s / 60.0
    with np.errstate(invalid="ignore"):
        return x, sums / counts, counts


def contact_durations(eps, end):
    """Durations (s) of the contacts that start after 00:00 and end before the end."""
    return np.array([e - s for _, _, s, e in eps if s > START and e is not None and e <= end])


def scan_rates(eps, n_t, n_dc, w0, w1):
    """Per hour: DCs each T cell contacts (total, unique) and T cells each DC contacts,
    from contacts that start in (w0, w1] or are present at w0."""
    hours = (w1 - w0) / 3600.0
    sel = [(a, b) for a, b, s, e in eps if s <= w1 and (e is None or e > w0)]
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

    # ---------------------------------------------------------------- Fig. 3
    topo = {"no-rods": ("blue", "no rods, 220 DCs, μ_max = 4000"),
            "rods-1000": ("red", "1000 rods, 195 DCs, μ_max = 4500"),
            "default": ("green", "3000 rods, 145 DCs, μ_max = 6000")}
    fig, ax = plt.subplots(2, 1, figsize=(6.5, 8))
    srows, trows, sum_rows = [], [], []
    for name, (col, lab) in topo.items():
        if name not in runs:
            continue
        ids, P = stacks.get(name) or stack(read_tracks(runs[name]))
        x, a, _ = spatial_correlation(P)
        ax[0].plot(x, a, color=col, lw=1, label=lab)
        srows += [(name, float(u), float(w)) for u, w in zip(x, a)]
        xt, at, ct = temporal_correlation(P)
        ok = ct > 20
        ax[1].plot(xt[ok], at[ok], color=col, lw=1, label=lab)
        trows += [(name, float(u), float(w), int(c)) for u, w, c in zip(xt, at, ct)]
        far = np.nanmean(a[(x > 5)])
        near = np.nanmean(a[(x > 0.8) & (x < 1.5)])
        late = np.nanmean(at[(xt > 15) & ok])
        early = np.nanmean(at[(xt > 0) & (xt <= 2) & ok])
        v = speeds(P).mean()
        disp = displacement_from_start(P, 60)[-1]
        sum_rows.append(f"| {lab} | {v:.1f} | {disp:.0f} | {near:.0f} | {far:.0f} | {early:.0f} | {late:.0f} |")
    for a in ax:
        a.axhline(90, ls="--", color="k", lw=0.7)
        a.set_ylim(0, 100)
        a.set_ylabel("angle displacement vectors (degrees)")
        a.legend(fontsize=8, loc="lower right")
    ax[0].set_xlim(0, 10)
    ax[0].set_xlabel("spatial distance (cell diameters)")
    ax[0].set_title("A  in silico, spatial")
    ax[1].set_xlim(0, 25)
    ax[1].set_xlabel("temporal distance (min)")
    ax[1].set_title("B  in silico, temporal")
    fig.tight_layout()
    fig.savefig(figs / "fig3.png", dpi=120)
    plt.close(fig)
    write_csv(data / "fig3a_spatial.csv", ["run", "distance_diameters", "mean_angle_deg"], srows)
    write_csv(data / "fig3b_temporal.csv", ["run", "minutes", "mean_angle_deg", "pairs"], trows)
    summary += ["## Fig. 3: T-cell streams against network density", "",
                "| Run | Mean speed (µm/min) | Displacement at 10 min (µm) | Angle at 0.8–1.5 diameters (°) | Angle beyond 5 diameters (°) | Angle within 2 min (°) | Angle after 15 min (°) |",
                "|---|---|---|---|---|---|---|", *sum_rows, "",
                "Paper (Fig. 3A-B): far-apart angles ≈ 90° (3000 rods), ≈ 65° (1000 rods), "
                "≈ 38° (no rods); nearby cells < 90° and correlated up to ~2 min with the default network.", ""]

    # ---------------------------------------------------------------- Fig. 4
    fig, ax = plt.subplots(1, 5, figsize=(22, 4.2))
    w1_15 = START + 900
    if "default" in runs:
        eps = read_contacts(runs["default"])
        dur = contact_durations(eps, run_end(runs["default"]))
        ax[0].hist(dur, bins=np.arange(0, 510, 10), color="0.4")
        ax[0].set_xlabel("contact duration (s)")
        ax[0].set_ylabel("times occurring")
        ax[0].set_title("A  contact durations (40 min)")
        long = dur[dur > 60]
        summary += ["## Fig. 4A: contacts", "",
                    f"* {len(dur)} complete contacts in 40 min; mean {dur.mean() / 60:.2f} min "
                    f"(paper 1.3 min), {long.mean() / 60:.2f} min over those > 1 min (paper 1.9), "
                    f"longest {dur.max() / 60:.1f} min (paper ≲ 10 min).",
                    f"* {100 * np.mean(dur <= 10):.0f}% last one 10-s sample.", ""]
        counts, edges = np.histogram(dur, bins=np.arange(0, int(dur.max()) + 20, 10))
        write_csv(data / "fig4a_durations.csv", ["duration_from_s", "contacts"],
                  [(int(e), int(c)) for e, c in zip(edges, counts)])
    mus, surfs = [], []
    for name, run in runs.items():
        if name == "default" or name.startswith("mu-") or name.startswith("surface-"):
            tr = read_tracks(run, until=w1_15)
            ids, P = stack(tr)
            v = speeds(P).mean()
            eps = read_contacts(run)
            with open(run / "dcs.csv") as f:
                n_dc = len({r["id"] for r in csv.DictReader(f)})
            rates = scan_rates(eps, len(ids), n_dc, START, w1_15)
            s = mean_dc_surface(run, until=w1_15)
            if name == "default":
                mus.append((6000.0, v, *rates))
                surfs.append((12000.0, s, *rates))
            elif name.startswith("mu-"):
                mus.append((float(name[3:]), v, *rates))
            else:
                surfs.append((float(name[8:]), s, *rates))
    mus.sort()
    surfs.sort()
    for a, xs, idx, lab in ((ax[1], mus, 2, "scan rate DCs (T cells hour$^{-1}$)"),
                            (ax[2], mus, 4, "scan rate T cells (DCs hour$^{-1}$)"),
                            (ax[3], surfs, 2, "scan rate DCs (T cells hour$^{-1}$)"),
                            (ax[4], surfs, 4, "scan rate T cells (DCs hour$^{-1}$)")):
        if not xs:
            continue
        arr = np.array([r[1:] for r in xs])
        # T cells per DC per hour (indices 2, 3 of the rates) or DCs per T cell (0, 1).
        tot, uni = (arr[:, 3], arr[:, 4]) if idx == 2 else (arr[:, 1], arr[:, 2])
        ax_x = arr[:, 0]
        a.plot(ax_x, tot, "v--", color="k", label="total")
        a.plot(ax_x, uni, "o-", color="k", label="unique")
        a.set_ylabel(lab)
        a.set_xlabel("mean T cell velocity (µm min$^{-1}$)" if xs is mus else "surface area DC")
        a.legend(fontsize=8)
    for a, t in zip(ax[1:], "BCDE"):
        a.set_title(f"{t}  (15 min)")
    fig.tight_layout()
    fig.savefig(figs / "fig4.png", dpi=120)
    plt.close(fig)
    hdr = ["x", "measure", "dcs_per_t_total", "dcs_per_t_unique", "ts_per_dc_total", "ts_per_dc_unique"]
    write_csv(data / "fig4bc_velocity.csv", ["mu_max"] + hdr[1:], [(m, *r) for m, *r in mus])
    write_csv(data / "fig4de_surface.csv", ["target_P"] + hdr[1:], [(m, *r) for m, *r in surfs])
    summary += ["## Fig. 4B-E: scanning rates (first 15 min)", "",
                "| μ_max | Mean speed (µm/min) | DCs per T cell per h (total / unique) | T cells per DC per h (total / unique) |",
                "|---|---|---|---|"]
    summary += [f"| {m:.0f} | {v:.1f} | {a:.0f} / {b:.0f} | {c:.0f} / {d:.0f} |" for m, v, a, b, c, d in mus]
    summary += ["", "| Target P | Measured DC surface | DCs per T cell per h (total / unique) | T cells per DC per h (total / unique) |",
                "|---|---|---|---|"]
    summary += [f"| {m:.0f} | {s:.0f} | {a:.0f} / {b:.0f} | {c:.0f} / {d:.0f} |" for m, s, a, b, c, d in surfs]
    summary += ["", "Paper, default: a DC scans 3000 T cells per hour (2000 unique) and is in "
                "contact with 75 at a time; a T cell scans 150 DCs per hour (100 unique). "
                "Rates grow with the T-cell velocity and the DC surface.", ""]
    if "default" in runs:
        eps = read_contacts(runs["default"])
        end = run_end(runs["default"])
        at = [sum(1 for _, _, s, e in eps if s <= t and (e is None or e > t)) for t in range(START + 600, end + 1, 600)]
        with open(runs["default"] / "dcs.csv") as f:
            n_dc = len({r["id"] for r in csv.DictReader(f)})
        summary += [f"* Default, 40 min: {np.mean(at) / n_dc:.0f} T cells in contact with a DC at "
                    "any time (paper 75).", ""]
    if "surface-24000" in runs:
        eps = read_contacts(runs["surface-24000"])
        at = [sum(1 for _, _, s, e in eps if s <= t and (e is None or e > t)) for t in range(START + 300, START + 901, 300)]
        summary += [f"* Target surface 24 000, 15 min: {np.mean(at) / n_dc:.0f} T cells in contact "
                    "with a DC at any time.", ""]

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
