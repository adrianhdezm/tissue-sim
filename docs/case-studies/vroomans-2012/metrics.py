"""Observables of the Vroomans et al. (2012) case study, from the files the runner
`crates/tissue-sim-core/examples/vroomans_2012.rs` writes (see its documentation).

Every function takes a run directory and returns plain numbers or numpy arrays; the
figures are drawn by analyze.py.
"""
import csv
import json
import math
import os
from collections import defaultdict

import numpy as np

START = 100          # MCS: the paper's time 00:00


def _rows(path):
    with open(path) as f:
        yield from csv.DictReader(f)


def window(run):
    """(start, end) of the measurement window in MCS."""
    done = json.load(open(os.path.join(run, "done.json")))
    return done["start_mcs"], done["until_mcs"]


def contacts(run):
    """Contact episodes as arrays (tcell, dc, start, end); open episodes end at the end
    of the window."""
    t0, t1 = window(run)
    tc, dc, s, e = [], [], [], []
    for r in _rows(os.path.join(run, "contacts.csv")):
        end = int(r["end"])
        tc.append(int(r["tcell"]))
        dc.append(int(r["dc"]))
        s.append(int(r["start"]))
        e.append(t1 if end < 0 else end)
    return np.array(tc), np.array(dc), np.array(s), np.array(e)


def scanning(run, hours=1.0):
    """Mean over DCs of the unique T cells contacted in the first `hours` of the window,
    of all contacts, and the mean contact duration (s) of the episodes that start and
    end in it (Fig. 3, Fig. S1)."""
    t0, t1 = window(run)
    end = min(t1, t0 + int(hours * 3600))
    tc, dc, s, e = contacts(run)
    keep = s < end
    unique = defaultdict(set)
    total = defaultdict(int)
    for a, b in zip(tc[keep], dc[keep]):
        unique[b].add(a)
        total[b] += 1
    dcs = sorted(set(dc))
    durations = (np.minimum(e, end) - s)[keep & (s > t0) & (e <= end)]
    return {
        "unique_per_dc": float(np.mean([len(unique[d]) for d in dcs])),
        "contacts_per_dc": float(np.mean([total[d] for d in dcs])),
        "duration_s": float(np.mean(durations)) if len(durations) else float("nan"),
        "dcs": len(dcs),
    }


def unique_over_time(run, step=600):
    """Cumulative unique contacts per DC every `step` MCS (Fig. 4B)."""
    t0, t1 = window(run)
    tc, dc, s, e = contacts(run)
    order = np.argsort(s)
    seen = set()
    dcs = set(dc)
    times = np.arange(t0, t1 + 1, step)
    out = []
    k = 0
    for t in times:
        while k < len(order) and s[order[k]] <= t:
            seen.add((tc[order[k]], dc[order[k]]))
            k += 1
        out.append(len(seen) / max(len(dcs), 1))
    return (times - t0) / 3600.0, np.array(out)


def entered(run, hours=1.0):
    """T cells that entered in the first `hours` of the window (Fig. 4A)."""
    t0, t1 = window(run)
    end = t0 + hours * 3600
    return sum(
        1
        for r in _rows(os.path.join(run, "events.csv"))
        if r["event"] == "enter" and t0 < int(r["t"]) <= end
    )


def tracks(run):
    """Track samples by cell: id → (t, x, y, z, sensitive) arrays, sorted by t."""
    data = np.genfromtxt(os.path.join(run, "tracks.csv"), delimiter=",", skip_header=1)
    order = np.lexsort((data[:, 0], data[:, 1]))
    data = data[order]
    ids, first = np.unique(data[:, 1], return_index=True)
    out = {}
    bounds = list(first) + [len(data)]
    for k, i in enumerate(ids):
        d = data[bounds[k]:bounds[k + 1]]
        out[int(i)] = d[:, [0, 2, 3, 4, 5]]
    return out


def entries(run):
    """Entry time and position of every T cell that entered after the start."""
    t0, _ = window(run)
    out = {}
    for r in _rows(os.path.join(run, "events.csv")):
        if r["event"] == "enter" and int(r["t"]) > t0:
            out[int(r["id"])] = (int(r["t"]), float(r["x"]), float(r["y"]), float(r["z"]))
    return out


def speeds(tr, skip=60, dt=10):
    """Mean speed (µm/min) over 10-s steps, leaving out the first `skip` MCS of every
    track (entering cells grow from a 3×3 block)."""
    v = []
    for d in tr.values():
        d = d[d[:, 0] >= d[0, 0] + skip]
        if len(d) < 2:
            continue
        gap = np.diff(d[:, 0])
        step = np.linalg.norm(np.diff(d[:, 1:4], axis=0), axis=1)
        ok = gap == dt
        v.extend(step[ok] / dt * 60.0)
    return float(np.mean(v)), float(np.std(v))


def msd(tr, max_lag_min=30, skip=60, dt=10):
    """Mean square displacement (µm²) against lag (min), over every pair of samples of a
    track (contiguous tracks only), and its standard error over cells."""
    lags = np.arange(1, int(max_lag_min * 60 / dt) + 1)
    sums = np.zeros(len(lags))
    counts = np.zeros(len(lags))
    per_cell = []
    for d in tr.values():
        d = d[d[:, 0] >= d[0, 0] + skip]
        if len(d) < 2 or np.any(np.diff(d[:, 0]) != dt):
            continue
        p = d[:, 1:3]
        cell = np.full(len(lags), np.nan)
        for k, lag in enumerate(lags):
            if lag >= len(p):
                break
            sq = np.sum((p[lag:] - p[:-lag]) ** 2, axis=1)
            sums[k] += sq.sum()
            counts[k] += len(sq)
            cell[k] = sq.mean()
        per_cell.append(cell)
    per_cell = np.array(per_cell)
    m = sums / np.maximum(counts, 1)
    n = np.sum(~np.isnan(per_cell), axis=0)
    sem = np.nanstd(per_cell, axis=0) / np.sqrt(np.maximum(n, 1))
    return lags * dt / 60.0, m, sem


def furth(t, m, dim=2, upto=None):
    """Least-squares fit of Fürth's x² = 2nM(t − P(1 − e^(−t/P))): (M, P)."""
    from scipy.optimize import curve_fit

    sel = slice(None) if upto is None else t <= upto
    f = lambda t, M, P: 2 * dim * M * (t - P * (1 - np.exp(-t / P)))
    (M, P), _ = curve_fit(f, t[sel], m[sel], p0=(50.0, 2.0), bounds=([0, 1e-3], [1e4, 1e3]))
    return float(M), float(P)


def dc_centres(run):
    """DC id → centre (mean over the window)."""
    acc = defaultdict(list)
    for r in _rows(os.path.join(run, "dcs.csv")):
        acc[int(r["id"])].append((float(r["x"]), float(r["y"]), float(r["z"])))
    return {k: np.mean(v, axis=0) for k, v in acc.items()}


def angles(run, tr, dims, periodic, recent_s=900, dt=10):
    """Migration angles towards the nearest DC (Fig. 2): for every 10-s step of every
    track, the angle between the step and the vector from the cell to the nearest DC
    centre, the distance to that DC, and whether the cell touched a DC in the previous
    `recent_s` MCS. Returns (theta in degrees, distance, recent) arrays."""
    C = np.array(list(dc_centres(run).values()))[:, :2]
    tc, dc, s, e = contacts(run)
    episodes = defaultdict(list)
    for a, st, en in zip(tc, s, e):
        episodes[a].append((st, en))
    L = np.array(dims[:2], float)
    th, dist, rec = [], [], []
    for cid, d in tr.items():
        if len(d) < 2:
            continue
        ok = np.diff(d[:, 0]) == dt
        p = d[:-1, 1:3][ok]
        step = (d[1:, 1:3] - d[:-1, 1:3])[ok]
        t = d[:-1, 0][ok]
        moving = np.any(step != 0, axis=1)
        p, step, t = p[moving], step[moving], t[moving]
        if len(p) == 0:
            continue
        v = C[None, :, :] - np.mod(p, L)[:, None, :]
        for a in range(2):
            if periodic[a]:
                v[:, :, a] -= L[a] * np.round(v[:, :, a] / L[a])
        r = np.linalg.norm(v, axis=2)
        j = np.argmin(r, axis=1)
        vn = v[np.arange(len(j)), j]
        rn = r[np.arange(len(j)), j]
        cos = np.sum(step * vn, axis=1) / (np.linalg.norm(step, axis=1) * rn)
        th.append(np.degrees(np.arccos(np.clip(cos, -1, 1))))
        dist.append(rn)
        recent = np.zeros(len(t), bool)
        for st, en in episodes.get(cid, []):
            recent |= (st <= t) & (en > t - recent_s)
        rec.append(recent)
    return np.concatenate(th), np.concatenate(dist), np.concatenate(rec)


def rare(run, n=1000, after=0):
    """The rare-antigen experiment (Fig. 5C, Fig. S3): the first `n` T cells that enter
    more than `after` MCS after 00:00, and for each whether it touched an agDC before it
    left. Returns a dict with the percentage that found it among those whose fate is
    known, the percentage of all `n`, how many are still in the tissue at the end, and
    per finder its starting distance (µm, from its entry position to the nearest agDC
    centre) and search time (h)."""
    t0, t1 = window(run)
    enter, leave = {}, {}
    for r in _rows(os.path.join(run, "events.csv")):
        i, t = int(r["id"]), int(r["t"])
        if r["event"] == "enter" and t > t0 + after and i not in enter:
            enter[i] = (t, np.array([float(r["x"]), float(r["y"]), float(r["z"])]))
        elif r["event"] == "exit":
            leave[i] = t
    chosen = sorted(enter, key=lambda i: (enter[i][0], i))[:n]
    first = {}
    for r in _rows(os.path.join(run, "contacts.csv")):
        if r["dctype"].startswith("agdc"):
            i, t = int(r["tcell"]), int(r["start"])
            if i not in first or t < first[i]:
                first[i] = t
    ag = np.array([c for i, c in _centres_by_type(run, "agdc").items()])
    found, lost, open_ = [], 0, 0
    dist, time = [], []
    for i in chosen:
        t, p = enter[i]
        if i in first and first[i] >= t:
            found.append(i)
            dist.append(float(np.min(np.linalg.norm(ag - p, axis=1))))
            time.append((first[i] - t) / 3600.0)
        elif i in leave:
            lost += 1
        else:
            open_ += 1
    k = len(chosen)
    return {
        "tracked": k,
        "found": len(found),
        "left": lost,
        "in_tissue": open_,
        "found_pct_known": 100.0 * len(found) / max(len(found) + lost, 1),
        "found_pct": 100.0 * len(found) / max(k, 1),
        "distance": np.array(dist),
        "search_h": np.array(time),
    }


def _centres_by_type(run, prefix):
    acc = defaultdict(list)
    for r in _rows(os.path.join(run, "dcs.csv")):
        if r["type"].startswith(prefix):
            acc[int(r["id"])].append((float(r["x"]), float(r["y"]), float(r["z"])))
    return {k: np.mean(v, axis=0) for k, v in acc.items()}


def fates(run, after=600):
    """The fate of every T cell that entered more than `after` MCS after 00:00, up to the
    end of the run or, for an unfinished run, its last checkpoint: arrays, by entry, of
    the starting distance to the producing DC (µm), the fate (1 found it, 0 left without,
    -1 still in the tissue) and the search time (h; nan unless found), and the hours of
    the window."""
    state = json.load(open(os.path.join(run, "runner.json")))
    end = state["mcs"]
    ag = {int(r["id"]): [] for r in _rows(os.path.join(run, "dcs.csv"))
          if r["type"].startswith("agdc")}
    for r in _rows(os.path.join(run, "dcs.csv")):
        if int(r["id"]) in ag and int(r["t"]) <= end:
            ag[int(r["id"])].append((float(r["x"]), float(r["y"]), float(r["z"])))
    centre = np.mean([np.mean(v, axis=0) for v in ag.values()], axis=0)
    first = {}
    episodes = [(int(r["tcell"]), int(r["dc"]), int(r["start"]))
                for r in _rows(os.path.join(run, "contacts.csv"))
                if r["end"] is not None]  # an interrupted run can end in half a line
    for i, dc, t in episodes + [tuple(e) for e in state["open"]]:
        if dc in ag and t <= end:
            first[i] = min(t, first.get(i, t))
    enter, leave = {}, set()
    for r in _rows(os.path.join(run, "events.csv")):
        i, t = int(r["id"]), int(r["t"])
        if t > end:
            continue
        if r["event"] == "exit":
            leave.add(i)
        elif t > START + after and i not in enter:
            enter[i] = (t, np.array([float(r["x"]), float(r["y"]), float(r["z"])]))
    ids = sorted(enter, key=lambda i: (enter[i][0], i))
    distance = np.array([np.linalg.norm(enter[i][1] - centre) for i in ids])
    fate = np.array([1 if i in first else 0 if i in leave else -1 for i in ids])
    hours = np.array([(first[i] - enter[i][0]) / 3600 if i in first else np.nan for i in ids])
    return distance, fate, hours, (end - START) / 3600
