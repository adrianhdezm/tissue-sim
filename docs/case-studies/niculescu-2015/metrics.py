"""The paper's migration measures (Methods, "Measurements"), computed from the
`tracks.csv` of the runner (centroids unwrapped, sampled every Δt = 20 MCS)."""

import csv
import math

import numpy as np
from scipy.optimize import curve_fit


def read_tracks(path):
    """{id: array of rows (t, x, y, length, width, angle, area)}."""
    rows = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            if not r.get("area"):
                continue  # a run still writing its last line
            rows.setdefault(int(r["id"]), []).append(
                [float(r[k]) for k in ("t", "x", "y", "length", "width", "angle", "area")])
    return {k: np.array(v) for k, v in rows.items()}


def furth(t, m, p):
    """Fürth's MSD of a persistent random walk in 2D: 4M(t − P(1 − e^{−t/P}))."""
    return 4.0 * m * (t - p * (1.0 - np.exp(-t / p)))


def msd(xy, step, max_lag):
    lags = np.arange(1, max_lag + 1)
    out = np.array([np.mean(np.sum((xy[k:] - xy[:-k]) ** 2, axis=1)) for k in lags])
    return lags * step, out


def fit_furth(tau, m2):
    """(M, P) of the Fürth fit, by least squares on the MSD."""
    try:
        (m, p), _ = curve_fit(furth, tau, m2, p0=(max(m2[-1] / (4 * tau[-1]), 1e-3), 100.0),
                              bounds=([1e-9, 1e-3], [1e6, 1e7]), maxfev=20000)
        return m, p
    except RuntimeError:
        return float("nan"), float("nan")


def autocorrelation_time(d, step):
    """The time over which the direction of migration loses its correlation: C(τ) =
    ⟨cos θ(t, t + τ)⟩ of the unit displacements, fitted with e^{−τ/P} from τ = Δt up to
    the first lag at which C falls below 1/e. 0 when C(Δt) ≤ 0."""
    n = np.linalg.norm(d, axis=1)
    ok = n > 0
    u = np.zeros_like(d)
    u[ok] = d[ok] / n[ok, None]
    taus, cs = [], []
    for k in range(1, len(u) // 2):
        c = np.mean(np.sum(u[k:] * u[:-k], axis=1))
        taus.append(k * step)
        cs.append(c)
        if c < math.exp(-1) or c <= 0:
            break
    taus, cs = np.array(taus), np.array(cs)
    good = cs > 0
    if not good.any():
        return 0.0
    # Least squares of log C = −τ/P through the origin.
    t, lc = taus[good], np.log(cs[good])
    slope = np.sum(t * lc) / np.sum(t * t)
    return -1.0 / slope if slope < 0 else float("inf")


def track_measures(tr, step=20, skip=0, fit_fraction=0.1):
    """The paper's measures of one cell's track: speed (sites/MCS), turning angle,
    orientation-direction angle (degrees), length, persistence time and motility
    coefficient. M comes from a Fürth fit (M and P free) to the MSD at lags up to
    `fit_fraction` of the track (10%: 3000 MCS of a 30 000-MCS run); the persistence time
    from the autocorrelation of the direction of migration (the Fürth P is returned as
    `persistence_fit`)."""
    tr = tr[tr[:, 0] >= skip]
    xy = tr[:, 1:3]
    d = np.diff(xy, axis=0)
    dist = np.linalg.norm(d, axis=1)
    speed = dist / step
    moving = dist > 0
    # Turning angle between consecutive displacements.
    a, b = d[:-1], d[1:]
    na, nb = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
    okt = (na > 0) & (nb > 0)
    cosang = np.clip(np.sum(a[okt] * b[okt], axis=1) / (na[okt] * nb[okt]), -1, 1)
    turning = np.degrees(np.arccos(cosang))
    # Orientation of the major axis at the end of each displacement vs the displacement.
    ax = np.stack([np.cos(tr[1:, 5]), np.sin(tr[1:, 5])], axis=1)
    cos_o = np.abs(np.sum(ax[moving] * d[moving], axis=1)) / dist[moving]
    orientation = np.degrees(np.arccos(np.clip(cos_o, 0, 1)))
    max_lag = max(2, int(fit_fraction * len(xy)))
    tau, m2 = msd(xy, step, max_lag)
    m, p = fit_furth(tau, m2)
    return {
        "speed": float(np.mean(speed)),
        "turning": float(np.mean(turning)) if len(turning) else float("nan"),
        "orientation": float(np.mean(orientation)) if len(orientation) else float("nan"),
        "length": float(np.mean(tr[:, 3])),
        "motility": m,
        "persistence_fit": p,
        "persistence": autocorrelation_time(d, step),
    }


def order_index(tracks, t_from):
    """Mean over samples from `t_from` of |Σ v_i/|v_i|| / n, v_i the displacement of
    cell i over one sample interval."""
    ids = sorted(tracks)
    times = tracks[ids[0]][:, 0]
    sel = times >= t_from
    vals = []
    for k in np.nonzero(sel)[0]:
        if k == 0:
            continue
        s = np.zeros(2)
        n = 0
        for i in ids:
            tr = tracks[i]
            if len(tr) <= k or tr[k, 0] != times[k]:
                continue
            v = tr[k, 1:3] - tr[k - 1, 1:3]
            nv = np.linalg.norm(v)
            if nv > 0:
                s += v / nv
                n += 1
        if n:
            vals.append(np.linalg.norm(s) / n)
    return float(np.mean(vals)) if vals else float("nan")
