#!/usr/bin/env python3
"""Fig. 2 of Belousov et al. (2024): the Poissonian Ising chain (N = 10, periodic,
H = J Σ σ_i σ_{i+1}), the framework the cellular Potts kinetics is built on.

(a) Energy distribution at T = 2J/k_B (J = 1) from 10⁴ realizations of the continuous-
    time process (CT, exact jump times), the τ-leap in discrete time (DT) and the
    Metropolis algorithm (MA), against the exact canonical distribution; inhomogeneous
    action rates α = 0.1 (odd sites), 0.3 (even). χ² test as the paper's multinomial test.
(b) Relaxation of ⟨H⟩ after a jump from T0 = 1.8 to 2.0 (J = −1) for slow and fast
    action rates, and the Metropolis sweeps.

    python3 ising.py OUT_DIR      # writes ising.json; analyze.py draws the figure
"""
import itertools, json, math, os, sys
import numpy as np

N = 10


def energy(s, J):
    return J * np.sum(s * np.roll(s, -1, axis=-1), axis=-1)


def exact(T, J):
    states = np.array(list(itertools.product([-1, 1], repeat=N)))
    e = energy(states, J)
    w = np.exp(-e / T)
    levels = np.unique(e)
    return levels, np.array([w[e == l].sum() for l in levels]) / w.sum(), states, w / w.sum()


def flip_dH(s, J):
    # ΔH of flipping each spin: −2 J σ_i (σ_{i−1} + σ_{i+1})
    return -2 * J * s * (np.roll(s, 1, axis=-1) + np.roll(s, -1, axis=-1))


def ct(s, alpha, T, J, t_end, rng, record=None):
    """Exact continuous-time kinetics (eqs. 7–8; α depends on the site only, so the
    flip probability is the Glauber form 1/(1 + e^{ΔH/T})). Vectorised over rows by
    uniformisation at rate N·max α."""
    R = s.shape[0]
    amax = alpha.max()
    t = np.zeros(R)
    out = []
    marks = list(record) if record is not None else []
    k = 0
    while True:
        while k < len(marks) and np.all(t >= marks[k]):
            k += 1
        if (t >= t_end).all():
            break
        live = t < t_end
        t[live] += rng.exponential(1 / (N * amax), live.sum())
        # rows whose clock passed a mark record the state before the jump
        i = rng.integers(0, N, R)
        attempt = rng.random(R) < alpha[i] / amax
        dH = flip_dH(s, J)[np.arange(R), i]
        flip = live & attempt & (rng.random(R) < 1 / (1 + np.exp(np.clip(dH / T, -50, 50))))
        s[flip, i[flip]] *= -1
    return s


def ct_series(s, alpha, T_of, J, times, rng):
    """⟨H⟩ at the given times, continuous time; T_of(t) may change in time."""
    R = s.shape[0]
    amax = alpha.max()
    t = rng.exponential(1 / (N * amax), R)
    res = []
    for tm in times:
        while True:
            act = t < tm
            if not act.any():
                break
            i = rng.integers(0, N, R)
            T = np.where(act, T_of(t), 1.0)
            attempt = rng.random(R) < alpha[i] / amax
            dH = flip_dH(s, J)[np.arange(R), i]
            flip = act & attempt & (rng.random(R) < 1 / (1 + np.exp(np.clip(dH / T, -50, 50))))
            s[flip, i[flip]] *= -1
            t[act] += rng.exponential(1 / (N * amax), act.sum())
        res.append(energy(s, J).mean())
        res.append(energy(s, J).std() / math.sqrt(R))
    return np.array(res).reshape(-1, 2)


def dt_leap(s, alpha, T, J, steps, dt, rng):
    """τ-leap: each spin attempts with probability α dt per step; attempts in one step
    use the state at its start (spins rarely attempt together at α dt ≤ 3·10⁻⁵)."""
    R = s.shape[0]
    for _ in range(steps):
        att = rng.random((R, N)) < alpha * dt
        if not att.any():
            continue
        dH = flip_dH(s, J)
        p = 1 / (1 + np.exp(np.clip(dH / T, -50, 50)))
        flip = att & (rng.random((R, N)) < p)
        s[flip] *= -1
    return s


def metropolis(s, T, J, sweeps, rng):
    R = s.shape[0]
    for _ in range(sweeps * N):
        i = rng.integers(0, N, R)
        dH = flip_dH(s, J)[np.arange(R), i]
        acc = rng.random(R) < np.minimum(1, np.exp(np.clip(-dH / T, -50, 50)))
        s[acc, i[acc]] *= -1
    return s


def chi2(counts, p):
    from scipy.stats import chi2 as c2
    n = counts.sum()
    e = n * p
    x = ((counts - e) ** 2 / e).sum()
    return float(c2.sf(x, len(p) - 1))


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else '.'
    rng = np.random.default_rng(2024)
    R = 10_000
    alpha = np.array([0.3 if i % 2 == 0 else 0.1 for i in range(N)])  # α_2i, α_2i+1
    T, J = 2.0, 1.0
    levels, p, _, _ = exact(T, J)
    res = {'levels': levels.tolist(), 'theory': p.tolist()}
    start = lambda: rng.choice([-1, 1], size=(R, N))
    s = ct(start(), alpha, T, J, 200.0, rng)
    e = energy(s, J); res['CT'] = [int((e == l).sum()) for l in levels]
    s = metropolis(start(), T, J, 200, rng)
    e = energy(s, J); res['MA'] = [int((e == l).sum()) for l in levels]
    s = dt_leap(start(), alpha, T, J, 60_000, 1e-3, rng)  # t = 60 (≫ 1/α); dt 10⁻³ [C]
    e = energy(s, J); res['DT'] = [int((e == l).sum()) for l in levels]
    for k in ['CT', 'MA', 'DT']:
        res['p_' + k] = chi2(np.array(res[k]), p)
    # (b) J = −1, T0 = 1.8 → 2.0 at t0
    J, T0, T1, t0 = -1.0, 1.8, 2.0, 20.0
    times = np.linspace(0, 80, 41)
    _, _, states, w = exact(T0, J)
    for name, a_even, a_odd in [('slow', 0.05, 0.08), ('fast', 0.5, 0.7)]:
        al = np.array([a_even if i % 2 == 0 else a_odd for i in range(N)])
        s0 = states[rng.choice(len(states), R, p=w)].copy()
        ser = ct_series(s0, al, lambda t: np.where(t < t0, T0, T1), J, times, rng)
        res['relax_' + name] = ser.tolist()
    # Metropolis: one sweep per time unit [C: MA has no time scale]
    s = states[rng.choice(len(states), R, p=w)].copy()
    ma = []
    for k, tm in enumerate(times):
        ma.append([energy(s, J).mean(), energy(s, J).std() / math.sqrt(R)])
        if k + 1 < len(times):
            s = metropolis(s, T0 if tm < t0 else T1, J, int(times[k + 1] - tm), rng)
    res['relax_MA'] = ma
    res['times'] = times.tolist()
    for T in (T0, T1):
        l, pp, _, _ = exact(T, J)
        res[f'mean_T{T}'] = float((l * pp).sum())
    os.makedirs(out, exist_ok=True)
    json.dump(res, open(os.path.join(out, 'ising.json'), 'w'), indent=1)
    print({k: v for k, v in res.items() if k.startswith('p_') or k.startswith('mean')})


if __name__ == '__main__':
    main()
