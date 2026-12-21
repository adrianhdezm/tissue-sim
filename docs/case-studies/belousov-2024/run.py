#!/usr/bin/env python3
"""Runs the Belousov et al. (2024) case study: grows the initial aggregates, then every
sorting run of the experiments named on the command line (default: all), four at a
time, into results/belousov-2024/. Finished runs (with a timing.txt) are skipped, so a
rerun resumes.

    python3 docs/case-studies/belousov-2024/run.py [--jobs 4] [ic main fig4a ...]
"""
import os, subprocess, sys, random
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
BIN = os.path.join(ROOT, 'target', 'release', 'examples', 'belousov_2024')
PROJ = os.path.join(ROOT, 'projects', 'belousov-2024')
OUT = os.path.join(ROOT, 'results', 'belousov-2024')
ICM = os.path.join(PROJ, 'belousov-2024-icm.yaml')
N_IC = 50                       # initial aggregates, one per seed of `main`
DT = 0.25                       # min per MCS in the project
MIN = lambda m: int(round(m / DT))


def ic(k):
    return os.path.join(OUT, 'ic', f'ic-{k}.pif')


def tasks_ic():
    for k in range(1, N_IC + 1):
        if not os.path.exists(ic(k)):
            yield [BIN, 'grow', os.path.join(PROJ, 'belousov-2024-grow.yaml'), ic(k),
                   '--seed', str(k), '--cells', '26', '--fraction', '0.6']


def tasks_ic_rate(factor, n):
    """Aggregates grown at `factor` × the physiological rate (the project uses 4×)."""
    for k in range(1, n + 1):
        out = os.path.join(OUT, 'plateau', f'ic{factor}x', f'ic-{k}.pif')
        if not os.path.exists(out):
            os.makedirs(os.path.dirname(out), exist_ok=True)
            yield [BIN, 'grow', os.path.join(PROJ, 'belousov-2024-grow.yaml'), out,
                   '--seed', str(k), '--cells', '26', '--fraction', '0.6',
                   '--set', f'volume_rate={0.84 * factor}']


def sort(name, seed, sets=(), until=MIN(480), sample=8, lattice=None, dt=None, ic_file=None,
         extra=()):
    """One sorting run. With `dt`, the run uses that time step (min per MCS): the
    process is the same continuous-time one, only sampled less often, and `until` and
    `sample` are given in project MCS (0.25 min) and converted."""
    if dt is not None:
        until, sample = int(round(until * DT / dt)), max(1, int(round(sample * DT / dt)))
        sets = list(sets) + [f'time_step={dt}']
        sets = [f'volume_rate={round(float(x.split("=")[1]) / DT * dt, 6)}' if x.startswith('volume_rate=') else x
                for x in sets]
        if not any(x.startswith('volume_rate=') or x.startswith('no_proliferation') for x in sets):
            sets.append(f'volume_rate={round(0.84 / DT * dt, 6)}')
    out = os.path.join(OUT, name, f'seed{seed}')
    if os.path.exists(os.path.join(out, 'timing.txt')):
        return None
    cmd = [BIN, 'sort', ICM, ic_file or ic((seed - 1) % N_IC + 1), out, '--seed', str(seed),
           '--sample', str(sample), '--until', str(until), *extra]
    for s in sets:
        cmd += ['--set', s]
    if lattice:
        cmd += ['--lattice', ','.join(map(str, lattice))]
    return cmd


def alphas(a0, epi, pre):
    return [f'alpha.medium={a0}', f'alpha.epi={epi}', f'alpha.pre={pre}']


DELTAS = [-1.9, -1.0, -0.5, 0.5, 1.0, 1.9]
FAST = 0.4                      # min per MCS for the parameter series (α·Δt ≤ 1)
SEEDS = range(1, 17)


def experiments():
    ex = {}
    # Fig. 3(c, d): the best match, 760 min (Fig. 3d runs that long); lattices for Fig. 3(b)
    ex['main'] = [sort('main', s, until=MIN(760),
                       lattice=[0, MIN(480)] if s <= 3 else None) for s in range(1, 51)]
    # The same at Δt = 0.4 min: the kinetics is exact in continuous time, so the time step
    # must not matter (a check), and fewer attempts are thinned (faster).
    ex['main-dt0.4'] = [sort('main-dt0.4', s, dt=FAST) for s in range(1, 21)]
    # Fig. 4(a): heterogeneity δα = (αPrE − αEPI)/α0 at α0 = 1/min, mean rate 1/min [I],
    # and homogeneous rates 0.2/min
    ex['fig4a'] = [sort(f'fig4a/d{d:+.1f}', s, sets=alphas(1.0, round(1 - d / 2, 3), round(1 + d / 2, 3)), dt=FAST)
                   for d in DELTAS for s in SEEDS]
    ex['fig4a'] += [sort('fig4a/hom0.2', s, sets=alphas(0.2, 0.2, 0.2), dt=FAST) for s in SEEDS]
    # Fig. 4(b): growth rate g (µm³/min); no growth at g = 0
    ex['fig4b'] = [sort(f'fig4b/g{g}', s, sets=[f'volume_rate={g * DT}'] if g else ['volume_rate=0'],
                        dt=FAST)
                   for g in [0, 0.4, 0.8, 1.2, 1.6] for s in SEEDS]
    # Fig. 4(c): no growth; active exponent φ = −φ̄/k_BT [I], or effective temperature
    ex['fig4c'] = [sort(f'fig4c/phi{p}', s, sets=['volume_rate=0', f'active_exponent={-p * 1e4}'], dt=FAST)
                   for p in [-2, -4, -6, -8] for s in SEEDS]
    ex['fig4c'] += [sort(f'fig4c/Te{t}', s, sets=['volume_rate=0', f'temperature={t * 1e4}'], dt=FAST)
                    for t in [0.1, 1, 3, 5] for s in SEEDS]
    # SM Fig. S2(b) and the fit of Fig. 3(c): random action rates in (0.10, 3.57)/min;
    # Δt = 0.28 min keeps α·Δt ≤ 1, with g rescaled
    rng = random.Random(2024)
    combos = [tuple(round(rng.uniform(0.10, 3.57), 2) for _ in range(3)) for _ in range(60)]
    ex['sweep'] = [sort(f'sweep/{a0}_{e}_{p}', s,
                        sets=alphas(a0, e, p) + ['time_step=0.28', f'volume_rate={3.36 * 0.28}'],
                        until=int(480 / 0.28), sample=7)
                   for (a0, e, p) in combos for s in range(1, 3)]
    # The plateau without growth, one reading at a time: 200 min, fates drawn afresh per
    # seed, so that runs are independent and paired
    g0 = ['volume_rate=0']
    readings = {'faces-continue': [], 'strict-continue': ['connectivity_faces=0', 'connectivity_strict=1'],
                'faces-fresh': ['continue_cycles=0'], 'lambda1154': ['lambda_volume=1154']}
    ex['plateau'] = [sort(f'plateau/{r}', s, sets=g0 + x, until=MIN(200), sample=8, dt=FAST,
                          extra=['--refate', '0.6'])
                     for r, x in readings.items() for s in range(1, 49)]
    for f in (1, 16):
        ex['plateau'] += [sort(f'plateau/ic{f}x-faces', s, sets=g0, until=MIN(200), sample=8, dt=FAST,
                               ic_file=os.path.join(OUT, 'plateau', f'ic{f}x', f'ic-{s}.pif'),
                               extra=['--refate', '0.6'])
                          for s in range(1, 25)]
    return ex


def main():
    args = sys.argv[1:]
    jobs = 4
    if '--jobs' in args:
        i = args.index('--jobs'); jobs = int(args[i + 1]); del args[i:i + 2]
    subprocess.run(['cargo', 'build', '--release', '-p', 'tissue-sim-core', '--example',
                    'belousov_2024'], cwd=ROOT, check=True)
    os.makedirs(os.path.join(OUT, 'ic'), exist_ok=True)
    ex = experiments()
    names = args or ['ic'] + list(ex)
    run = lambda cmd: subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    with ThreadPoolExecutor(jobs) as pool:
        if 'ic' in names:
            list(pool.map(run, list(tasks_ic())))
        if 'plateau' in names:
            list(pool.map(run, list(tasks_ic_rate(1, 24)) + list(tasks_ic_rate(16, 24))))
        for name in names:
            if name == 'ic':
                continue
            todo = [c for c in ex[name] if c]
            print(f'{name}: {len(todo)} runs', flush=True)
            list(pool.map(run, todo))


if __name__ == '__main__':
    main()
