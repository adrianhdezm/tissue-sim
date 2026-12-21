#!/usr/bin/env python3
"""Figures and tables of the Belousov et al. (2024) case study.

    python3 analyze.py CASE_DIR RESULTS_DIR

reads RESULTS_DIR (results/belousov-2024/, written by run.py and ising.py) and writes
figures/*.png, data/*.csv and figures/summary.md in CASE_DIR. Each figure draws the
paper's curves (paper.py, from the PDF's vector paths) next to ours on the same axes.
"""
import csv, glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper  # noqa: E402

CASE, RES = sys.argv[1], sys.argv[2]
FIG, DATA = os.path.join(CASE, 'figures'), os.path.join(CASE, 'data')
os.makedirs(FIG, exist_ok=True)
os.makedirs(DATA, exist_ok=True)
DT = 0.25
EPI_C, PRE_C = '#9c2a5a', '#4b7a1f'
SUMMARY = []
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'figure.dpi': 150})


def load(name, col, dt=DT, gain=False):
    """Mean, standard error and count of column `col` over the seeds of a run set, on
    the sample times of the first seed (min). With `gain`, each run's value at t = 0 is
    subtracted first."""
    runs = []
    for f in sorted(glob.glob(os.path.join(RES, name, 'seed*', 'series.csv'))):
        if not os.path.exists(os.path.join(os.path.dirname(f), 'timing.txt')):
            continue
        with open(f) as h:
            rows = list(csv.DictReader(h))
        runs.append(([float(r['time']) if 'time' in r else int(r['mcs']) * dt for r in rows], [float(r[col]) for r in rows]))
    if not runs:
        return None
    n = min(len(r[0]) for r in runs)
    t = np.array(runs[0][0][:n])
    y = np.array([r[1][:n] for r in runs])
    if gain:
        y = y - y[:, :1]
    return t, np.nanmean(y, 0), np.nanstd(y, 0) / np.sqrt(len(runs)), len(runs)


def at(curve, x):
    c = np.array(curve)
    return float(np.interp(x, c[:, 0], c[:, 1]))


def rms(curve, sim, lo=0, hi=480):
    t, m = sim[0], sim[1]
    xs = [x for x in np.array(curve)[:, 0] if lo <= x <= hi]
    return float(np.sqrt(np.mean([(at(curve, x) - np.interp(x, t, m)) ** 2 for x in xs])))


def save_series(name, cols, path):
    out = []
    for c in cols:
        out.append(load(name, c))
    if out[0] is None:
        return
    with open(os.path.join(DATA, path), 'w') as h:
        w = csv.writer(h)
        w.writerow(['t_min'] + [f'{c}_{k}' for c in cols for k in ('mean', 'se')] + ['runs'])
        for i, t in enumerate(out[0][0]):
            w.writerow([t] + [f'{o[k][i]:.5f}' for o in out for k in (1, 2)] + [out[0][3]])


# --- Fig. 2: Ising chain ------------------------------------------------------------
def fig2():
    p = os.path.join(RES, 'ising', 'ising.json')
    if not os.path.exists(p):
        return
    r = json.load(open(p))
    fig, ax = plt.subplots(1, 2, figsize=(8, 3))
    lv = np.array(r['levels'])
    n = sum(r['CT'])
    th = np.log10(np.array(r['theory']) * n)
    wdt = 0.8
    for k, (name, c) in enumerate([('theory', '#999'), ('MA', '#f5a54a'), ('CT', '#5aa0d6'), ('DT', '#c9d67a')]):
        y = th if name == 'theory' else np.log10(np.maximum(np.array(r[name]), 1))
        ax[0].bar(lv + (k - 1.5) * wdt, y, wdt, color=c,
                  label=name + ('' if name == 'theory' else f" (p = {r['p_' + name]:.2f})"))
    ax[0].set_xlabel('Energy level (J = 1)'); ax[0].set_ylabel('log10(counts)')
    ax[0].set_title('(a) canonical distribution, T = 2J, 10⁴ runs', fontsize=9)
    ax[0].legend(fontsize=7)
    t = np.array(r['times'])
    for k, c in [('MA', '#f5a54a'), ('fast', '#1f77b4'), ('slow', '#7b3fa0')]:
        s = np.array(r['relax_' + k])
        lab = {'MA': 'MA (1 sweep per unit)', 'fast': 'CT (fast)', 'slow': 'CT (slow)'}[k]
        ax[1].plot(t, s[:, 0], color=c, label=lab)
        ax[1].fill_between(t, s[:, 0] - s[:, 1], s[:, 0] + s[:, 1], color=c, alpha=0.25)
    for T in ('1.8', '2.0'):
        ax[1].axhline(r[f'mean_T{T}'], ls='--', lw=0.8, color='k')
    ax[1].axvline(20, ls=':', color='k', lw=0.8)
    ax[1].set_xlabel('Time (arb. units)'); ax[1].set_ylabel('⟨H⟩ (J = −1)')
    ax[1].set_title('(b) relaxation after T: 1.8 → 2.0 at t₀ = 20', fontsize=9)
    ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig2-ising.png')); plt.close(fig)
    SUMMARY.append('## Fig. 2 (Ising chain)\n')
    SUMMARY.append(f"χ² p values against the exact distribution: CT {r['p_CT']:.3f} (paper 0.966), "
                   f"MA {r['p_MA']:.3f} (0.986), DT {r['p_DT']:.3f} (0.997).\n")


# --- Fig. 3 ------------------------------------------------------------------------
def fig3():
    s = load('main', 'score')
    if s is None:
        return
    save_series('main', ['score', 'ar_epi', 'ar_pre', 'ar2_epi', 'ar2_pre', 'cells_epi',
                         'cells_pre', 'volume_epi', 'volume_pre'], 'fig3-main.csv')
    fig, ax = plt.subplots(1, 2, figsize=(8, 3))
    e = np.array(paper.FIG3C_EXP); ps = np.array(paper.FIG3C_SIM)
    ax[0].plot(e[:, 0], e[:, 1], color='#5aa0d6', lw=2, alpha=0.6, label='experiment (paper)')
    ax[0].plot(ps[:, 0], ps[:, 1], 'k--', label='simulation (paper, 500 runs)')
    m = s[0] <= 480
    ax[0].plot(s[0][m], s[1][m], color='#d62728', label=f'TissueSim ({s[3]} runs)')
    ax[0].fill_between(s[0][m], (s[1] - s[2])[m], (s[1] + s[2])[m], color='#d62728', alpha=0.25)
    ax[0].set_xlabel('Time (min)'); ax[0].set_ylabel('Sorting score'); ax[0].set_ylim(-0.1, 1.05)
    ax[0].set_title('Fig. 3(c)', fontsize=9); ax[0].legend(fontsize=7, loc='lower right')
    for col, curve_s, curve_e, c, lab in [('ar_epi', paper.FIG3D_SIM_EPI, paper.FIG3D_EXP_EPI, EPI_C, 'EPI'),
                                          ('ar_pre', paper.FIG3D_SIM_PRE, paper.FIG3D_EXP_PRE, PRE_C, 'PrE')]:
        a = load('main', col)
        ce, cs = np.array(curve_e), np.array(curve_s)
        ax[1].plot(ce[:, 0], ce[:, 1], color=c, lw=0.8, alpha=0.5, label=f'{lab} experiment (paper, 2D)')
        ax[1].plot(cs[:, 0], cs[:, 1], color=c, ls='--', label=f'{lab} simulation (paper)')
        ax[1].plot(a[0], a[1], color=c, lw=2, label=f'{lab} TissueSim')
    ax[1].set_xlabel('Time (min)'); ax[1].set_ylabel('Aspect ratio √(λmin/λmax)'); ax[1].set_ylim(0, 1)
    ax[1].set_title('Fig. 3(d)', fontsize=9); ax[1].legend(fontsize=6, ncol=2, loc='lower left')
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig3cd.png')); plt.close(fig)
    SUMMARY.append('## Fig. 3\n')
    SUMMARY.append('| t (min) | score, TissueSim | paper simulation | experiment |\n|---|---|---|---|\n')
    for x in [10, 30, 60, 100, 200, 300, 480]:
        SUMMARY.append(f'| {x} | {np.interp(x, s[0], s[1]):.3f} ± {np.interp(x, s[0], s[2]):.3f} | '
                       f'{at(paper.FIG3C_SIM, x):.3f} | {at(paper.FIG3C_EXP, x):.3f} |\n')
    SUMMARY.append(f'\nRMS difference over 0–480 min: {rms(paper.FIG3C_SIM, s):.3f} from the paper\'s '
                   f'simulation, {rms(paper.FIG3C_EXP, s, 20):.3f} from the experiment (20–480 min).\n\n')
    SUMMARY.append('| t (min) | AR EPI | paper sim | AR PrE | paper sim |\n|---|---|---|---|---|\n')
    ae, ap = load('main', 'ar_epi'), load('main', 'ar_pre')
    for x in [0, 100, 200, 400, 600, 750]:
        SUMMARY.append(f'| {x} | {np.interp(x, ae[0], ae[1]):.3f} | {at(paper.FIG3D_SIM_EPI, x):.3f} | '
                       f'{np.interp(x, ap[0], ap[1]):.3f} | {at(paper.FIG3D_SIM_PRE, x):.3f} |\n')
    SUMMARY.append('\n')


# --- Fig. 3(b): aggregates -----------------------------------------------------------
def render(path, n=84, cut=False):
    b = open(path, 'rb').read()
    ids = np.frombuffer(b[:4 * n ** 3], dtype='<u4').reshape(n, n, n)  # z, y, x
    types = np.frombuffer(b[4 * n ** 3:], dtype='u1')
    occ = ids > 0
    if cut:  # keep the half z ≥ the centre: a cross-section
        zc = int(np.round(np.nonzero(occ)[0].mean()))
        occ[zc + 1:] = False
    # view along −z (from above): the topmost occupied voxel
    zs = np.where(occ.any(0), n - 1 - np.argmax(occ[::-1], 0), -1)
    img = np.ones((n, n, 3))
    yy, xx = np.nonzero(zs >= 0)
    z = zs[yy, xx]
    cid = ids[z, yy, xx]
    ty = types[cid]
    base = np.where(ty[:, None] == 1, np.array([0.85, 0.2, 0.75]), np.array([0.25, 0.75, 0.2]))
    zmin, zmax = z.min(), z.max()
    shade = 0.55 + 0.45 * (z - zmin) / max(zmax - zmin, 1)
    col = base * shade[:, None]
    # darken borders between cells
    pad = np.zeros((n + 2, n + 2), dtype=np.int64); pad[1:-1, 1:-1] = np.where(zs >= 0, ids[np.clip(zs, 0, None), *np.indices((n, n))], 0)
    c0 = pad[1:-1, 1:-1]
    edge = (c0 != pad[:-2, 1:-1]) | (c0 != pad[2:, 1:-1]) | (c0 != pad[1:-1, :-2]) | (c0 != pad[1:-1, 2:])
    col[edge[yy, xx]] *= 0.45
    img[yy, xx] = col
    return img


def fig3b():
    files = sorted(glob.glob(os.path.join(RES, 'main', 'seed1', 'lattice-*.bin')))
    if len(files) < 2:
        return
    fig, ax = plt.subplots(2, 2, figsize=(5, 5))
    for j, f in enumerate([files[0], files[-1]]):
        t = int(os.path.basename(f)[8:14]) * DT
        for i, cut in enumerate([False, True]):
            ax[i, j].imshow(render(f, cut=cut), interpolation='nearest')
            ax[i, j].set_axis_off()
            ax[i, j].set_title(f"{t:.0f} min, {'cross-section' if cut else 'surface'}", fontsize=8)
    fig.suptitle('Fig. 3(b): TissueSim, seed 1 (EPI magenta, PrE green)', fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig3b-aggregate.png')); plt.close(fig)


# --- Fig. 4 ------------------------------------------------------------------------
def fig4():
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
    # (a)
    cols = {'m1.9': ('#bcd65e', -1.9), 'm0.5': ('#2aa387', -0.5), 'p1.9': ('#1c0e6b', 1.9)}
    rows = []
    for k, (c, d) in cols.items():
        p = np.array(paper.FIG4A[k])
        ax[0].plot(p[:, 0], p[:, 1], color=c, ls='--', lw=1)
        s = load(f'fig4a/d{d:+.1f}', 'score')
        if s:
            m = s[0] >= 75
            ax[0].plot(s[0][m], 10 * (1 - s[1][m]), color=c, lw=2, label=f'δα = {d}')
    p = np.array(paper.FIG4A['hom0.2']); ax[0].plot(p[:, 0], p[:, 1], color='k', ls=':', lw=1)
    s = load('fig4a/hom0.2', 'score')
    if s:
        m = s[0] >= 75
        ax[0].plot(s[0][m], 10 * (1 - s[1][m]), color='k', lw=1.5, label='α = 0.2 all')
    ax[0].set_yscale('log'); ax[0].set_xlabel('Time (min)'); ax[0].set_ylabel('10·(1 − s)')
    ax[0].set_title('Fig. 4(a): solid TissueSim, dashed paper', fontsize=9); ax[0].legend(fontsize=7)
    ins = ax[0].inset_axes([0.55, 0.62, 0.42, 0.33])
    ds, ys, es = [], [], []
    for d in [-1.9, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.9]:
        s = load(f'fig4a/d{d:+.1f}', 'score')
        if s:
            ds.append(d); ys.append(np.interp(480, s[0], s[1])); es.append(np.interp(480, s[0], s[2]))
    if ds:
        ins.errorbar(ds, ys, es, fmt='o', ms=2, color='#d62728')
        ins.plot([-1.9, 1.0], [0.855, 0.91], 'k^', ms=3)
        ins.set_title('s(480 min) vs δα (▲ paper ends)', fontsize=6); ins.tick_params(labelsize=6)
        rows.append(('fig4a inset', list(zip(ds, ys))))
    # (b)
    gcol = {'0': '#1c0e6b', '0.4': '#176387', '0.8': '#2aa387', '1.2': '#5fc576', '1.6': '#c4df5e'}
    for g, c in gcol.items():
        p = np.array(paper.FIG4B[g]); ax[1].plot(p[:, 0], p[:, 1], color=c, ls='--', lw=1)
        s = load(f'fig4b/g{g if g != "0" else 0}', 'score')
        if s:
            m = s[0] <= 480
            ax[1].plot(s[0][m], s[1][m], color=c, lw=2, label=f'g = {g} µm³/min')
            rows.append((f'fig4b g={g}', np.interp(480, s[0], s[1]), at(paper.FIG4B[g], 477)))
    ax[1].set_xlabel('Time (min)'); ax[1].set_ylabel('Sorting score'); ax[1].set_ylim(-0.05, 1)
    ax[1].set_title('Fig. 4(b)', fontsize=9); ax[1].legend(fontsize=7)
    # (c)
    ccol = {'phi-2': '#94c4df', 'phi-4': '#4a98c9', 'phi-6': '#1764ab', 'phi-8': '#08306b',
            'Te0.1': '#fdcab5', 'Te1': '#fc8a6a', 'Te3': '#f14432', 'Te5': '#bc141a'}
    for k, c in ccol.items():
        p = np.array(paper.FIG4C[k]); ax[2].plot(p[:, 0], p[:, 1], color=c, ls='--', lw=1)
        name = f"fig4c/phi{k[3:]}" if k.startswith('phi') else f"fig4c/Te{k[2:]}"
        s = load(name, 'score')
        if s:
            m = s[0] <= 480
            lab = f'φ̄ = {k[3:]}·10⁴' if k.startswith('phi') else f'T_e = {k[2:]}·10⁴'
            ax[2].plot(s[0][m], s[1][m], color=c, lw=2, label=lab)
            rows.append((f'fig4c {k}', np.interp(480, s[0], s[1]), at(paper.FIG4C[k], 477)))
    p = np.array(paper.FIG4C['base']); ax[2].plot(p[:, 0], p[:, 1], 'k--', lw=1)
    s = load('fig4b/g0', 'score')
    if s:
        m = s[0] <= 480
        ax[2].plot(s[0][m], s[1][m], 'k', lw=1.5, label='no growth, φ̄ = 0, T')
    ax[2].set_xlabel('Time (min)'); ax[2].set_ylabel('Sorting score'); ax[2].set_ylim(-0.05, 1.05)
    ax[2].set_title('Fig. 4(c), growth off', fontsize=9); ax[2].legend(fontsize=6, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig4.png')); plt.close(fig)
    SUMMARY.append('## Fig. 4\n\n| curve | s(480), TissueSim | paper |\n|---|---|---|\n')
    for r in rows:
        if r[0] == 'fig4a inset':
            continue
        SUMMARY.append(f'| {r[0]} | {r[1]:.3f} | {r[2]:.3f} |\n')
    for r in rows:
        if r[0] == 'fig4a inset':
            SUMMARY.append('\nFig. 4(a) inset, s(480) by δα: ' +
                           ', '.join(f'{d:+.1f}: {y:.3f}' for d, y in r[1]) + ' (paper: 0.855 at −1.9 to 0.91 at 1)\n')
    SUMMARY.append('\n')


# --- The plateau without growth: readings tested -----------------------------------------
PLATEAU = [('plateau/faces-continue', 'as used: paper connectivity test, cycles continued', '#d62728'),
           ('plateau/strict-continue', 'strict box connectivity check', '#888888'),
           ('plateau/faces-fresh', 'division volumes drawn afresh at t = 0', '#ff9f1c'),
           ('plateau/lambda1154', 'λ = κ instead of κ/2', '#2a9d8f'),
           ('plateau/ic1x-faces', 'aggregate grown at 1× rate (4× used)', '#6a4c93'),
           ('plateau/ic16x-faces', 'aggregate grown at 16× rate', '#1d3557')]


def plateau():
    """Growth off, 200 min, fates drawn afresh per seed (independent runs); the score
    gained since t = 0 for each reading, against the paper's g = 0 curve of Fig. 4(b)."""
    if load(PLATEAU[0][0], 'score', gain=True) is None:
        return
    fig, ax = plt.subplots(figsize=(5.5, 4.2))
    p = np.array(paper.FIG4B['0'])
    m = p[:, 0] <= 200
    ax.plot(p[m, 0], p[m, 1], 'k--', label='paper, g = 0 (Fig. 4b)')
    SUMMARY.append('## No growth: the frozen plateau\n\n| reading | runs | gain at 30 min | gain at 200 min |\n|---|---|---|---|\n')
    for name, lab, c in PLATEAU:
        g = load(name, 'score', gain=True)
        if g is None:
            continue
        ax.plot(g[0], g[1], color=c, lw=2 if c == '#d62728' else 1.2, label=f'{lab} ({g[3]})')
        ax.fill_between(g[0], g[1] - g[2], g[1] + g[2], color=c, alpha=0.15)
        SUMMARY.append(f'| {lab} | {g[3]} | {np.interp(30, g[0], g[1]):.3f} | '
                       f'{g[1][-1]:.3f} ± {g[2][-1]:.3f} |\n')
    SUMMARY.append(f'| paper | – | {at(paper.FIG4B["0"], 30):.3f} | {at(paper.FIG4B["0"], 200):.3f} |\n\n')
    ax.set_xlabel('Time (min)'); ax.set_ylabel('Score gained, s(t) − s(0)'); ax.set_ylim(0, 0.3)
    ax.set_title('Growth off: where the aggregate freezes', fontsize=9)
    ax.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.18), ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'plateau-g0.png')); plt.close(fig)


# --- Fig. S2(b) and the fit of the action rates ---------------------------------------
def sweep():
    dirs = sorted(glob.glob(os.path.join(RES, 'sweep', '*')))
    res = []
    for d in dirs:
        s = load(os.path.relpath(d, RES), 'score', dt=0.28)
        if s is None:
            continue
        a0, e, p = map(float, os.path.basename(d).split('_'))
        err = rms(paper.FIG3C_EXP, s, 20)
        res.append((err, a0, e, p, s))
    if not res:
        return
    res.sort(key=lambda r: r[0])
    fig, ax = plt.subplots(1, 2, figsize=(8, 3))
    for r in res:
        m = r[4][0] <= 480
        ax[0].plot(r[4][0][m], r[4][1][m], color='0.75', lw=0.6)
    best = res[0]
    m = best[4][0] <= 480
    ax[0].plot(best[4][0][m], best[4][1][m], 'k', lw=1.5,
               label=f'best match α0, αEPI, αPrE = {best[1]}, {best[2]}, {best[3]}')
    fast = max(res, key=lambda r: np.interp(100, r[4][0], r[4][1]))
    ax[0].plot(fast[4][0][m], fast[4][1][m], color='#e8601c', lw=1.5, label='fastest')
    e = np.array(paper.FIG3C_EXP)
    ax[0].plot(e[:, 0], e[:, 1], color='#5aa0d6', lw=2, alpha=0.7, label='experiment (paper)')
    ax[0].set_xlabel('Sorting time (min)'); ax[0].set_ylabel('Sorting score')
    ax[0].set_title(f'Fig. S2(b): {len(res)} random action rates', fontsize=9); ax[0].legend(fontsize=6)
    A = np.array([[r[1], r[2], r[3], r[0]] for r in res])
    sc = ax[1].scatter(A[:, 2] - A[:, 1], np.array([np.interp(480, r[4][0], r[4][1]) for r in res]),
                       c=A[:, 0], s=10, cmap='viridis_r')
    ax[1].set_xlabel('αPrE − αEPI (1/min)'); ax[1].set_ylabel('s(480 min)')
    fig.colorbar(sc, ax=ax[1], label='α0 (1/min)')
    ax[1].set_title('Final score vs kinetic heterogeneity', fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'figS2b-sweep.png')); plt.close(fig)
    with open(os.path.join(DATA, 'sweep.csv'), 'w') as h:
        w = csv.writer(h); w.writerow(['alpha0', 'alpha_epi', 'alpha_pre', 'rms_vs_experiment', 's100', 's480'])
        for r in res:
            w.writerow([r[1], r[2], r[3], f'{r[0]:.4f}', f'{np.interp(100, r[4][0], r[4][1]):.4f}',
                        f'{np.interp(480, r[4][0], r[4][1]):.4f}'])
    SUMMARY.append('## Fig. S2(b): fit of the action rates\n\n| rank | α0, αEPI, αPrE | RMS vs experiment |\n|---|---|---|\n')
    for k, r in enumerate(res[:5]):
        SUMMARY.append(f'| {k + 1} | {r[1]}, {r[2]}, {r[3]} | {r[0]:.3f} |\n')
    SUMMARY.append('\n')


fig2(); fig3(); fig3b(); fig4(); plateau(); sweep()
with open(os.path.join(FIG, 'summary.md'), 'w') as h:
    h.write('# Belousov et al. (2024): measured values\n\n' + ''.join(SUMMARY))
print(''.join(SUMMARY))
