"""The readings tested for the missing slowdown in full skin (Fig. 11B; see README.md,
"Investigation of the open deviations"): one amoeboid T cell (Max_Act 20) in tissue
covering 75 % and 100 % of the lattice, three seeds of 6000 MCS each, with the centroid
recorded every MCS so that the speed can be taken over 1, 5 and 20 MCS:

  base   the projects' set-up on 500 x 500
  L300   the same on 300 x 300 (n = 25 for full skin)
  act    skin cells with the T cell's Act parameters, as the authors' TST code gives
         every cell (S1 Code)

    python3 docs/case-studies/niculescu-2015/investigate.py run      # about 10 min, 4 cores
    python3 docs/case-studies/niculescu-2015/investigate.py analyze  # table and figure
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(ROOT, "results", "niculescu-2015", "investigate")
sys.path.insert(0, HERE)
import run as R  # noqa: E402
import paper  # noqa: E402

MCS = 6000
SEEDS = (1, 2, 3)


def variants():
    out = {}
    for d in (0.75, 1.0):
        out[f"base-d{d}"] = R.tissue_project(20, d)
        p = R.tissue_project(20, d)
        p["simulation"]["act"].append({"type": "skin", "lambda": 2000.0, "max": 20})
        out[f"act-d{d}"] = p
    out["L300-d0.75"] = R.tissue_project(20, 0.75, side=300)
    out["L300-d1.0"] = R.tissue_project(20, 1.04, side=300)  # 25 x 25 skin cells: full
    return out


def run():
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "tissue-sim-core", "--example",
                    "niculescu_2015", "--manifest-path", os.path.join(ROOT, "Cargo.toml")],
                   check=True)
    binary = os.path.join(ROOT, "target", "release", "examples", "niculescu_2015")
    jobs = []
    for name, p in variants().items():
        for s in SEEDS:
            d = os.path.join(OUT, name, f"s{s}")
            if os.path.exists(os.path.join(d, "timing.txt")):
                continue
            os.makedirs(d, exist_ok=True)
            path = os.path.join(d, "input.yaml")
            yaml.safe_dump(p, open(path, "w"), sort_keys=False)
            jobs.append([binary, path, d, str(MCS), "--seed", str(s), "--sample", "1",
                         "--track", "tcell", "--scan"])
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda c: subprocess.run(c, capture_output=True, check=True), jobs))


def speeds(d, skip=500):
    t = np.genfromtxt(os.path.join(d, "tracks.csv"), delimiter=",", names=True)
    t = t[t["t"] >= skip]
    xy = np.stack([t["x"], t["y"]], 1)
    return {s: float(np.mean(np.linalg.norm(xy[s:] - xy[:-s], axis=1) / s)) for s in (1, 5, 20)}


def analyze():
    rows = []
    for name in variants():
        v = [speeds(os.path.join(OUT, name, f"s{s}")) for s in SEEDS]
        rows.append((name, {k: (np.mean([x[k] for x in v]), np.std([x[k] for x in v]))
                            for k in (1, 5, 20)}))
    print("| run | speed over 1 MCS | over 5 MCS | over 20 MCS |")
    print("|---|---|---|---|")
    for name, r in rows:
        print(f"| {name} | " + " | ".join(f"{r[k][0]:.3f} ± {r[k][1]:.3f}" for k in (1, 5, 20)) + " |")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sp = paper.TISSUE_SPEED[20]["density"]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    labels = ["paper", "base (500²)", "L300 (300²)", "act (skin with activity)"]
    vals = {"paper": (sp[2], sp[3], 0, 0)}
    for key, lab in zip(("base", "L300", "act"), labels[1:]):
        r = dict(rows)
        a, b = r[f"{key}-d0.75"][20], r[f"{key}-d1.0"][20]
        vals[lab] = (a[0], b[0], a[1], b[1])
    x = np.arange(len(labels))
    w = 0.38
    ax.bar(x - w / 2, [vals[l][0] for l in labels], w, yerr=[vals[l][2] for l in labels],
           label="75 % of the lattice", color="tab:blue")
    ax.bar(x + w / 2, [vals[l][1] for l in labels], w, yerr=[vals[l][3] for l in labels],
           label="100 % (full skin)", color="tab:red")
    ax.set_xticks(x, labels, fontsize=8)
    ax.set_ylabel("T-cell speed (sites/MCS, over 20 MCS)")
    ax.set_title("Fig. 11B, Max_Act = 20: the paper and the tested readings\n"
                 "(3 runs of 6000 MCS each; bars: SD)", fontsize=9)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figures", "investigate-fig11b.png"), dpi=130)
    return rows


if __name__ == "__main__":
    {"run": run, "analyze": analyze}[sys.argv[1]]()
