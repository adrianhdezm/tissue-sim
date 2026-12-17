#!/usr/bin/env python3
"""Every run of the Niculescu, Textor & de Boer (2015) case study, into
results/niculescu-2015/ (about 2 h on four cores).

    python3 docs/case-studies/niculescu-2015/run.py [EXPERIMENT ...] [--jobs 4]

EXPERIMENT is any of: sweep fig3 morpho chemotaxis fig6 protrusions collective tissue
fig10 connectivity performance (default: all). Finished runs (with a timing.txt) are skipped, so a rerun
resumes. Each run's project, as run, is written next to its outputs. Then:

    python3 docs/case-studies/niculescu-2015/analyze.py docs/case-studies/niculescu-2015 results/niculescu-2015

The variants are written from the projects of projects/niculescu-2015/ by changing only
the values listed with each experiment below.
"""

import copy
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
OUT = os.path.join(ROOT, "results", "niculescu-2015")
PROJECTS = os.path.join(ROOT, "projects", "niculescu-2015")

MAX_ACT = [20, 40, 60, 80]
LAMBDA_ACT = [50, 100, 150, 200]


def load(name):
    with open(os.path.join(PROJECTS, name)) as f:
        return yaml.safe_load(f)


def single(lam, mx):
    p = load("niculescu-2015-single.yaml")
    if lam == 0:
        del p["simulation"]["act"]
    else:
        p["simulation"]["act"] = [{"type": "cell", "lambda": float(lam), "max": int(mx)}]
    return p


def job(name, project, until, *args):
    return (name, project, until, list(args))


def sweep():
    """Figs 4A and 5: 10 runs of 30 000 MCS per (λ_Act, Max_Act), and the plain CPM."""
    jobs = []
    for seed in range(1, 11):
        jobs.append(job(f"sweep/noact/s{seed}", single(0, 20), 30000, "--seed", str(seed),
                        "--track", "cell"))
        for lam in LAMBDA_ACT:
            for mx in MAX_ACT:
                jobs.append(job(f"sweep/l{lam}-m{mx}/s{seed}", single(lam, mx), 30000,
                                "--seed", str(seed)))
    return jobs


def fig3():
    """Fig. 3: an amoeboid and a keratocyte-like cell (λ_Act = 200), 3500 MCS, the cell
    every 500 MCS."""
    times = ",".join(str(t) for t in range(500, 3501, 500))
    return [job(f"fig3/m{mx}", single(200, mx), 3500, "--seed", "3", "--activity", times)
            for mx in (20, 80)]


def morpho():
    """Fig. 4B: the morphospace, λ_Act ∈ {10, 100, 200} × Max_Act ∈ {20, 40, 80}."""
    times = "1000,2000,3000"
    return [job(f"morpho/l{lam}-m{mx}", single(lam, mx), 3000, "--seed", "5",
                "--activity", times)
            for lam in (10, 100, 200) for mx in (20, 40, 80)]


def chemo_project(lam, mx, chem):
    p = load("niculescu-2015-chemotaxis.yaml")
    s = p["simulation"]
    if lam == 0:
        del s["act"]
    else:
        s["act"] = [{"type": "cell", "lambda": float(lam), "max": int(mx)}]
    s["chemotaxis"][0]["lambda"] = float(chem)
    return p


CHEMO_LAMBDA = [0, 2.5, 5, 10, 15, 20, 25, 50, 75, 100, 150]
CHEMO_CELLS = {"cpm": (0, 20), "amoeboid": (200, 20), "keratocyte": (200, 80)}


def chemotaxis():
    """Figs 6 and 8: 30 runs of 5000 MCS per cell type and λ_Chemotaxis."""
    jobs = []
    for cell, (lam, mx) in CHEMO_CELLS.items():
        for chem in CHEMO_LAMBDA:
            for seed in range(1, 31):
                extra = ["--track", "cell"]
                jobs.append(job(f"chemotaxis/{cell}-c{chem}/s{seed}",
                                chemo_project(lam, mx, chem), 5000, "--seed", str(seed),
                                *extra))
    return jobs


def fig6():
    """Fig. 6: an amoeboid and a keratocyte-like cell at λ_Chemotaxis = 150 that start
    near the low end of the gradient (y = 37, as in the paper's figure), 2000 MCS, the
    activity every 100 MCS."""
    jobs = []
    for cell in ("amoeboid", "keratocyte"):
        lam, mx = CHEMO_CELLS[cell]
        p = chemo_project(lam, mx, 150)
        g = p["simulation"]["initialization"]["scatter"]["cells"][0]
        g["count"], g["only"] = 16, [1]  # the box at (37, 37) of a 4 x 4 grid
        jobs.append(job(f"fig6/{cell}", p, 2000, "--seed", "1", "--track", "cell",
                        "--activity", ",".join(str(t) for t in range(100, 2001, 100))))
    return jobs


PROTRUSION_MCS = 300


def protrusions():
    """Fig. 7: 25 amoeboid cells per λ_Chemotaxis ∈ {0, 75, 150}, imaged at 300 MCS
    (before the fastest cells reach the end of the gradient)."""
    return [job(f"protrusions/c{chem}/s{seed}", chemo_project(200, 20, chem), PROTRUSION_MCS,
                "--seed", str(seed), "--activity", str(PROTRUSION_MCS), "--sample", "100")
            for chem in (0, 75, 150) for seed in range(1, 26)]


COVERAGE = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
# J_cell,cell for γ_cell,medium = 0 (neutral), 50 (medium) and 100 (high) [P].
ADHESION = {"neutral": 40.0, "medium": -60.0, "high": -160.0}


def collective_project(mx, adhesion, coverage, side=500):
    p = load("niculescu-2015-collective.yaml")
    s = p["simulation"]
    s["width"] = s["height"] = side
    s["act"][0]["max"] = int(mx)
    s["adhesion_matrix"][1][1] = ADHESION[adhesion]
    area = s["target_cell_areas"]["cell"]
    n = max(1, round(math.sqrt(coverage * side * side / area)))
    box = side / n
    g = s["initialization"]["scatter"]["cells"][0]
    g["count"] = n * n
    g["size"] = int(min(round(math.sqrt(area)), math.floor(box)))
    return p


COLLECTIVE_MCS = 20000


def collective():
    """Fig. 9: Max_Act ∈ {20, 80} × adhesion × coverage, 20 000 MCS on the paper's
    500 × 500 lattice, 2 runs with Max_Act = 80 and 1 with Max_Act = 20 (the paper: 30
    runs of 500 000 MCS)."""
    jobs = []
    for mx in (20, 80):
        for adhesion in ADHESION:
            for c in COVERAGE:
                for seed in range(1, 3 if mx == 80 else 2):
                    extra = []
                    if seed == 1 and c in (0.3, 0.8, 1.0):
                        extra = ["--images", str(COLLECTIVE_MCS)]
                    jobs.append(job(f"collective/m{mx}-{adhesion}-f{c}/s{seed}",
                                    collective_project(mx, adhesion, c), COLLECTIVE_MCS,
                                    "--seed", str(seed), *extra))
    return jobs


DENSITY = [0.25, 0.5, 0.75, 1.0]
RIGIDITY = [0.0, 2.0, 5.0, 10.0]


def tissue_project(mx, density, rigidity=2.0, side=500):
    p = load("niculescu-2015-tissue.yaml")
    s = p["simulation"]
    s["width"] = s["height"] = side
    s["act"][0]["max"] = int(mx)
    s["surface_constraint"]["lambda_by_type"]["skin"] = float(rigidity)
    area = s["target_cell_areas"]["skin"]
    # Skin cells on an n × n grid; the T cell takes the box of the middle one.
    n = max(2, round(math.sqrt(density * side * side / area)))
    cells = s["initialization"]["scatter"]["cells"]
    middle = (n // 2) * n + n // 2
    for g in cells:
        g["count"] = n * n
    cells[0]["except"] = [middle]
    cells[1]["only"] = [middle]
    cells[0]["size"] = int(min(12, math.floor(side / n)))
    return p


def tissue():
    """Figs 10 and 11: one Act cell (Max_Act 20 or 80) in tissue of different density
    and rigidity, 6 runs of 20 000 MCS on 500 × 500."""
    jobs = []
    for mx in (20, 80):
        variants = [(f"d{d}", tissue_project(mx, d)) for d in DENSITY]
        variants += [(f"r{r}", tissue_project(mx, 1.0, r)) for r in RIGIDITY if r != 2.0]
        for tag, proj in variants:
            for seed in range(1, 7):
                extra = ["--images", "20000"] if seed == 1 else []
                jobs.append(job(f"tissue/m{mx}-{tag}/s{seed}", proj, 20000, "--seed",
                                str(seed), "--scan", "--track", "tcell", *extra))
    return jobs


CONNECTIVITY = {"none": ([], 0.0), "tcell": (["tcell"], 0.0), "hard": (["skin", "tcell"], 0.0),
                "soft": (["skin", "tcell"], 1000.0)}


def connectivity():
    """How the connectivity rule sets the T cell's motion in full skin (Max_Act = 20),
    with the skin's λ_Perimeter 2 and 0: no rule, the T cell only (the projects), every
    cell, every cell with the authors' code's penalty of 1000; 3 runs of 20 000 MCS."""
    jobs = []
    for rigidity in (2.0, 0.0):
        for tag, (types, penalty) in CONNECTIVITY.items():
            p = tissue_project(20, 1.0, rigidity)
            s = p["simulation"]
            s["connectivity"] = types
            s["connectivity_penalty"] = penalty
            if not types:
                del s["connectivity"], s["connectivity_penalty"]
            for seed in range(1, 4):
                name = f"connectivity/{tag}" + ("" if rigidity == 2.0 else "-r0")
                jobs.append(job(f"{name}/s{seed}", p, 20000, "--seed", str(seed),
                                "--track", "tcell", "--scan"))
    return jobs


def fig10():
    """Fig. 10: 20 T cells (Max_Act = 20) in skin at 100% coverage on 200 × 200, 2000 MCS."""
    # 17 x 17 boxes: with 16 x 16 the skin and 20 smaller T cells leave medium holes.
    p = tissue_project(20, 1.08, side=200)
    cells = p["simulation"]["initialization"]["scatter"]["cells"]
    n = cells[0]["count"]
    boxes = sorted({(k * 37 + 11) % n for k in range(20)})
    cells[0]["except"] = boxes
    cells[1]["only"] = boxes
    return [job("fig10", p, 2000, "--seed", "1", "--track", "tcell", "--images", "2000")]


def performance():
    """Fig. 12: CPU time per MCS with and without the Act model, keratocyte-like cells
    as in Fig. 9 on a 200 × 200 lattice, 3000 MCS, 3 runs per cell number. Run alone
    (--jobs 1) for clean timings."""
    jobs = []
    for n in (1, 4, 9, 16, 36, 49, 64, 100):
        for act in (True, False):
            p = collective_project(80, "neutral", 0.5)
            g = p["simulation"]["initialization"]["scatter"]["cells"][0]
            g["count"] = n
            g["size"] = 14
            if not act:
                del p["simulation"]["act"]
            for seed in range(1, 4):
                jobs.append(job(f"performance/{'act' if act else 'cpm'}-n{n}/s{seed}", p,
                                3000, "--seed", str(seed), "--sample", "3000",
                                "--track", "cell"))
    return jobs


EXPERIMENTS = {
    "sweep": sweep,
    "fig3": fig3,
    "morpho": morpho,
    "chemotaxis": chemotaxis,
    "fig6": fig6,
    "protrusions": protrusions,
    "collective": collective,
    "tissue": tissue,
    "fig10": fig10,
    "connectivity": connectivity,
    "performance": performance,
}


def run(binary, j):
    name, project, until, args = j
    d = os.path.join(OUT, name)
    if os.path.exists(os.path.join(d, "timing.txt")):
        return name, "skipped"
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "input.yaml")
    with open(path, "w") as f:
        yaml.safe_dump(project, f, sort_keys=False)
    cmd = [binary, path, d, str(until)] + [str(a) for a in args]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        return name, "FAILED: " + r.stderr.strip()[-400:]
    return name, "ok"


def main():
    argv = sys.argv[1:]
    jobs_n = 4
    if "--jobs" in argv:
        i = argv.index("--jobs")
        jobs_n = int(argv[i + 1])
        del argv[i:i + 2]
    names = argv or list(EXPERIMENTS)
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "tissue-sim-core",
                    "--example", "niculescu_2015", "--manifest-path",
                    os.path.join(ROOT, "Cargo.toml")], check=True)
    os.makedirs(os.path.join(OUT, "bin"), exist_ok=True)
    binary = os.path.join(OUT, "bin", "niculescu_2015")
    # A copy of the binary, so the code can change while the runs go on.
    # Copied then renamed, so that runs still using an older copy keep it.
    shutil.copy(os.path.join(ROOT, "target", "release", "examples", "niculescu_2015"),
                binary + ".new")
    os.replace(binary + ".new", binary)
    todo = [j for n in names for j in EXPERIMENTS[n]()]
    print(f"{len(todo)} runs", flush=True)
    with ThreadPoolExecutor(jobs_n) as pool:
        for k, (name, status) in enumerate(pool.map(lambda j: run(binary, j), todo)):
            if status != "skipped":
                print(f"[{k + 1}/{len(todo)}] {name}: {status}", flush=True)
    print("ALL DONE")


if __name__ == "__main__":
    main()
