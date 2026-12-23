#!/usr/bin/env python3
"""Every run of the Kleinstreuer et al. (2013) case study, into
results/kleinstreuer-2013/ (about 5 h on four cores).

    python3 docs/case-studies/kleinstreuer-2013/run.py [EXPERIMENT ...] [--jobs 4]
                                                       [--seeds 30]

EXPERIMENT is any of: exposure lattice coupled (default: all). Finished runs (with a
metadata.json) are skipped, so a rerun resumes. Each run's project, as run, is written
next to its outputs. Then:

    python3 docs/case-studies/kleinstreuer-2013/analyze.py \
        docs/case-studies/kleinstreuer-2013 results/kleinstreuer-2013

The experiments:

* **exposure** — the paper's Fig. 8: 30 seeds of 10 000 MCS for each of the control, the
  low (4.44 µM) and the high (40 µM) 5HPP-33 concentration, from the three projects of
  `projects/kleinstreuer-2013/` unchanged. 90 runs, the bulk of the time.
* **lattice** — the same control on the square lattice, 5 seeds, to show what the
  hexagonal lattice is worth: the surface a cell of a given area has decides when the
  model's shared-surface rules fire.
* **coupled** — the control with the two `CouplingTerm`s of the published XML switched
  on, 1 seed of 2000 MCS, which is all it takes to see VEGF165 diverge.
"""

import copy
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
OUT = os.path.join(ROOT, "results", "kleinstreuer-2013")
PROJECTS = os.path.join(ROOT, "projects", "kleinstreuer-2013")

#: Seeds per exposure in the paper (Results, "Quantitative Analysis with AngioTool").
SEEDS = 30
#: Run length: 10 000 MCS is the paper's ~3 h of development.
MCS = 10000

CONDITIONS = ("control", "5hpp33-low", "5hpp33-high")


def load(condition):
    with open(os.path.join(PROJECTS, f"kleinstreuer-2013-{condition}.yaml")) as f:
        return yaml.safe_load(f)


def job(name, project, mcs, *args):
    return (name, project, mcs, [str(a) for a in args])


def exposure(seeds):
    """Fig. 8: `seeds` runs of 10 000 MCS for each exposure, snapshots at the times of
    Fig. 1."""
    jobs = []
    for condition in CONDITIONS:
        project = load(condition)
        for seed in range(1, seeds + 1):
            # Only the first seed keeps the whole time course of snapshots; the rest
            # need the last one, which is what AngioTool scores.
            if seed > 1:
                project = copy.deepcopy(project)
                project["protocol"]["snapshot_mcs"] = [MCS]
            jobs.append(job(f"exposure/{condition}/s{seed}", project, MCS, "--seed", seed))
    return jobs


def square(project):
    """The same model on the square lattice."""
    p = copy.deepcopy(project)
    p["simulation"]["lattice"] = "square"
    p["name"] = p["name"] + "-square"
    return p


def lattice(seeds):
    """The control on the square lattice, for the lattice comparison."""
    p = square(load("control"))
    return [job(f"lattice/square/s{seed}", p, MCS, "--seed", seed)
            for seed in range(1, min(seeds, 5) + 1)]


#: The two coupling terms of the published XML for VEGF165 (eq. 8): sVEGFR1 sequesters
#: it, proteases release it from the matrix.
COUPLING = [
    {"field": "sol_flt1", "coefficient": -0.02},
    {"field": "protease", "coefficient": 0.02},
]


def coupled(_seeds):
    """The control with the published coupling terms, which make VEGF165 diverge."""
    p = load("control")
    for f in p["simulation"]["fields"]:
        if f["name"] == "vegf_ext":
            f["coupling"] = COUPLING
    p["name"] = "kleinstreuer-2013-coupled"
    p["protocol"]["snapshot_mcs"] = [0, 500, 1000, 2000]
    return [job("coupled/s1", p, 2000, "--seed", 1)]


EXPERIMENTS = {"exposure": exposure, "lattice": lattice, "coupled": coupled}


def run(binary, j):
    name, project, mcs, args = j
    d = os.path.join(OUT, name)
    if os.path.exists(os.path.join(d, "metadata.json")):
        return name, "skipped"
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "input.yaml")
    with open(path, "w") as f:
        yaml.safe_dump(project, f, sort_keys=False)
    cmd = [binary, "run", path, "--output", d, "--force", "--quiet", "--mcs", str(mcs)] + args
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        return name, "FAILED: " + r.stderr.strip()[-400:]
    return name, "ok"


def main():
    argv = sys.argv[1:]
    jobs_n, seeds = 4, SEEDS
    for flag, default in (("--jobs", 4), ("--seeds", SEEDS)):
        if flag in argv:
            i = argv.index(flag)
            value = int(argv[i + 1])
            del argv[i:i + 2]
            if flag == "--jobs":
                jobs_n = value
            else:
                seeds = value
    names = argv or list(EXPERIMENTS)
    subprocess.run(["cargo", "build", "--release", "-q", "--manifest-path",
                    os.path.join(ROOT, "Cargo.toml")], check=True)
    os.makedirs(OUT, exist_ok=True)
    binary = os.path.join(ROOT, "target", "release", "tissue-sim")
    todo = [j for n in names for j in EXPERIMENTS[n](seeds)]
    print(f"{len(todo)} runs", flush=True)
    with ThreadPoolExecutor(jobs_n) as pool:
        for k, (name, status) in enumerate(pool.map(lambda j: run(binary, j), todo)):
            if status != "skipped":
                print(f"[{k + 1}/{len(todo)}] {name}: {status}", flush=True)
    print("ALL DONE")


if __name__ == "__main__":
    main()
