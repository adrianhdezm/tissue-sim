#!/usr/bin/env python3
"""Table of selected observables at selected times for several runs.

Reads `measurements_annealed.csv` of each run directory written by `tissue-sim run` and
prints, for each run and each requested time, the sample nearest to that time. Used for
the temperature and λ comparisons of the Glazier & Graner (1993) case study. The run
temperature is not a column: annealed samples are measured at T = 0 and record that.

Usage:
    sweep_table.py --times 10,100,1000,4000 RUN_DIR [RUN_DIR ...]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

COLUMNS = [
    "lambda_area", "active_cells", "dark_cells", "light_cells",
    "fraction_light_light", "fraction_dark_dark", "fraction_dark_light",
    "fraction_light_medium", "fraction_dark_medium", "boundary_total",
    "mean_neighbors", "neighbor_mu2",
]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--times", required=True, help="comma-separated MCS")
    args = ap.parse_args(argv)
    times = [float(t) for t in args.times.split(",")]
    print("\t".join(["run", "mcs"] + COLUMNS))
    for run in args.runs:
        with open(run / "measurements_annealed.csv", newline="") as f:
            rows = list(csv.DictReader(f))
        for t in times:
            row = min(rows, key=lambda r: abs(float(r["mcs"]) - t))
            cells = []
            for c in COLUMNS:
                v = float(row[c])
                cells.append(str(int(v)) if v.is_integer() and "fraction" not in c else f"{v:.3f}")
            print("\t".join([run.name, row["mcs"]] + cells))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
