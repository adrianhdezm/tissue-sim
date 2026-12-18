#!/usr/bin/env python3
"""Snapshot statistics used by the Glazier & Graner (1993) case study.

The 1993 article reports quantities that the CLI's first versions did not:

* the total boundary length as the *number of mismatched next-nearest-neighbour
  bonds* (Figs. 5a, 8a, 13a, 15c, 16a);
* the third and fourth topological moments μ₃, μ₄ (Tables I–III);
* qualitative features of the patterns (clusters, monolayers, detached cells,
  medium-filled cavities).

The CLI now writes the first two at every sample time (columns `bonds_*`,
`neighbor_mu3`, `neighbor_mu4` and the `*_moore` statistics of `measurements_*.csv`),
with the same conventions; this script still gives the pattern features and serves as
an independent check. It computes them from the snapshot JSON files that `tissue-sim run` writes
(`snapshots/tNNNNN_{raw,annealed}.json`). It needs only Python 3 and NumPy.

Usage:
    analyze_snapshots.py RUN_DIR [RUN_DIR ...] [--raw] [--json]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

MEDIUM, DARK, LIGHT = 0, 1, 2
NAMES = {MEDIUM: "M", DARK: "d", LIGHT: "l"}
AXIAL = [(0, 1), (1, 0)]
DIAGONAL = [(1, 1), (1, -1)]


def load(path: Path):
    snap = json.loads(path.read_text())
    w, h = snap["width"], snap["height"]
    spins = np.asarray(snap["lattice"], dtype=np.int64).reshape(h, w)
    types = np.asarray(snap["cell_types"], dtype=np.int64)
    return snap, spins, types


def pairs(spins: np.ndarray, offsets):
    """Spin pairs (a, b) for every unordered site pair {s, s+d} (periodic lattice)."""
    for dy, dx in offsets:
        yield spins, np.roll(spins, shift=(-dy, -dx), axis=(0, 1))


def bond_counts(spins, types):
    """Mismatched Moore bonds by unordered type pair."""
    counts = {}
    for a, b in pairs(spins, AXIAL + DIAGONAL):
        mask = a != b
        ta, tb = types[a[mask]], types[b[mask]]
        lo, hi = np.minimum(ta, tb), np.maximum(ta, tb)
        for x in (MEDIUM, DARK, LIGHT):
            for y in (DARK, LIGHT):
                if x <= y:
                    # "dl", "dd", "ll", and "dM"/"lM" for contacts with the medium.
                    key = NAMES[y] + "M" if x == MEDIUM else NAMES[x] + NAMES[y]
                    counts[key] = counts.get(key, 0) + int(
                        np.count_nonzero((lo == x) & (hi == y))
                    )
    return counts


def contacts(spins, offsets=AXIAL):
    """Set of distinct adjacent spins for each spin. With the axial offsets (default) this
    is the CLI's ⟨n⟩ convention; with AXIAL + DIAGONAL, cells that touch only at a corner
    also count as neighbours."""
    neigh: dict[int, set[int]] = {}
    for a, b in pairs(spins, offsets):
        mask = a != b
        for x, y in zip(a[mask].tolist(), b[mask].tolist()):
            neigh.setdefault(x, set()).add(y)
            neigh.setdefault(y, set()).add(x)
    return neigh


def moments(neigh, suffix=""):
    """⟨n⟩ and central moments μ₂–μ₄ over bulk cells (cells with no medium contact)."""
    n = np.array([len(s) for c, s in neigh.items() if c != 0 and 0 not in s], dtype=float)
    if n.size == 0:
        return {"bulk_cells" + suffix: 0}
    mean = n.mean()
    return {
        "bulk_cells" + suffix: int(n.size),
        "n_mean" + suffix: float(mean),
        "mu2" + suffix: float(((n - mean) ** 2).mean()),
        "mu3" + suffix: float(((n - mean) ** 3).mean()),
        "mu4" + suffix: float(((n - mean) ** 4).mean()),
    }


def components(mask: np.ndarray) -> int:
    """Number of 4-connected components of `mask` on the periodic lattice."""
    return len(component_sizes(mask))


def component_sizes(mask: np.ndarray) -> list[int]:
    """Sizes (sites) of the 4-connected components of `mask`, largest first."""
    h, w = mask.shape
    parent = np.arange(h * w)

    def find(i):
        root = i
        while parent[root] != root:
            root = parent[root]
        while parent[i] != root:
            parent[i], i = root, parent[i]
        return root

    idx = np.arange(h * w).reshape(h, w)
    for dy, dx in AXIAL:
        other = np.roll(idx, shift=(-dy, -dx), axis=(0, 1))
        both = mask & np.roll(mask, shift=(-dy, -dx), axis=(0, 1))
        for i, j in zip(idx[both].tolist(), other[both].tolist()):
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[ri] = rj
    sizes: dict[int, int] = {}
    for i in idx[mask].tolist():
        r = find(i)
        sizes[r] = sizes.get(r, 0) + 1
    return sorted(sizes.values(), reverse=True)


def analyse(path: Path) -> dict:
    snap, spins, types = load(path)
    site_types = types[spins]
    bonds = bond_counts(spins, types)
    total = sum(bonds.values())
    neigh = contacts(spins)
    cells = [c for c in np.unique(spins).tolist() if c != 0]
    isolated = [c for c in cells if neigh.get(c, set()) <= {0}]
    touching_medium = [c for c in cells if 0 in neigh.get(c, set())]
    medium = component_sizes(site_types == MEDIUM)
    row = {
        "file": path.name,
        "mcs": snap["mcs"],
        "bonds_total": total,
        **{f"bonds_{k}": v for k, v in bonds.items()},
        **{f"bfrac_{k}": (v / total if total else 0.0) for k, v in bonds.items()},
        **moments(neigh),
        **moments(contacts(spins, AXIAL + DIAGONAL), "_moore"),
        "cells": len(cells),
        "dark_cells": int(sum(types[c] == DARK for c in cells)),
        "light_cells": int(sum(types[c] == LIGHT for c in cells)),
        "isolated_dark": int(sum(types[c] == DARK for c in isolated)),
        "isolated_light": int(sum(types[c] == LIGHT for c in isolated)),
        "dark_at_medium": int(sum(types[c] == DARK for c in touching_medium)),
        "light_at_medium": int(sum(types[c] == LIGHT for c in touching_medium)),
        "dark_clusters": components(site_types == DARK),
        "light_clusters": components(site_types == LIGHT),
        "aggregate_pieces": components(site_types != MEDIUM),
        "medium_pieces": len(medium),
        # Medium enclosed by the aggregate: every piece but the largest (the exterior).
        "cavity_sites": sum(medium[1:]),
    }
    return row


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--raw", action="store_true", help="use raw instead of annealed snapshots")
    ap.add_argument("--json", action="store_true", help="print JSON instead of a table")
    args = ap.parse_args(argv)
    kind = "raw" if args.raw else "annealed"
    out = {}
    for run in args.runs:
        files = sorted((run / "snapshots").glob(f"t*_{kind}.json"))
        out[str(run)] = [analyse(f) for f in files]
    if args.json:
        json.dump(out, sys.stdout, indent=1)
        print()
        return 0
    cols = [
        "mcs", "bonds_total", "bfrac_dd", "bfrac_ll", "bfrac_dl", "bfrac_dM", "bfrac_lM",
        "n_mean", "mu2", "mu3", "mu4", "n_mean_moore", "mu2_moore", "mu4_moore", "cells", "dark_clusters", "light_clusters",
        "dark_at_medium", "isolated_light", "isolated_dark", "aggregate_pieces", "medium_pieces", "cavity_sites",
    ]
    for run, rows in out.items():
        print(f"## {run}")
        print("\t".join(cols))
        for r in rows:
            print("\t".join(
                f"{r.get(c, ''):.3f}" if isinstance(r.get(c), float) else str(r.get(c, ""))
                for c in cols
            ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
