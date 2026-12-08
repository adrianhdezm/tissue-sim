#!/usr/bin/env python3
"""Vessel-wall statistics of a CompuCell3D PIF dump (.piff) or a TissueSim snapshot
(.tsnap): for vascular and inactive neovascular cells, the median volume, surface
(faces to any other cell or the medium) and faces shared with other vascular or
inactive neovascular cells, and the share of cells under Code S1's contact limits
(50 and 70 faces). Periodic lattice of side N (the snapshot's, or the argument).

    python3 wall_stats.py FILE.piff N
    python3 wall_stats.py FILE.tsnap

Needs numpy.
"""

import json
import sys

import numpy as np

CODES = {"Medium": 0, "Normal": 1, "Hypoxic": 2, "Necrotic": 3, "ActiveNeovascular": 4, "Vascular": 5, "InactiveNeovascular": 6}


def read_piff(path, n):
    ids = np.zeros((n, n, n), dtype=np.int64)
    types = {0: 0}
    for line in open(path):
        p = line.split()
        if len(p) < 8 or not p[0].isdigit():
            continue
        cid = int(p[0]) + 1
        types[cid] = CODES[p[1]]
        x0, x1, y0, y1, z0, z1 = map(int, p[2:8])
        ids[x0 : x1 + 1, y0 : y1 + 1, z0 : z1 + 1] = cid
    codes = np.zeros(max(types) + 1, dtype=np.int64)
    for c, t in types.items():
        codes[c] = t
    return ids, codes, (5, 6)


def read_tsnap(path):
    data = open(path, "rb").read()
    me = data.index(b"\n") + 1
    he = data.index(b"\n", me)
    h = json.loads(data[me:he])
    w, hh, d = h["width"], h["height"], h.get("depth", 1)
    ids = np.frombuffer(data[he + 1 :], dtype="<u4").reshape(d, hh, w).astype(np.int64)
    names = ["medium"] + h["type_names"]
    return ids, np.array(h["cell_types"]), (names.index("vascular"), names.index("inactive_neovascular"))


def main():
    path = sys.argv[1]
    if path.endswith(".tsnap"):
        ids, codes, endo = read_tsnap(path)
    else:
        ids, codes, endo = read_piff(path, int(sys.argv[2]))
    m = len(codes)
    is_endo = np.isin(codes, endo)
    surface = np.zeros(m)
    shared = np.zeros(m)
    for axis in range(3):
        nb = np.roll(ids, -1, axis=axis)
        diff = ids != nb
        a, b = ids[diff], nb[diff]
        surface += np.bincount(a, minlength=m) + np.bincount(b, minlength=m)
        shared += np.bincount(a[is_endo[b]], minlength=m) + np.bincount(b[is_endo[a]], minlength=m)
    volume = np.bincount(ids.ravel(), minlength=m)
    cells = np.nonzero(is_endo & (volume > 0))[0]
    cells = cells[cells > 0]
    print(
        f"{path}: {len(cells)} endothelial cells; median volume {np.median(volume[cells]):.0f}, "
        f"surface {np.median(surface[cells]):.0f}, shared faces {np.median(shared[cells]):.0f}; "
        f"under 50: {np.mean(shared[cells] < 50):.0%}, under 70: {np.mean(shared[cells] < 70):.0%}"
    )


if __name__ == "__main__":
    main()
