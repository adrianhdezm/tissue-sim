"""AngioTool's measures of a vascular plexus, computed from a snapshot.

The paper scores its runs with AngioTool v0.5a (Zudaire et al. 2011, PLoS ONE 6,
e27385), which segments the vessels out of an image, thins them to a skeleton and
reports: the explant area, the area the vessels cover and what percentage of the explant
that is, the number of junctions and their density, the skeleton's total and average
length, the number of end points, and the average lacunarity. Its table for 30 runs of
each exposure is Supplement S1–S4; `paper.py` holds it.

The same measures are computed here from the lattice rather than from a rendering, so a
run is scored exactly: a site belongs to a vessel when an endothelial cell holds it. Two
conventions follow AngioTool and matter when comparing:

* every measure is taken **inside the explant**, the filled outline of the vessel mask,
  not over the whole lattice — most of a 300 × 300 lattice is empty medium, and counting
  it would swamp the lacunarity;
* lacunarity is reported as AngioTool reports it, `⟨S²⟩/⟨S⟩² − 1` averaged over box
  sizes, which is 0 for a mask with no gaps at any scale.

Connected components are found with a union–find over wrapped bonds and the skeleton is
taken on a wrap-padded copy, so a cord that crosses a periodic edge stays one cord.
"""

import json
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_closing, binary_fill_holes, label
from skimage.morphology import convex_hull_image, disk, opening, skeletonize

#: The site size of the paper's lattice, in micrometres (Methods, "Model geometry").
SITE_UM = 3.0

#: Cell types that make up a vessel wall.
VESSEL_TYPES = ("endothelial_s", "endothelial_t")

#: Radius (sites) of the opening that stands for AngioTool's vessel-diameter filtering,
#: which smooths the segmentation before it is thinned. One cell radius: a cord thinner
#: than a cell is not a vessel. [I] — the paper does not record AngioTool's settings.
VESSEL_RADIUS = 2

#: Specks and holes smaller than one cell (the model's target area) are not features.
MIN_FEATURE_SITES = 30

#: Radius (sites) of the closing that bridges the lacunae before the explant outline is
#: taken. About two cell diameters, so that the lacunae of a plexus are inside it.
CLOSING_RADIUS = 12

AXIAL = ((0, 1), (1, 0))
MOORE = ((0, 1), (1, 0), (1, 1), (1, -1))


def load(path):
    """(snapshot, spins, types) of a snapshot file; `spins` is (height, width)."""
    snap = json.loads(Path(path).read_text())
    spins = np.asarray(snap["lattice"], dtype=np.int64).reshape(snap["height"], snap["width"])
    types = np.asarray(snap["cell_types"], dtype=np.int64)
    return snap, spins, types


def type_mask(snap, spins, types, names):
    """Sites held by a cell of one of `names`."""
    # `cell_types` numbers the types from 1; 0 is the medium.
    wanted = {snap["type_names"].index(n) + 1 for n in names if n in snap["type_names"]}
    out = np.zeros(spins.shape, dtype=bool)
    if not wanted:
        return out
    occupied = spins > 0
    t = np.zeros(spins.shape, dtype=np.int64)
    t[occupied] = types[spins[occupied]]
    for w in wanted:
        out |= occupied & (t == w)
    return out


def component_sizes(mask, offsets=AXIAL):
    """Sizes of the connected components of `mask` on the periodic lattice, largest
    first."""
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
    for dy, dx in offsets:
        other = np.roll(idx, shift=(-dy, -dx), axis=(0, 1))
        both = mask & np.roll(mask, shift=(-dy, -dx), axis=(0, 1))
        for i, j in zip(idx[both].tolist(), other[both].tolist()):
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[ri] = rj
    sizes = {}
    for i in idx[mask].tolist():
        r = find(i)
        sizes[r] = sizes.get(r, 0) + 1
    return sorted(sizes.values(), reverse=True)


def explant(mask):
    """The outline AngioTool measures inside: the vessel mask closed over its lacunae,
    its holes filled, and the convex hull of what is left. An empty mask has an empty
    explant."""
    if not mask.any():
        return np.zeros_like(mask)
    closed = binary_fill_holes(binary_closing(mask, disk(CLOSING_RADIUS)))
    return convex_hull_image(closed)


def drop_small(mask, least=MIN_FEATURE_SITES, margin=64):
    """`mask` with every connected component smaller than `least` sites removed. The
    lattice is wrap-padded first, so a component that crosses an edge is weighed whole as
    long as it is smaller than `margin`, which is all that is removed."""
    padded = np.pad(mask, margin, mode="wrap")
    labels, found = label(padded, structure=np.ones((3, 3)))
    if not found:
        return mask.copy()
    keep = np.bincount(labels.ravel()) >= least
    keep[0] = False
    return keep[labels][margin:-margin, margin:-margin]


def cleaned(mask, radius=VESSEL_RADIUS, least=MIN_FEATURE_SITES):
    """`mask` as AngioTool's segmentation would hand it to the thinning: opened at the
    vessel radius, then with the specks and the pinholes left behind taken out. Without
    this the thinning of a lattice mask sprouts a spur at every rough edge, and the
    junctions and end points come out several times the paper's."""
    padded = np.pad(mask, radius + 1, mode="wrap")
    opened = opening(padded, disk(radius))[radius + 1:-radius - 1, radius + 1:-radius - 1]
    return drop_small(~drop_small(~opened, least), least)


def skeleton(mask, margin=32):
    """The medial axis of `mask`, one site wide, on the periodic lattice. The mask is
    wrap-padded by `margin` so that the thinning sees the whole neighbourhood of a cord
    that crosses an edge, then the padding is dropped."""
    padded = np.pad(mask, margin, mode="wrap")
    thin = skeletonize(padded)
    return thin[margin:-margin, margin:-margin]


def _neighbour_count(skel):
    """For each skeleton site, how many of its eight neighbours are skeleton too."""
    n = np.zeros(skel.shape, dtype=np.int64)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy or dx:
                n += np.roll(skel, shift=(dy, dx), axis=(0, 1)).astype(np.int64)
    return n * skel


def skeleton_measures(skel):
    """Length, junctions, end points and branches of a one-site-wide skeleton.

    A junction is a cluster of adjacent sites with three or more skeleton neighbours,
    counted once (AngioTool merges the sites of one branch point the same way). A branch
    is a run of skeleton left when the junction sites are removed.

    Pass the skeleton of a `cleaned` mask to count the way AngioTool does; the skeleton
    of a raw lattice mask sprouts a spur at every rough edge.
    """
    n = _neighbour_count(skel)
    junction_sites = skel & (n >= 3)
    end_sites = skel & (n == 1)
    branches = skel & ~junction_sites
    return {
        "skeleton_sites": int(skel.sum()),
        "total_length_mm": float(skel.sum()) * SITE_UM / 1000.0,
        "junctions": len(component_sizes(junction_sites, MOORE)),
        "end_points": int(end_sites.sum()),
        "branches": len(component_sizes(branches, MOORE)),
    }


def lacunarity(mask, region=None, sizes=None):
    """Gliding-box lacunarity `⟨S²⟩/⟨S⟩² − 1` of the box masses `S` for each box size in
    `sizes`, over the boxes whose centre lies in `region` (Allain & Cloitre 1991, as
    AngioTool reports it: 0 is a mask with no gaps at that scale)."""
    if sizes is None:
        sizes = (2, 4, 8, 16, 24, 32, 48, 64)
    a = mask.astype(np.float64)
    h, w = a.shape
    # Summed-area table of the lattice tiled twice, so that a box may wrap.
    cum = np.pad(np.tile(a, (2, 2)).cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    inside = np.ones(a.shape, dtype=bool) if region is None else region
    out = {}
    for r in sizes:
        if r > min(h, w):
            continue
        s = (cum[r:r + h, r:r + w] - cum[:h, r:r + w] - cum[r:r + h, :w] + cum[:h, :w])
        s = s[inside]
        mean = s.mean() if s.size else 0.0
        out[r] = float((s ** 2).mean() / mean ** 2 - 1.0) if mean > 0 else float("nan")
    return out


def measures(path, types=VESSEL_TYPES):
    """Every measure of one snapshot, in AngioTool's units: areas in mm², lengths in mm,
    junction density per mm², lacunarity as `⟨S²⟩/⟨S⟩² − 1`."""
    snap, spins, types_of = load(path)
    vessel = type_mask(snap, spins, types_of, types)
    hull = explant(vessel)
    site_mm2 = (SITE_UM / 1000.0) ** 2
    explant_sites = int(hull.sum())
    explant_mm2 = explant_sites * site_mm2
    lac = lacunarity(vessel, hull)
    out = {
        "mcs": snap["mcs"],
        "seed": snap["seed"],
        "explant_sites": explant_sites,
        "explant_area_mm2": explant_mm2,
        "vessel_sites": int(vessel.sum()),
        "vessel_area_mm2": int(vessel.sum()) * site_mm2,
        "vessel_percent_area": 100.0 * float(vessel.sum()) / explant_sites if explant_sites else float("nan"),
        "lattice_percent_area": 100.0 * float(vessel.sum()) / vessel.size,
    }
    out.update(skeleton_measures(skeleton(cleaned(vessel))))
    # The same measures without the smoothing, to show what it is worth.
    for key, value in skeleton_measures(skeleton(vessel)).items():
        out[f"{key}_unsmoothed"] = value
    out["junction_density_per_mm2"] = out["junctions"] / explant_mm2 if explant_mm2 else float("nan")
    # The network's own connectivity: AngioTool's "vessel segments", one for a fully
    # joined plexus, which is what the paper reports for the control and the low
    # concentration; its average vessel length is the total divided by that.
    out["segments"] = len(component_sizes(vessel))
    out["average_vessel_length_mm"] = (
        out["total_length_mm"] / out["segments"] if out["segments"] else float("nan")
    )
    out["average_lacunarity"] = float(np.nanmean(list(lac.values())))
    for r, v in lac.items():
        out[f"lacunarity_{r}"] = v
    # Lacunae: the holes the network encloses, which Fig. 3 counts by eye.
    holes = component_sizes(~vessel & hull)
    out["lacunae"] = len(holes)
    out["largest_lacuna_sites"] = holes[0] if holes else 0
    return out


#: The columns of the paper's AngioTool table, and the measure here that answers each.
ANGIOTOOL_COLUMNS = {
    "Explant area": "explant_area_mm2",
    "Vessels area": "vessel_area_mm2",
    "Vessels percentage area": "vessel_percent_area",
    "Total number of junctions": "junctions",
    "Junctions density": "junction_density_per_mm2",
    "Total vessels length": "total_length_mm",
    "Average vessels length": "average_vessel_length_mm",
    "Total number of end points": "end_points",
    "Number of vessel segments": "segments",
    "Average lacunarity": "average_lacunarity",
}
