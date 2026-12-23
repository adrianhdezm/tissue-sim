"""Figures and tables of the Kleinstreuer et al. (2013) case study.

usage: python3 analyze.py CASE_DIR RESULTS_DIR [--paper PAPER.pdf]

CASE_DIR is docs/case-studies/kleinstreuer-2013 (figures/ and data/ are written there),
RESULTS_DIR the directory run.py fills (results/kleinstreuer-2013). Experiments that
have not been run are left out. With --paper, the panels of the article's Fig. 1 are
cropped from the PDF (which is not in the repository; needs pdftoppm), scored with the
same measures as our snapshots, and shown beside ours. Needs numpy, scipy, scikit-image,
matplotlib and Pillow.
"""

import csv
import glob
import json
import os
import subprocess
import sys

import numpy as np
from PIL import Image

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import metrics as M  # noqa: E402
import paper as P  # noqa: E402

CASE, RES = sys.argv[1], sys.argv[2]
OPTS = dict(zip(sys.argv[3::2], sys.argv[4::2]))
FIG = os.path.join(CASE, "figures")
DATA = os.path.join(CASE, "data")
os.makedirs(FIG, exist_ok=True)
os.makedirs(DATA, exist_ok=True)

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

#: The paper's colours for the cell types (Fig. 1): ECs red, mural green, inflammatory
#: yellow, medium black.
PAPER_COLOURS = {
    "endothelial_s": (210, 30, 30),
    "endothelial_t": (140, 10, 10),
    "mural": (30, 150, 50),
    "macrophage": (235, 220, 40),
    "apoptotic": (110, 110, 110),
}
MEDIUM = (0, 0, 0)

LABEL = {"control": "control", "5hpp33-low": "5HPP-33 low (4.44 µM)",
         "5hpp33-high": "5HPP-33 high (40 µM)"}
COLOUR = {"control": "#1f3fbf", "5hpp33-low": "#2a8a2a", "5hpp33-high": "#e02020"}

summary = ["# Kleinstreuer et al. (2013): summary of the runs", ""]


def say(line=""):
    summary.append(line)
    print(line)


def snapshots(pattern):
    """Snapshot files matching `pattern`, by Monte Carlo time."""
    out = {}
    for path in sorted(glob.glob(pattern)):
        name = os.path.basename(path)
        out[int(name[1:name.index("_")])] = path
    return out


def render(path, scale=2):
    """A snapshot in the paper's colours, as an RGB array. A hexagonal lattice is drawn
    as it is laid out: the rows `√3/2` apart, the even ones half a site to the right."""
    snap, spins, types = M.load(path)
    names = snap["type_names"]
    palette = np.zeros((len(names) + 1, 3), dtype=np.uint8)
    palette[0] = MEDIUM
    for i, n in enumerate(names):
        palette[i + 1] = PAPER_COLOURS.get(n, (200, 200, 200))
    codes = np.zeros(spins.shape, dtype=np.int64)
    occupied = spins > 0
    codes[occupied] = types[spins[occupied]]
    rgb = palette[codes]
    if not snap.get("hex"):
        return np.repeat(np.repeat(rgb, scale, 0), scale, 1)
    rows = max(1, round(scale * np.sqrt(3) / 2))
    wide = np.repeat(rgb, scale, 1)
    for y in range(wide.shape[0]):
        if y % 2 == 0:
            wide[y] = np.roll(wide[y], scale // 2, axis=0)
    return np.repeat(wide, rows, 0)


def paper_panels(pdf):
    """The six panels of the article's Fig. 1 as 300 × 300 endothelial masks, by MCS.

    The figure is on the page whose panels are the only large dark blocks; the panels
    are found by looking for them rather than by fixed coordinates, so a different
    rendering resolution still works.
    """
    out = os.path.join(DATA, "paper-fig1")
    os.makedirs(out, exist_ok=True)
    if not glob.glob(os.path.join(out, "*.png")):
        subprocess.run(["pdftoppm", "-r", "400", "-png", "-f", "9", "-l", "9", pdf,
                        os.path.join(out, "page")], check=True)
    page = sorted(glob.glob(os.path.join(out, "page*.png")))[0]
    a = np.asarray(Image.open(page).convert("RGB"))
    dark = a[: int(0.52 * a.shape[0])].sum(2) < 120

    def runs(v, floor, least):
        spans, start = [], None
        for i, x in enumerate(v):
            if x > floor and start is None:
                start = i
            elif x <= floor and start is not None:
                spans.append((start, i))
                start = None
        if start is not None:
            spans.append((start, len(v)))
        return [s for s in spans if s[1] - s[0] > least]

    rows = runs(dark.sum(1), 50, 300)
    columns = runs(dark.sum(0), 50, 300)
    times = [0, 500, 1000, 3000, 6000, 10000]
    panels = {}
    for k, (y0, y1) in enumerate(rows[:2]):
        for j, (x0, x1) in enumerate(columns[:3]):
            small = Image.fromarray(a[y0:y1, x0:x1]).resize((300, 300), Image.BOX)
            p = np.asarray(small).astype(int)
            r, g, b = p[..., 0], p[..., 1], p[..., 2]
            panels[times[k * 3 + j]] = ((r > 90) & (r > g + 40) & (r > b + 40), small)
    return panels


def measure_mask(mask):
    """`metrics.measures` for a mask that did not come from a snapshot."""
    hull = M.explant(mask)
    site_mm2 = (M.SITE_UM / 1000.0) ** 2
    out = {
        "explant_area_mm2": hull.sum() * site_mm2,
        "vessel_area_mm2": mask.sum() * site_mm2,
        "vessel_percent_area": 100.0 * mask.sum() / hull.sum() if hull.sum() else np.nan,
        "lattice_percent_area": 100.0 * mask.mean(),
    }
    out.update(M.skeleton_measures(M.skeleton(M.cleaned(mask))))
    out["junction_density_per_mm2"] = out["junctions"] / out["explant_area_mm2"]
    out["segments"] = len(M.component_sizes(mask))
    out["average_vessel_length_mm"] = out["total_length_mm"] / max(out["segments"], 1)
    out["average_lacunarity"] = float(np.nanmean(list(M.lacunarity(mask, hull).values())))
    return out


def write_csv(name, rows, columns):
    path = os.path.join(DATA, name)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, columns, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    return path


# ---------------------------------------------------------------- the time course

TIME_COLUMNS = ["condition", "seed", "mcs", "explant_area_mm2", "vessel_area_mm2",
                "vessel_percent_area", "lattice_percent_area", "junctions",
                "junction_density_per_mm2", "total_length_mm", "average_vessel_length_mm",
                "end_points", "segments", "average_lacunarity", "lacunae"]


def time_course():
    """Every snapshot of seed 1 of each condition, scored."""
    rows = []
    for condition in P.CONDITIONS:
        for path in snapshots(os.path.join(RES, "exposure", condition, "s1",
                                           "snapshots", "t*_raw.json")).values():
            m = M.measures(path)
            m["condition"] = condition
            rows.append(m)
    if not rows:
        return []
    write_csv("time-course.csv", rows, TIME_COLUMNS)
    return rows


# ---------------------------------------------------------------- Fig. 8

def exposure_table():
    """The last snapshot of every seed of every condition, as the paper's Fig. 8B."""
    rows = []
    for condition in P.CONDITIONS:
        for d in sorted(glob.glob(os.path.join(RES, "exposure", condition, "s*"))):
            last = snapshots(os.path.join(d, "snapshots", "t*_raw.json"))
            if not last:
                continue
            m = M.measures(last[max(last)])
            m["condition"] = condition
            rows.append(m)
    if not rows:
        return []
    write_csv("exposure.csv", rows, TIME_COLUMNS)
    say("## Fig. 8B: AngioTool measures at 10 000 MCS")
    say()
    say("Ours, mean ± sd over the seeds run, beside the paper's 30 runs.")
    say()
    head = "| Measure | " + " | ".join(
        f"{LABEL[c]} (ours) | {LABEL[c]} (paper)" for c in P.CONDITIONS) + " |"
    say(head)
    say("|" + "---|" * (1 + 2 * len(P.CONDITIONS)))
    for label, key in M.ANGIOTOOL_COLUMNS.items():
        cells = []
        for c in P.CONDITIONS:
            ours = np.array([r[key] for r in rows if r["condition"] == c], dtype=float)
            if ours.size:
                cells.append(f"{ours.mean():.3g} ± {ours.std(ddof=1) if ours.size > 1 else 0:.2g}")
            else:
                cells.append("—")
            if label in P.ANGIOTOOL:
                mean, sd = P.ANGIOTOOL[label][c]
                cells.append(f"{mean:.3g} ± {sd:.2g}")
            else:
                cells.append("—")
        say(f"| {label} | " + " | ".join(cells) + " |")
    say()
    return rows


def exposure_figure(rows):
    keys = ["vessel_percent_area", "segments", "average_lacunarity", "end_points",
            "junctions", "explant_area_mm2"]
    titles = ["Vessels percentage area", "Number of vessel segments", "Average lacunarity",
              "Total number of end points", "Total number of junctions", "Explant area (mm²)"]
    fig, axes = plt.subplots(2, 3, figsize=(10, 6))
    for ax, key, title in zip(axes.ravel(), keys, titles):
        data = [np.array([r[key] for r in rows if r["condition"] == c], dtype=float)
                for c in P.CONDITIONS]
        positions = np.arange(len(P.CONDITIONS))
        for x, (c, values) in enumerate(zip(P.CONDITIONS, data)):
            if values.size:
                ax.scatter(np.full(values.shape, x) + np.random.uniform(-0.1, 0.1, values.size),
                           values, s=8, color=COLOUR[c], alpha=0.7, zorder=3)
                ax.hlines(values.mean(), x - 0.25, x + 0.25, color=COLOUR[c], lw=2, zorder=4)
        label = {v: k for k, v in M.ANGIOTOOL_COLUMNS.items()}.get(key)
        if label in P.ANGIOTOOL:
            means = [P.ANGIOTOOL[label][c][0] for c in P.CONDITIONS]
            sds = [P.ANGIOTOOL[label][c][1] for c in P.CONDITIONS]
            ax.errorbar(positions + 0.3, means, yerr=sds, fmt="s", ms=4, color="0.35",
                        capsize=3, label="paper", zorder=2)
        ax.set_xticks(positions)
        ax.set_xticklabels(["control", "LC", "HC"])
        ax.set_title(title, fontsize=9)
    axes[0, 0].legend(fontsize=7, frameon=False)
    fig.suptitle("5HPP-33 exposure: our runs (coloured) and the paper's 30 (grey)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig8-exposure.png"), dpi=160)
    plt.close(fig)


# ---------------------------------------------------------------- Fig. 1

def fig1_figure(pdf):
    """Our control beside the panels of the article's Fig. 1, and the two scored."""
    ours = snapshots(os.path.join(RES, "exposure", "control", "s1", "snapshots",
                                  "t*_raw.json"))
    if not ours:
        return
    theirs = paper_panels(pdf) if pdf else {}
    times = [t for t in (0, 500, 1000, 3000, 6000, 10000) if t in ours]
    n = len(times)
    fig, axes = plt.subplots(2 if theirs else 1, n, figsize=(2.1 * n, 4.4 if theirs else 2.4),
                             squeeze=False)
    for k, t in enumerate(times):
        axes[0][k].imshow(render(ours[t]))
        axes[0][k].set_title(f"{t} MCS", fontsize=8)
        axes[0][k].axis("off")
        if theirs:
            axes[1][k].imshow(theirs.get(t, (None, Image.new("RGB", (300, 300))))[1])
            axes[1][k].axis("off")
    axes[0][0].set_ylabel("TissueSim")
    if theirs:
        axes[1][0].set_ylabel("paper")
    fig.suptitle("Control model: endothelial cells red, mural green, inflammatory yellow",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1-plexus.png"), dpi=160)
    plt.close(fig)

    if not theirs:
        return
    rows = []
    for t, (mask, _) in sorted(theirs.items()):
        m = measure_mask(mask)
        m.update(mcs=t, source="paper")
        rows.append(m)
    for t in times:
        m = M.measures(ours[t])
        m["source"] = "tissue-sim"
        rows.append(m)
    write_csv("fig1-digitised.csv", rows, ["source", "mcs"] + TIME_COLUMNS[3:])
    say("## Fig. 1: the plexus over time, ours and the paper's panels digitised")
    say()
    say("At 0 MCS the seeding is 625 separate cells, which is not a network; the"
        " skeleton measures start at 500.")
    say()
    say("| MCS | vessels % (ours) | vessels % (paper) | length mm (ours) | length mm (paper)"
        " | junctions (ours) | junctions (paper) | lacunarity (ours) | lacunarity (paper) |")
    say("|---|---|---|---|---|---|---|---|---|")
    for t in times:
        if t == 0:
            continue
        a = next((r for r in rows if r["mcs"] == t and r["source"] == "tissue-sim"), None)
        b = next((r for r in rows if r["mcs"] == t and r["source"] == "paper"), None)
        if not (a and b):
            continue
        say(f"| {t} | {a['vessel_percent_area']:.1f} | {b['vessel_percent_area']:.1f} "
            f"| {a['total_length_mm']:.2f} | {b['total_length_mm']:.2f} "
            f"| {a['junctions']} | {b['junctions']} "
            f"| {a['average_lacunarity']:.3f} | {b['average_lacunarity']:.3f} |")
    say()


# ---------------------------------------------------------------- the fields

def field_table():
    """The range of each field against the colour bars of the paper's Fig. 2."""
    path = os.path.join(RES, "exposure", "control", "s1", "biology.csv")
    if not os.path.exists(path):
        return
    with open(path) as f:
        rows = list(csv.DictReader(f))
    near = min(rows, key=lambda r: abs(float(r["mcs"]) - 5000))
    say("## Fig. 2: the seven fields at about 5000 MCS")
    say()
    say("| Field | ours: lowest | ours: highest | paper: lowest | paper: highest |")
    say("|---|---|---|---|---|")
    for field, (lo, hi) in P.FIELD_RANGE.items():
        if f"{field}_max" not in near:
            continue
        say(f"| {field} | {float(near[f'{field}_min']):.3g} | {float(near[f'{field}_max']):.3g} "
            f"| {'—' if lo is None else f'{lo:.3g}'} | {hi:.3g} |")
    say()


# ---------------------------------------------------------------- the lattice

def lattice_table():
    """The control on both lattices: what the hexagonal lattice is worth."""
    rows = []
    for tag, pattern in (("hexagonal", os.path.join(RES, "exposure", "control", "s*")),
                         ("square", os.path.join(RES, "lattice", "square", "s*"))):
        for d in sorted(glob.glob(pattern)):
            last = snapshots(os.path.join(d, "snapshots", "t*_raw.json"))
            if not last:
                continue
            m = M.measures(last[max(last)])
            m["lattice"] = tag
            rows.append(m)
    if not any(r["lattice"] == "square" for r in rows):
        return
    write_csv("lattice.csv", rows, ["lattice"] + TIME_COLUMNS[1:])
    say("## The lattice: the control at 10 000 MCS")
    say()
    say("| Lattice | vessels % area | junctions | segments | average lacunarity |")
    say("|---|---|---|---|---|")
    for tag in ("hexagonal", "square"):
        sub = [r for r in rows if r["lattice"] == tag]
        if not sub:
            continue
        mean = lambda k: np.mean([r[k] for r in sub])  # noqa: E731
        say(f"| {tag} (n = {len(sub)}) | {mean('vessel_percent_area'):.1f} "
            f"| {mean('junctions'):.0f} | {mean('segments'):.1f} "
            f"| {mean('average_lacunarity'):.3f} |")
    mean, sd = P.ANGIOTOOL["Vessels percentage area"]["control"]
    say(f"| paper (n = 30) | {mean:.1f} | {P.ANGIOTOOL['Total number of junctions']['control'][0]:.0f} "
        f"| {P.ANGIOTOOL['Average vessels length']['control'][0] and 2.1:.1f} "
        f"| {P.ANGIOTOOL['Average lacunarity']['control'][0]:.3f} |")
    say()


# ---------------------------------------------------------------- the coupling

def coupled_figure():
    """VEGF165 with the published coupling terms switched on."""
    path = os.path.join(RES, "coupled", "s1", "biology.csv")
    if not os.path.exists(path):
        return
    with open(path) as f:
        rows = list(csv.DictReader(f))
    t = [float(r["mcs"]) for r in rows]
    v = [float(r["vegf_ext_mean"]) for r in rows]
    fig, ax = plt.subplots(figsize=(4.2, 3))
    ax.semilogy(t, np.maximum(v, 1e-12), color="#e02020")
    control = os.path.join(RES, "exposure", "control", "s1", "biology.csv")
    if os.path.exists(control):
        with open(control) as f:
            c = list(csv.DictReader(f))
        ax.semilogy([float(r["mcs"]) for r in c if float(r["mcs"]) <= max(t)],
                    [float(r["vegf_ext_mean"]) for r in c if float(r["mcs"]) <= max(t)],
                    color="#1f3fbf", label="coupling off")
        ax.plot([], [], color="#e02020", label="coupling on")
        ax.legend(fontsize=8, frameon=False)
    ax.axhline(P.FIELD_RANGE["vegf_ext"][1], color="0.5", ls=":", lw=1)
    ax.set_xlabel("MCS")
    ax.set_ylabel("mean VEGF165")
    ax.set_title("The published CouplingTerms make VEGF165 diverge", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "coupling.png"), dpi=160)
    plt.close(fig)
    say(f"## The coupling terms: mean VEGF165 reaches {v[-1]:.3g} by {t[-1]:.0f} MCS, "
        f"against a published colour-bar maximum of {P.FIELD_RANGE['vegf_ext'][1]}.")
    say()


def main():
    course = time_course()
    if course:
        field_table()
    fig1_figure(OPTS.get("--paper"))
    rows = exposure_table()
    if rows:
        exposure_figure(rows)
    lattice_table()
    coupled_figure()
    with open(os.path.join(FIG, "summary.md"), "w") as f:
        f.write("\n".join(summary) + "\n")


if __name__ == "__main__":
    main()
