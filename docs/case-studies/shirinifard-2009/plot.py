#!/usr/bin/env python3
"""Figures and summary numbers of the Shirinifard et al. (2009) case study.

Reads the run directories written by `examples/shirinifard_2009.rs` (observables.csv
and t*.tsnap) and writes, into OUT_DIR:

* cells.png       — live, normal, hypoxic, necrotic and active neovascular tumour cells
                    against time, with the paper's Fig. 3A and 3D read by eye;
* shape.png       — the tumour's principal extents and the normal-cell distance to
                    the vessels against time;
* slices_<run>.png — slices through the tumour's centre on days 10, 15, 20, 25, 30,
                    40, 50, 60 and 75 (those the run has), coloured as in the
                    paper's movies;
* summary.md      — onset days, sizes and layer thickness per run.

    python3 plot.py OUT_DIR LABEL=RUN_DIR [LABEL=RUN_DIR ...]

Needs numpy and matplotlib.
"""

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402

# Colours of the paper's movies: green normal, yellow hypoxic, blue necrotic, red
# vascular, purple neovascular; the medium white.
TYPE_COLOURS = {
    "medium": "#ffffff",
    "normal": "#2ca02c",
    "hypoxic": "#f2c300",
    "necrotic": "#1f4fbf",
    "active_neovascular": "#9b30d9",
    "vascular": "#d62728",
    "inactive_neovascular": "#c77dd9",
}


def read_rows(run):
    with open(Path(run) / "observables.csv") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def read_snapshot(path):
    data = Path(path).read_bytes()
    magic_end = data.index(b"\n") + 1  # the magic line
    header_end = data.index(b"\n", magic_end)
    header = json.loads(data[magic_end:header_end])
    w, h, d = header["width"], header["height"], header.get("depth", 1)
    ids = np.frombuffer(data[header_end + 1 :], dtype="<u4").reshape(d, h, w)
    codes = np.array(header["cell_types"], dtype=np.uint8)
    names = ["medium"] + header.get("type_names", ["dark", "light"])
    return codes[ids], names, header["mcs"]


def first_day(r, column):
    hit = np.nonzero(r.get(column, np.zeros_like(r["day"])) > 0)[0]
    return r["day"][hit[0]] if len(hit) else None


def at_day(r, column, day):
    k = np.argmin(np.abs(r["day"] - day))
    return r[column][k] if abs(r["day"][k] - day) < 0.5 else None


def fmt(x, digits=0):
    return "—" if x is None else f"{x:.{digits}f}"


# Read from the paper's Fig. 3 (A: live tumour cells; D: neovascular cells), by eye, so
# about ±10 %: (day, cells).
PAPER = {
    "live_tumour_cells": {
        "paper, angiogenesis": [(10, 900), (14, 900), (18, 1100), (25, 1200), (40, 2300), (60, 4200), (75, 8000)],
        "paper, none": [(10, 850), (25, 950), (40, 1900), (50, 2600), (75, 3000)],
    },
    "cells_active_neovascular": {
        "paper, angiogenesis": [(18, 20), (25, 30), (30, 40), (40, 100), (60, 320), (75, 600)],
    },
}


def styles(labels):
    """One colour per run group (the label before "-seed"), one line style per seed."""
    groups = list(dict.fromkeys(label.split("-seed")[0] for label in labels))
    colours = {g: plt.get_cmap("tab10")(k % 10) for k, g in enumerate(groups)}
    dashes = {"1": "-", "2": "--", "3": ":"}
    return {
        label: {"color": colours[label.split("-seed")[0]], "ls": dashes.get(label.rpartition("-seed")[2], "-")}
        for label in labels
    }


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    runs = [a.split("=", 1) for a in sys.argv[2:]]
    data = {label: read_rows(run) for label, run in runs}
    style = styles(list(data))

    # --- cells against time (Fig. 3)
    panels = [
        ("live_tumour_cells", "Live tumour cells (normal + hypoxic)"),
        ("cells_normal", "Normal cells"),
        ("cells_hypoxic", "Hypoxic cells"),
        ("cells_necrotic", "Necrotic cells"),
        ("cells_active_neovascular", "Active neovascular cells"),
        ("tumour_sites", "Tumour volume (sites of 125 µm³)"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7), sharex=True)
    for ax, (column, title) in zip(axes.flat, panels):
        for label, r in data.items():
            if column in r:
                ax.plot(r["day"], r[column], label=label, lw=1.2, **style[label])
        for (name, points), marker in zip(PAPER.get(column, {}).items(), ("o", "s")):
            ax.plot(*zip(*points), marker, color="black", mfc="none", ms=5, label=name)
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.3)
    for ax in axes[1]:
        ax.set_xlabel("day")
    axes[0][0].legend(fontsize=7, ncol=2)
    axes[1][1].set_yscale("symlog", linthresh=10)
    fig.tight_layout()
    fig.savefig(out / "cells.png", dpi=120)
    plt.close(fig)

    # --- shape against time
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharex=True)
    for label, r in data.items():
        colour = style[label]["color"]
        axes[0].plot(r["day"], r["extent_1_um"], label=f"{label}: longest", lw=1.2, **style[label])
        axes[0].plot(r["day"], r["extent_3_um"], color=colour, lw=0.8, alpha=0.5)
        axes[1].plot(r["day"], r["gyration_1_um"] / np.maximum(r["gyration_3_um"], 1e-9), label=label, **style[label])
        axes[2].plot(r["day"], r["normal_to_vessel_p95_um"], label=label, lw=1.2, **style[label])
    axes[0].set_title("Tumour extent along its longest axis\nand, faint, its shortest axis (µm)", fontsize=10)
    axes[1].set_title("Elongation: radius of gyration,\nlongest / shortest axis", fontsize=10)
    axes[2].set_title("Normal cells: 95th percentile of the\ndistance to the nearest vessel (µm)", fontsize=10)
    axes[0].axhline(200, color="grey", lw=0.8, ls=":")
    axes[2].axhline(75, color="grey", lw=0.8, ls=":")
    for ax in axes:
        ax.set_xlabel("day")
        ax.grid(alpha=0.3)
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "shape.png", dpi=120)
    plt.close(fig)

    # --- slices through the tumour's centre
    for label, run in runs:
        snaps = sorted(Path(run).glob("t*.tsnap"))
        shown = {10, 15, 20, 25, 30, 40, 50, 60, 75}  # days
        snaps = [s for s in snaps if int(s.stem[1:]) % 1000 == 0 and int(s.stem[1:]) // 1000 in shown]
        if not snaps:
            continue
        fig, axes = plt.subplots(len(snaps), 3, figsize=(10, 3.3 * len(snaps)), squeeze=False)
        for row, path in zip(axes, snaps):
            types, names, mcs = read_snapshot(path)
            tumour_codes = [k for k, n in enumerate(names) if n in ("normal", "hypoxic", "necrotic")]
            mask = np.isin(types, tumour_codes)
            if mask.any():
                z, y, x = (int(round(c)) for c in np.argwhere(mask).mean(axis=0))
            else:
                z, y, x = (n // 2 for n in types.shape)
            cmap = ListedColormap([TYPE_COLOURS.get(n, "#888888") for n in names])
            views = [(types[z], f"x–y at z = {z}"), (types[:, y], f"x–z at y = {y}"), (types[:, :, x], f"y–z at x = {x}")]
            for ax, (img, title) in zip(row, views):
                ax.imshow(img, cmap=cmap, vmin=-0.5, vmax=len(names) - 0.5, origin="lower", interpolation="nearest")
                ax.set_title(f"day {mcs / 1000:.0f}: {title}", fontsize=9)
                ax.set_xticks([])
                ax.set_yticks([])
        fig.suptitle(f"{label} (1 site = 5 µm; the lattice is 900 µm wide)", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 1 - 0.1 / len(snaps)))
        fig.savefig(out / f"slices_{label}.png", dpi=110)
        plt.close(fig)

    # --- summary tables
    lines = [
        "| Run | Days | Hypoxia from day | Necrosis from day | First active neovascular cell, day | First rupture, day |",
        "|---|---|---|---|---|---|",
    ]
    for label, r in data.items():
        lines.append(
            f"| {label} | {r['day'][-1]:.1f} | {fmt(first_day(r, 'cells_hypoxic'), 1)} | "
            f"{fmt(first_day(r, 'cells_necrotic'), 1)} | {fmt(first_day(r, 'cells_active_neovascular'), 1)} | "
            f"{fmt(first_day(r, 'ruptured_links'), 1)} |"
        )
    days = (5, 10, 15, 20, 25, 30, 40, 45, 60, 75)
    tables = [
        ("live_tumour_cells", "Live tumour cells", 0),
        ("cells_active_neovascular", "Active neovascular cells", 0),
        ("extent_1_um", "Tumour extent along its longest axis (µm)", 0),
        ("extent_3_um", "Tumour extent along its shortest axis (µm)", 0),
        ("normal_to_vessel_p95_um", "Normal cells: 95th percentile of the distance to the nearest vessel (µm)", 0),
        ("oxygen_mean_medium", "Host tissue's mean pO2 (mmHg)", 1),
    ]
    for column, title, digits in tables:
        lines += ["", f"**{title}**", "", "| Run | " + " | ".join(f"day {d}" for d in days) + " |",
                  "|---|" + "---|" * len(days)]
        for label, r in data.items():
            cells = " | ".join(fmt(at_day(r, column, d), digits) if column in r else "—" for d in days)
            lines.append(f"| {label} | {cells} |")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
