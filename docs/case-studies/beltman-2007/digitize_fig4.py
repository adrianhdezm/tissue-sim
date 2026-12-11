#!/usr/bin/env python3
"""Trace the curves of Fig. 4a, b of Beltman et al. (2007) into data/paper_fig4ab.csv.

    python3 digitize_fig4.py PAPER.pdf [OUT.csv]

Renders page 6 of the paper (p. 311 of the journal) at 400 dpi with pdftoppm, finds
the red (1-h window) and blue (10-h window) pixels inside each of the four panels, and
reads the curves from the horizontal segments of the lines: in each pixel column the
lowest segment is the solid curve (normal retraction) and a segment clearly above it is
the dashed curve (slow retraction), kept only where a few nearby columns agree. Both
curves are made non-increasing. The panel frames below were measured on that
rendering: x from 0 to 60 or 600 min, y from 0 to 100 %.

The curves are accurate to about 1 % and 0.1 min (60-min panels) or 1 min (600-min
panels); the steep first minutes of the dashed curves, where the line is nearly
vertical, are not traced (the CSV goes straight from 100 % at 0 min to the first
traced point). Needs numpy, Pillow and pdftoppm (poppler).
"""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

# (panel, gamma): x of t = 0, x of t = t_max, y of 100 %, y of 0 %, t_max (min)
PANELS = {
    ("a", "-500"): (571.5, 1558.5, 506, 1167.5, 60),
    ("a", "-600"): (1770.5, 2758.5, 506, 1167.5, 60),
    ("b", "-500"): (570.5, 1558, 1421.5, 2067.5, 600),
    ("b", "-600"): (1773.5, 2758.5, 1421.5, 2067.5, 600),
}


def segments(ys):
    """Runs of consecutive pixel rows: (first, last)."""
    out, start, prev = [], None, None
    for y in ys:
        if start is None:
            start = y
        elif y > prev + 1:
            out.append((start, prev))
            start = y
        prev = y
    if start is not None:
        out.append((start, prev))
    return out


def trace(mask, x0, x1, yt, yb, tmax):
    """The solid and dashed curves of one colour in one panel: lists of (t, percent)."""
    cols = []
    for x in range(int(x0) + 5, int(x1) - 4):
        ys = np.where(mask[int(yt) + 4:int(yb) - 3, x])[0] + int(yt) + 4
        # horizontal segments only: a vertical run is a step of the curve, read from
        # the horizontal segment that follows it
        vals = sorted((100 * (yb - (a + b) / 2) / (yb - yt) for a, b in segments(ys) if b - a <= 12),
                      reverse=True)
        cols.append((tmax * (x - x0) / (x1 - x0), vals))
    solid, s = [], 100.0
    for t, vals in cols:
        if vals:
            s = min(s, vals[-1])
        solid.append((t, s))
    cand = [(i, vals[0]) for i, (t, vals) in enumerate(cols) if vals and vals[0] > solid[i][1] + 3]
    dashed, d, j = [], 100.0, 0
    for i, (t, _) in enumerate(cols):
        while j < len(cand) and cand[j][0] <= i:
            k, val = cand[j]
            near = sum(1 for kk, vv in cand if abs(vv - val) < 0.8 and abs(kk - k) < 40)
            if near >= 3 or (near >= 2 and t > tmax * 0.5):
                d = min(d, val)
            j += 1
        if d < 100:
            dashed.append((t, max(d, solid[i][1])))
    return solid, dashed


def main():
    pdf = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent / "data" / "paper_fig4ab.csv"
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdftoppm", "-f", "6", "-l", "6", "-r", "400", "-png", str(pdf),
                        str(Path(tmp) / "p")], check=True)
        im = np.asarray(Image.open(next(Path(tmp).glob("p*.png"))).convert("RGB")).astype(int)
    r, g, b = im[..., 0], im[..., 1], im[..., 2]
    masks = {"1h": (r > 170) & (g < 110) & (b < 110), "10h": (b > 110) & (r < 130) & (b - r > 35)}
    rows = []
    for (panel, gamma), (x0, x1, yt, yb, tmax) in PANELS.items():
        for window in (("1h", "10h") if panel == "a" else ("10h",)):
            solid, dashed = trace(masks[window], x0, x1, yt, yb, tmax)
            for retraction, curve in (("normal", solid), ("slow", dashed)):
                last = None
                if retraction == "slow":
                    rows.append((panel, gamma, window, retraction, 0.0, 100.0))
                    last = 100.0
                for t, val in curve:
                    if last is None or abs(val - last) >= 0.4:
                        rows.append((panel, gamma, window, retraction, round(t, 2), round(val, 1)))
                        last = val
                rows.append((panel, gamma, window, retraction, tmax, round(curve[-1][1], 1)))
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["panel", "gamma", "window", "retraction", "t_min", "percent"])
        w.writerows(rows)
    print(f"{len(rows)} points -> {out}")


if __name__ == "__main__":
    main()
