#!/usr/bin/env python3
"""Figure and table of the readings tested for Fig. 2A and Fig. 4D-E (investigate.sh).

    python3 investigate.py OUT_DIR RUNS_DIR

Writes OUT_DIR/figures/investigate_fig2a.png and prints the table of README.md
("Investigation of the open deviations"). One seed per run (seed 1).
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import compare as C  # noqa: E402

PAPER = json.loads((HERE / "data" / "paper.json").read_text())
VARIANTS = {
    "A": "the projects: stop below 1.5 µm,\nrestart at μ_max",
    "B": "the paper's literal rules:\nrandom sweep, no stop rule",
    "C": "no stop rule",
    "E": "no stop rule, displacements\nbetween whole-site centres",
    "F": "stop below 1.5 µm,\nμ from the turning rule",
    "G": "whole-site centres, restart at μ_max\non a zero displacement",
}
DTS = (5, 10, 15, 20)
COLS = {5: "black", 10: "red", 15: "green", 20: "blue"}


def main():
    out, runs = Path(sys.argv[1]), Path(sys.argv[2])
    pa = PAPER["fig2a_mean_displacement_um"]
    pm = PAPER["fig2a_motility_coefficient_um2_per_min"]
    fig, grid = plt.subplots(2, 4, figsize=(13, 6.6), sharey=True)
    axes = list(grid.flat)[: len(VARIANTS) + 1]
    for extra in list(grid.flat)[len(VARIANTS) + 1:]:
        extra.axis("off")
    for dt in DTS:
        axes[0].plot(pa["sqrt_t"], pa[f"dt{dt}"], "o-", color=COLS[dt], mfc="none",
                     label=f"Δt = {dt} s")
    axes[0].set_title("Beltman et al. (2007)", fontsize=9)
    rows = ["| Variant | " + " | ".join(f"Δt = {dt} s" for dt in DTS) + " |",
            "|---|" + "---|" * len(DTS),
            "| paper | " + " | ".join(f"{pa[f'dt{dt}'][-1]:g} µm, M {pm[f'dt{dt}']:g}" for dt in DTS) + " |"]
    for ax, (v, label) in zip(axes[1:], VARIANTS.items()):
        cells = []
        for dt in DTS:
            run = runs / f"{v}{dt}"
            if not (run / "done.json").exists():
                cells.append("–")
                continue
            P = A.stack(A.read_tracks(run))[1]
            t, md = C.displacement_curve(P)
            msd = A.msd_all_origins(P, min(P.shape[1] - 1, 150))
            M = A.motility_coefficient(msd)
            v_ = A.speeds(P).mean()
            ax.plot(np.sqrt(t), md, color=COLS[dt])
            ax.plot(pa["sqrt_t"], pa[f"dt{dt}"], "o", color=COLS[dt], mfc="none", ms=3, alpha=0.5)
            i25 = np.argmin(np.abs(t - 25))
            cells.append(f"{md[i25]:.0f} µm, M {M:.0f} ({v_:.1f} µm/min)")
        ax.set_title(f"{v}: {label}", fontsize=8)
        rows.append(f"| {v}: {label.replace(chr(10), ' ')} | " + " | ".join(cells) + " |")
    for ax in axes:
        ax.set_xlim(0, 5)
        ax.set_xlabel("√time (min$^{1/2}$)")
    axes[0].set_ylabel("mean displacement (µm)")
    axes[0].legend(fontsize=7)
    fig.suptitle("Fig. 2A: paper (left; open circles in every panel) and the tested readings "
                 "(lines, seed 1)", fontsize=10)
    fig.tight_layout()
    (out / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "figures" / "investigate_fig2a.png", dpi=130)
    print("\n".join(rows))
    for name in ("SA24", "SC24"):
        run = runs / name
        if (run / "done.json").exists():
            P = A.stack(A.read_tracks(run))[1]
            s = C.scans(run)
            print(f"{name}: speed {A.speeds(P).mean():.1f} µm/min, scans {s}")


if __name__ == "__main__":
    main()
