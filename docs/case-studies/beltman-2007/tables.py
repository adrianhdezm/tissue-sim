#!/usr/bin/env python3
"""Markdown tables of the case study: TissueSim against the paper, from the analysed runs
in data/runs/ and the paper's values in data/paper.json.

    python3 tables.py > figures/tables.md

Contact statistics use face contacts sampled every 10 s (`contacts_faces_10s`; see
the README).
"""

import glob
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
PAPER = json.loads((HERE / "data" / "paper.json").read_text())
C = "contacts_faces_10s"


def runs(name):
    return [json.loads(Path(f).read_text()) for f in sorted(glob.glob(str(HERE / "data" / "runs" / f"{name}-s*.json")))]


def get(rs, *keys):
    vals = []
    for r in rs:
        v = r
        for k in keys:
            v = v[k]
        vals.append(v)
    return np.array(vals, float)


def fmt(rs, *keys, digits=1):
    v = get(rs, *keys)
    if len(v) == 0:
        return "–"
    if len(v) == 1:
        return f"{v[0]:.{digits}f}"
    return f"{v.mean():.{digits}f} ± {v.std(ddof=1):.{digits}f}"


def angle_at(r, block, xkey, x0, scale=1.0, half=0.1):
    x = np.array(r[block][xkey]) / scale
    y = np.array([np.nan if v is None else v for v in r[block]["angle_deg"]])
    sel = (x >= x0 - half) & (x <= x0 + half)
    return float(np.nanmean(y[sel]))


def main():
    d = runs("default")
    print(f"### Default model ({len(d)} seeds, 40 min each; mean ± s.d. over seeds)\n")
    print("| Observable | TissueSim | Paper |")
    print("|---|---|---|")
    rows = [
        ("Mean speed over 10-s steps (µm/min)", fmt(d, "motility", "mean_speed_um_per_min"), "≈ 11 (Fig. 4B at μ_max = 6 × 10⁶)"),
        ("10-s speeds, 5th–95th percentile (µm/min)",
         " – ".join(f"{x:.0f}" for x in get(d, "motility", "speed_percentiles_5_50_95").mean(0)[[0, 2]]),
         "0–25 (text), peaks to 30 (Fig. 5B)"),
        ("Motility coefficient M, slope of ⟨x⟩ against √t (µm²/min)", fmt(d, "motility", "M_slope", digits=0), "102 (Fig. 2A); 50–100 (text)"),
        ("Motility coefficient M, ⟨x²⟩/6t at 10–25 min (µm²/min)", fmt(d, "motility", "M_msd_10_25min", digits=0), "–"),
        ("Persistence time P, Fürth fit (min)", fmt(d, "motility", "furth_P_min"), "≈ 2 (text)"),
        ("Mean displacement at 25 min (µm)", fmt(d, "motility", "mean_displacement_25min", digits=0), "108 (Fig. 2A)"),
        ("Mean contact duration (min)", fmt(d, C, "duration_mean_min", digits=2), "1.3 (text)"),
        ("Mean of contacts longer than 1 min (min)", fmt(d, C, "duration_mean_over_1min_min", digits=2), "1.9 (text)"),
        ("Longest contact (min)", fmt(d, C, "duration_max_min"), "≈ 10 (text)"),
        ("T cells touching a DC at a time (26 neighbours)", fmt(d, "dc_contact", "t_cells_per_dc", digits=0), "–"),
        ("Share of DC surface on T cells", fmt(d, "dc_contact", "surface_fraction_t", digits=2), "–"),
    ]
    for r in rows:
        print("| " + " | ".join(r) + " |")
    print()

    print("### Fig. 2A: the target-direction interval Δt (mean displacement at 25 min, µm; Δt = 20 s is the default model)\n")
    print("| Δt | default model | rounded centres | exact centres | paper | M (µm²/min), default / rounded / exact / paper | speed (µm/min), default / rounded / exact |")
    print("|---|---|---|---|---|---|---|")
    ref = PAPER["fig2a_mean_displacement_um"]
    for dt in (5, 10, 15, 20):
        models = [runs("default") if dt == 20 else runs(f"dt{dt}"), runs(f"rounded-dt{dt}"), runs(f"exact-dt{dt}")]
        x = " | ".join(fmt(m, "motility", "mean_displacement_25min", digits=0) for m in models)
        m = " / ".join(f"{get(m, 'motility', 'M_slope').mean():.0f}" for m in models)
        v = " / ".join(f"{get(m, 'motility', 'mean_speed_um_per_min').mean():.1f}" for m in models)
        print(f"| {dt} s | {x} | {ref[f'dt{dt}'][-1]} | {m} / {PAPER['fig2a_motility_coefficient_um2_per_min'][f'dt{dt}']} | {v} |")
    sd = [r["motility"].get("displacement_25min_sd_cells") for r in runs("default")]
    sd = [v for v in sd if v is not None]
    note = (f" The displacement of single cells at 25 min spreads by {np.mean(sd):.0f} µm (s.d.), so a "
            f"mean over the paper's 30 labelled cells is uncertain by about ±{np.mean(sd) / np.sqrt(30):.0f} µm."
            if sd else "")
    print("\nThe default model: displacements between exact centres, and a cell that moved less "
          "than 1.5 µm in Δt has stopped and takes a random direction. Rounded centres: the "
          "displacement between centres rounded to sites, a zero displacement a stop (the "
          "previous default). Exact centres: no stop rule. All use the paper's μ_max and the "
          "permutation sweep; mean ± s.d. over seeds." + note + "\n")

    print("### Fig. 3: streams, minutes 60–100 of 100-min runs (angle between displacement vectors, °)\n")
    ra, rb = PAPER["fig3a_angle_vs_distance_deg"], PAPER["fig3b_angle_vs_lag_deg"]
    print("| Network | " + " | ".join(f"{x} diam." for x in ra["x"][1:]) + " | " + " | ".join(f"{x} min" for x in rb["x_min"][1:]) + " |")
    print("|---|" + "---|" * (len(ra["x"]) - 1 + len(rb["x_min"]) - 1))
    for key, name, label in [("rods3000", "long-default-late", "3000 rods, 145 DCs"),
                             ("rods1000", "long-rods1000-late", "1000 rods, 195 DCs"),
                             ("rods0", "long-rods0-late", "no rods, 220 DCs")]:
        rs = runs(name)
        if not rs:
            continue
        r = rs[0]
        cells = [f"{angle_at(r, 'angles_space', 'distance_diam', x):.0f} ({p})" for x, p in zip(ra["x"][1:], ra[key][1:])]
        cells += [f"{angle_at(r, 'angles_time', 'lag_s', x, 60, 0.09):.0f} ({p})" for x, p in zip(rb["x_min"][1:], rb[key][1:])]
        print(f"| {label} | " + " | ".join(cells) + " |")
    print("\nTissueSim (paper, read from the figure).\n")

    for title, refkey, names, xlab in [
        ("Fig. 4B, C: scanning against T cell speed (μ_max = 0 … 6 × 10⁶, 15 min)",
         "fig4bc_scan_vs_velocity", [f"mu{k}" for k in range(7)], "μ_max (10⁶)"),
        ("Fig. 4D, E: scanning against the DC target surface (15 min)", "fig4de_scan_vs_dc_surface",
         [f"surface{s}" for s in range(8000, 24001, 2000)], "DC surface"),
    ]:
        print(f"### {title}\n")
        print(f"| {xlab} | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |")
        print("|---|---|---|---|---|---|")
        ref = PAPER[refkey]
        for i, name in enumerate(names):
            rs = runs(name)
            if not rs:
                continue
            x = name.replace("mu", "").replace("surface", "")
            speed = get(rs, "motility", "mean_speed_um_per_min").mean()
            paper_speed = f" ({ref['velocity_um_per_min'][i]})" if "velocity_um_per_min" in ref else ""
            c = {k: get(rs, C, k).mean() for k in ["dc_total_per_h", "dc_unique_per_h", "t_total_per_h", "t_unique_per_h"]}
            print(f"| {x} | {speed:.1f}{paper_speed} | {c['dc_total_per_h']:.0f} / {c['dc_unique_per_h']:.0f} | "
                  f"{ref['dc_total'][i]:.0f} / {ref['dc_unique'][i]:.0f} | {c['t_total_per_h']:.0f} / {c['t_unique_per_h']:.0f} | "
                  f"{ref['t_total'][i]:.0f} / {ref['t_unique'][i]:.0f} |")
        print(f"\nMeans over {len(runs(names[0]))} seeds.\n")
        print()

    print("### Speed against μ_max: the three models (15 min)\n")
    print("| μ_max (10⁶) | default model (µm/min) | rounded centres | exact centres | paper | unique T cells per DC per h, default / exact centres | paper |")
    print("|---|---|---|---|---|---|---|")
    ref = PAPER["fig4bc_scan_vs_velocity"]
    for k in range(7):
        de, ro, ex = runs(f"mu{k}"), runs(f"rounded-mu{k}"), runs(f"exact-mu{k}")
        print(f"| {k} | {fmt(de, 'motility', 'mean_speed_um_per_min')} | {fmt(ro, 'motility', 'mean_speed_um_per_min')} | "
              f"{fmt(ex, 'motility', 'mean_speed_um_per_min')} | {ref['velocity_um_per_min'][k]} | "
              f"{get(de, C, 'dc_unique_per_h').mean():.0f} / {get(ex, C, 'dc_unique_per_h').mean():.0f} | {ref['dc_unique'][k]:.0f} |")
    print()

    big = runs("surface24000")
    if big:
        r = {k: {kk: float(np.mean([b[k][kk] for b in big])) for kk in ("t_cells_per_dc", "surface_fraction_t", "dc_total_per_h", "dc_unique_per_h", "t_total_per_h", "t_unique_per_h") if kk in big[0][k]}
             for k in ("dc_contact", C)}
        t = PAPER["text_scanning_realistic_dc"]
        print("### The text's \"realistic\" DC (surface 24 000, three times a sphere's)\n")
        print("| Observable | TissueSim | Paper (text) |")
        print("|---|---|---|")
        print(f"| T cells touching a DC at a time | {r['dc_contact']['t_cells_per_dc']:.0f} | {t['t_cells_in_contact_per_dc']} |")
        print(f"| Share of DC surface on T cells | {r['dc_contact']['surface_fraction_t']:.2f} | {t['dc_surface_fraction_t']} |")
        print(f"| T cells per DC per hour, total / unique | {r[C]['dc_total_per_h']:.0f} / {r[C]['dc_unique_per_h']:.0f} | {t['dc_scan_total_per_h']} / {t['dc_scan_unique_per_h']} |")
        print(f"| DCs per T cell per hour, total / unique | {r[C]['t_total_per_h']:.0f} / {r[C]['t_unique_per_h']:.0f} | {t['t_scan_total_per_h']} / {t['t_scan_unique_per_h']} |")


if __name__ == "__main__":
    main()
