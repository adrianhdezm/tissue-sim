#!/usr/bin/env python3
"""Writes the variant projects of the Beltman et al. (2007) case study into
`projects/beltman-2007/variants/`, each from the default project by exact text
substitutions (each must match once), so that a variant differs from the default only
where the paper says:

* `dt{5,10,15}`: the target direction is renewed every 5, 10 or 15 s (Fig. 2A).
* `rods1000`, `rods0`: 1000 rods with 195 DCs and μ_max = 4.5 × 10⁶, no rods with 220
  DCs and μ_max = 4 × 10⁶ (Fig. 3, legend).
* `mu{0..6}`: μ_max = 0, 1, …, 6 × 10⁶ (Fig. 4B, C).
* `surface{8000..24000}`: DC target surface 8000 to 24 000 in steps of 2000 (Fig. 4D, E).
* `lattice-dt{5,10,15,20}`: displacements measured between centres rounded to sites
  (`lattice_positions: true`), Δt = 5 to 20 s (Fig. 2A; see the case study).

    python3 make_variants.py
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "projects" / "beltman-2007" / "beltman-2007.yaml"
OUT = ROOT / "projects" / "beltman-2007" / "variants"


def variant(name, description, subs):
    text = BASE.read_text()
    subs = [("name: beltman-2007\n", f"name: beltman-2007-{name}\n")] + subs
    for old, new in subs:
        assert text.count(old) == 1, (name, old)
        text = text.replace(old, new)
    header = f"# Variant `{name}` of beltman-2007.yaml: {description}\n# Written by docs/case-studies/beltman-2007/make_variants.py.\n"
    (OUT / f"{name}.yaml").write_text(header + text)


def main():
    OUT.mkdir(exist_ok=True)
    mu = "      mu_max: 6000000.0\n"
    for dt in (5, 10, 15):
        variant(f"dt{dt}", f"target direction renewed every {dt} s (Fig. 2A).",
                [("      interval_mcs: 20\n", f"      interval_mcs: {dt}\n")])
    for rods, dcs, mu_max in ((1000, 195, 4.5e6), (0, 220, 4.0e6)):
        rod_line = "      rods: {type: rn, count: 3000, radius: 1.0, length: 20.0}   # [P] the RN\n"
        new_rods = (f"      rods: {{type: rn, count: {rods}, radius: 1.0, length: 20.0}}   # [P] Fig. 3\n"
                    if rods else "")
        variant(f"rods{rods}", f"{rods} rods, {dcs} DCs, mu_max = {mu_max:.2g} (Fig. 3).", [
            (rod_line, new_rods),
            ("counts: {t_cell: 3030, dc: 145}   # [P] 30 + 3000 T cells, 10 + 135 DCs",
             f"counts: {{t_cell: 3030, dc: {dcs}}}   # [P] Fig. 3: DCs fill the space of the rods"),
            (mu, f"      mu_max: {mu_max:.1f}\n"),
        ])
    for k in range(7):
        variant(f"mu{k}", f"mu_max = {k} x 10^6 (Fig. 4B, C).",
                [(mu, f"      mu_max: {k * 1e6:.1f}\n")])
    retract = "      retractions: true             # [A] retractions are biased too; see the case study\n"
    for dt in (5, 10, 15, 20):
        subs = [(retract, retract + "      lattice_positions: true       # [A] Fig. 2A experiment\n")]
        if dt != 20:
            subs.append(("      interval_mcs: 20\n", f"      interval_mcs: {dt}\n"))
        variant(f"lattice-dt{dt}", f"centres rounded to sites for the direction update, dt = {dt} s (Fig. 2A).", subs)
    for s in range(8000, 24001, 2000):
        variant(f"surface{s}", f"DC target surface {s} (Fig. 4D, E).",
                [("target: {t_cell: 0.0, dc: 12000.0, rn: 0.0}",
                  f"target: {{t_cell: 0.0, dc: {s:.1f}, rn: 0.0}}")])


if __name__ == "__main__":
    main()
