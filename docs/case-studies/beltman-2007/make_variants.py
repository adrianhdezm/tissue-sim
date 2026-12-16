#!/usr/bin/env python3
"""Writes the variant projects of the Beltman et al. (2007) case study into
`projects/beltman-2007/variants/`, each from the default project by exact text
substitutions (each must match once), so that a variant differs from the default only
where the paper says:

* `dt{5,10,15}`: the target direction is renewed every 5, 10 or 15 s (Fig. 2A).
* `exact-dt{5,10,15,20}`: the same with exact centres and the paper's μ_max = 6 × 10⁶
  (the alternative model, for comparison).
* `rods1000`, `rods0`: 1000 rods with 195 DCs and μ_max = 4.5 × 10⁶, no rods with 220
  DCs and μ_max = 4 × 10⁶ (Fig. 3, legend), in the paper's units: the default μ_max is
  calibrated to 1.25 times the paper's 6 × 10⁶, and so are these.
* `exact-mu{0..6}`: exact centres and the paper's μ_max = 0, 1, …, 6 × 10⁶ (Fig. 4B, C).
* `mu{0..6}`: μ_max = 0, 1, …, 6 × 10⁶ in the paper's units, i.e. 0 to 7.5 × 10⁶ (Fig.
  4B, C).
* `surface{8000..24000}`: DC target surface 8000 to 24 000 in steps of 2000 (Fig. 4D, E).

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
    for old in OUT.glob("*.yaml"):
        old.unlink()
    mu = "      mu_max: 7500000.0             # [A] calibrated to the paper's speed (11 µm/min); paper 6 × 10⁶\n"
    lattice = "      lattice_positions: true       # [A] displacements between centres rounded to sites\n"
    # mu_max in the paper's units: the default is calibrated 1.25 times the paper's 6e6.
    scale = 7.5 / 6.0
    for dt in (5, 10, 15):
        variant(f"dt{dt}", f"target direction renewed every {dt} s (Fig. 2A).",
                [("      interval_mcs: 20\n", f"      interval_mcs: {dt}\n")])
    for dt in (5, 10, 15, 20):
        subs = [(lattice, ""), (mu, "      mu_max: 6000000.0             # [P]\n")]
        if dt != 20:
            subs.append(("      interval_mcs: 20\n", f"      interval_mcs: {dt}\n"))
        variant(f"exact-dt{dt}", f"exact centres and the paper's mu_max = 6e6, dt = {dt} s (Fig. 2A, comparison).", subs)
    for rods, dcs, paper_mu in ((1000, 195, 4.5e6), (0, 220, 4.0e6)):
        rod_line = "      rods: {type: rn, count: 3000, radius: 1.0, length: 20.0}   # [P] the RN\n"
        new_rods = (f"      rods: {{type: rn, count: {rods}, radius: 1.0, length: 20.0}}   # [P] Fig. 3\n"
                    if rods else "")
        variant(f"rods{rods}", f"{rods} rods, {dcs} DCs, mu_max = {paper_mu:.2g} in the paper's units (Fig. 3).", [
            (rod_line, new_rods),
            ("counts: {t_cell: 3030, dc: 145}   # [P] 30 + 3000 T cells, 10 + 135 DCs",
             f"counts: {{t_cell: 3030, dc: {dcs}}}   # [P] Fig. 3: DCs fill the space of the rods"),
            (mu, f"      mu_max: {paper_mu * scale:.1f}             # [A] the paper's {paper_mu:.2g}, calibrated\n"),
        ])
    for k in range(7):
        variant(f"exact-mu{k}", f"exact centres and mu_max = {k} x 10^6 (the paper's values; Fig. 4B, C).",
                [(lattice, ""), (mu, f"      mu_max: {k * 1e6:.1f}             # [P]\n")])
    for k in range(7):
        variant(f"mu{k}", f"mu_max = {k} x 10^6 in the paper's units (Fig. 4B, C).",
                [(mu, f"      mu_max: {k * 1e6 * scale:.1f}             # [A] the paper's {k} x 10^6, calibrated\n")])
    for s in range(8000, 24001, 2000):
        variant(f"surface{s}", f"DC target surface {s} (Fig. 4D, E).",
                [("target: {t_cell: 0.0, dc: 12000.0, rn: 0.0}",
                  f"target: {{t_cell: 0.0, dc: {s:.1f}, rn: 0.0}}")])


if __name__ == "__main__":
    main()
