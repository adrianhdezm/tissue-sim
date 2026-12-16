#!/usr/bin/env python3
"""Writes the variant projects of the Beltman et al. (2007) case study into
`projects/beltman-2007/variants/`, each from the default project by exact text
substitutions (each must match once), so that a variant differs from the default only
where the paper says:

* `dt{5,10,15}`: the target direction is renewed every 5, 10 or 15 s (Fig. 2A).
* `exact-dt{5,10,15,20}`: the same with no stop threshold (exact centres alone, for
  comparison).
* `rounded-dt{5,10,15,20}`: the same with displacements between rounded centres and no
  threshold (the previous default, for comparison).
* `rods1000`, `rods0`: 1000 rods with 195 DCs and μ_max = 4.5 × 10⁶, no rods with 220
  DCs and μ_max = 4 × 10⁶ (Fig. 3, legend).
* `exact-mu{0..6}`, `rounded-mu{0..6}`: the two comparison models at the paper's
  μ_max = 0, 1, …, 6 × 10⁶ (Fig. 4B, C).
* `mu{0..6}`: μ_max = 0, 1, …, 6 × 10⁶ (Fig. 4B, C).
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
    mu = "      mu_max: 6000000.0\n"
    stop = ("      min_displacement: 1.5         # [F] a cell that moved < 1.5 µm in Δt has stopped\n"
            "      on_stop: random               # [A] a stopped cell takes a random direction\n"
            "      restart: 1.0                  # [A] … at full μ_max (as Artistoo's re-implementation)\n")
    rounded = ("      lattice_positions: true       # [A] displacements between centres rounded to sites\n"
               "      on_stop: random               # [A] a cell that did not move takes a random direction\n"
               "      restart: 1.0                  # [A] … at full μ_max (as Artistoo's re-implementation)\n")
    scale = 1.0
    for dt in (5, 10, 15):
        variant(f"dt{dt}", f"target direction renewed every {dt} s (Fig. 2A).",
                [("      interval_mcs: 20\n", f"      interval_mcs: {dt}\n")])
    for dt in (5, 10, 15, 20):
        interval = [("      interval_mcs: 20\n", f"      interval_mcs: {dt}\n")] if dt != 20 else []
        variant(f"exact-dt{dt}", f"exact centres, no stop rule, dt = {dt} s (Fig. 2A, comparison).",
                [(stop, "")] + interval)
        variant(f"rounded-dt{dt}", f"rounded centres, dt = {dt} s (Fig. 2A, the previous default).",
                [(stop, rounded)] + interval)
    for rods, dcs, paper_mu in ((1000, 195, 4.5e6), (0, 220, 4.0e6)):
        rod_line = "      rods: {type: rn, count: 3000, radius: 1.0, length: 20.0}   # [P] the RN\n"
        new_rods = (f"      rods: {{type: rn, count: {rods}, radius: 1.0, length: 20.0}}   # [P] Fig. 3\n"
                    if rods else "")
        variant(f"rods{rods}", f"{rods} rods, {dcs} DCs, mu_max = {paper_mu:.2g} (Fig. 3).", [
            (rod_line, new_rods),
            ("counts: {t_cell: 3030, dc: 145}   # [P] 30 + 3000 T cells, 10 + 135 DCs",
             f"counts: {{t_cell: 3030, dc: {dcs}}}   # [P] Fig. 3: DCs fill the space of the rods"),
            (mu, f"      mu_max: {paper_mu * scale:.1f}             # [P] Fig. 3\n"),
        ])
    for k in range(7):
        line = (mu, f"      mu_max: {k * 1e6:.1f}             # [P] Fig. 4B\n")
        variant(f"exact-mu{k}", f"exact centres, no stop rule, mu_max = {k} x 10^6 (Fig. 4B, C).",
                [(stop, ""), line])
        variant(f"rounded-mu{k}", f"rounded centres, mu_max = {k} x 10^6 (Fig. 4B, C).",
                [(stop, rounded), line])
    for k in range(7):
        variant(f"mu{k}", f"mu_max = {k} x 10^6 (Fig. 4B, C).",
                [(mu, f"      mu_max: {k * 1e6 * scale:.1f}             # [P] Fig. 4B\n")])
    for s in range(8000, 24001, 2000):
        variant(f"surface{s}", f"DC target surface {s} (Fig. 4D, E).",
                [("target: {t_cell: 0.0, dc: 12000.0, rn: 0.0}",
                  f"target: {{t_cell: 0.0, dc: {s:.1f}, rn: 0.0}}")])


if __name__ == "__main__":
    main()
