### Default model (3 seeds, 40 min each; mean ± s.d. over seeds)

| Observable | TissueSim | Paper |
|---|---|---|
| Mean speed over 10-s steps (µm/min) | 11.3 ± 0.0 | ≈ 11 (Fig. 4B at μ_max = 6 × 10⁶) |
| 10-s speeds, 5th–95th percentile (µm/min) | 4 – 20 | 0–25 (text), peaks to 30 (Fig. 5B) |
| Motility coefficient M, slope of ⟨x⟩ against √t (µm²/min) | 74 ± 7 | 102 (Fig. 2A); 50–100 (text) |
| Motility coefficient M, ⟨x²⟩/6t at 10–25 min (µm²/min) | 69 ± 1 | – |
| Persistence time P, Fürth fit (min) | 1.9 ± 0.5 | ≈ 2 (text) |
| Mean displacement at 25 min (µm) | 97 ± 2 | 108 (Fig. 2A) |
| Mean contact duration (min) | 1.08 ± 0.00 | 1.3 (text) |
| Mean of contacts longer than 1 min (min) | 1.88 ± 0.01 | 1.9 (text) |
| Longest contact (min) | 9.0 ± 1.3 | ≈ 10 (text) |
| T cells touching a DC at a time (26 neighbours) | 40 ± 0 | – |
| Share of DC surface on T cells | 0.43 ± 0.00 | – |

### Fig. 2A: the target-direction interval Δt (mean displacement at 25 min, µm; Δt = 20 s is the default model)

| Δt | default model | rounded centres | exact centres | paper | M (µm²/min), default / rounded / exact / paper | speed (µm/min), default / rounded / exact |
|---|---|---|---|---|---|---|
| 5 s | 19 ± 0 | 23 ± 0 | 72 ± 1 | 19.5 | 2 / 3 / 37 / 3 | 9.4 / 8.4 / 13.8 |
| 10 s | 60 ± 1 | 52 ± 1 | 83 ± 1 | 24 | 25 / 20 / 49 / 4 | 12.6 / 9.6 / 12.2 |
| 15 s | 82 ± 0 | 73 ± 1 | 91 ± 1 | 82 | 50 / 40 / 65 / 55 | 11.7 / 9.9 / 11.3 |
| 20 s | 97 ± 2 | 88 ± 1 | 99 ± 1 | 108 | 74 / 62 / 77 / 102 | 11.3 / 10.0 / 10.9 |

The default model: displacements between exact centres, and a cell that moved less than 1.5 µm in Δt has stopped and takes a random direction. Rounded centres: the displacement between centres rounded to sites, a zero displacement a stop (the previous default). Exact centres: no stop rule. All use the paper's μ_max and the permutation sweep; mean ± s.d. over seeds. The displacement of single cells at 25 min spreads by 38 µm (s.d.), so a mean over the paper's 30 labelled cells is uncertain by about ±7 µm.

### Fig. 3: streams, minutes 60–100 of 100-min runs (angle between displacement vectors, °)

| Network | 0.8 diam. | 1.0 diam. | 1.5 diam. | 2.0 diam. | 3.0 diam. | 5.0 diam. | 10.0 diam. | 1 min | 2 min | 3 min | 5 min | 10 min | 14 min |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3000 rods, 145 DCs | 81 (78) | 83 (79) | 87 (83) | 88 (86) | 89 (89) | 90 (90) | 90 (90) | 75 (72) | 83 (80) | 85 (84) | 87 (82) | 88 (83) | 89 (86) |
| 1000 rods, 195 DCs | 52 (51) | 53 (52) | 59 (58) | 61 (60) | 63 (61) | 64 (63) | 65 (64) | 51 (64) | 55 (68) | 57 (71) | 58 (72) | 60 (71) | 61 (70) |
| no rods, 220 DCs | 21 (25) | 22 (24) | 25 (29) | 27 (31) | 28 (33) | 29 (35) | 29 (38) | 22 (34) | 25 (37) | 26 (40) | 27 (41) | 27 (41) | 27 (40) |

TissueSim (paper, read from the figure).

### Fig. 4B, C: scanning against T cell speed (μ_max = 0 … 6 × 10⁶, 15 min)

| μ_max (10⁶) | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 0 | 0.5 (0.4) | 158 / 30 | 120 / 20 | 8 / 1 | 6 / 1 |
| 1 | 1.1 (0.6) | 230 / 53 | 160 / 45 | 11 / 3 | 8 / 2 |
| 2 | 2.8 (2.3) | 486 / 154 | 330 / 200 | 23 / 7 | 16 / 10 |
| 3 | 5.0 (4.5) | 842 / 378 | 600 / 410 | 40 / 18 | 28 / 19 |
| 4 | 7.0 (6.5) | 1198 / 663 | 900 / 650 | 57 / 32 | 43 / 31 |
| 5 | 9.1 (8.8) | 1538 / 977 | 1230 / 930 | 74 / 47 | 59 / 45 |
| 6 | 11.2 (11.0) | 1896 / 1304 | 1580 / 1240 | 91 / 62 | 75 / 59 |

Means over 3 seeds.


### Fig. 4D, E: scanning against the DC target surface (15 min)

| DC surface | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 8000 | 10.7 | 1265 / 968 | 1080 / 920 | 61 / 46 | 52 / 44 |
| 10000 | 10.9 | 1496 / 1089 | 1290 / 1060 | 72 / 52 | 61 / 51 |
| 12000 | 11.2 | 1896 / 1304 | 1580 / 1240 | 91 / 62 | 75 / 59 |
| 14000 | 11.7 | 2310 / 1525 | 1880 / 1450 | 111 / 73 | 90 / 69 |
| 16000 | 12.2 | 2772 / 1776 | 2030 / 1520 | 133 / 85 | 97 / 73 |
| 18000 | 12.7 | 3325 / 2051 | 2410 / 1770 | 159 / 98 | 115 / 85 |
| 20000 | 13.1 | 3942 / 2328 | 2530 / 1760 | 189 / 111 | 121 / 84 |
| 22000 | 13.5 | 4592 / 2585 | 2850 / 1940 | 220 / 124 | 137 / 93 |
| 24000 | 13.7 | 5280 / 2815 | 3230 / 2120 | 253 / 135 | 154 / 101 |

Means over 3 seeds.


### Speed against μ_max: the three models (15 min)

| μ_max (10⁶) | default model (µm/min) | rounded centres | exact centres | paper | unique T cells per DC per h, default / exact centres | paper |
|---|---|---|---|---|---|---|
| 0 | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.4 | 30 / 31 | 20 |
| 1 | 1.1 ± 0.0 | 0.9 ± 0.0 | 0.6 ± 0.0 | 0.6 | 53 / 46 | 45 |
| 2 | 2.8 ± 0.0 | 2.0 ± 0.0 | 2.4 ± 0.0 | 2.3 | 154 / 243 | 200 |
| 3 | 5.0 ± 0.0 | 3.4 ± 0.0 | 4.5 ± 0.0 | 4.5 | 378 / 466 | 410 |
| 4 | 7.0 ± 0.0 | 5.4 ± 0.0 | 6.6 ± 0.0 | 6.5 | 663 / 711 | 650 |
| 5 | 9.1 ± 0.0 | 7.7 ± 0.0 | 8.7 ± 0.0 | 8.8 | 977 / 977 | 930 |
| 6 | 11.2 ± 0.0 | 10.0 ± 0.0 | 10.9 ± 0.0 | 11.0 | 1304 / 1281 | 1240 |

### The text's "realistic" DC (surface 24 000, three times a sphere's)

| Observable | TissueSim | Paper (text) |
|---|---|---|
| T cells touching a DC at a time | 77 | 75 |
| Share of DC surface on T cells | 0.39 | 0.4 |
| T cells per DC per hour, total / unique | 5280 / 2815 | 3000 / 2000 |
| DCs per T cell per hour, total / unique | 253 / 135 | 150 / 100 |
