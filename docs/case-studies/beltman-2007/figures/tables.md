### Default model (3 seeds, 40 min each; mean ± s.d. over seeds)

| Observable | TissueSim | Paper |
|---|---|---|
| Mean speed over 10-s steps (µm/min) | 10.0 ± 0.0 | ≈ 11 (Fig. 4B at μ_max = 6 × 10⁶) |
| 10-s speeds, 5th–95th percentile (µm/min) | 3 – 19 | 0–25 (text), peaks to 30 (Fig. 5B) |
| Motility coefficient M, slope of ⟨x⟩ against √t (µm²/min) | 62 ± 2 | 102 (Fig. 2A); 50–100 (text) |
| Motility coefficient M, ⟨x²⟩/6t at 10–25 min (µm²/min) | 56 ± 0 | – |
| Persistence time P, Fürth fit (min) | 1.9 ± 0.2 | ≈ 2 (text) |
| Mean displacement at 25 min (µm) | 88 ± 1 | 108 (Fig. 2A) |
| Mean contact duration (min) | 1.18 ± 0.01 | 1.3 (text) |
| Mean of contacts longer than 1 min (min) | 2.06 ± 0.01 | 1.9 (text) |
| Longest contact (min) | 12.2 ± 0.8 | ≈ 10 (text) |
| T cells touching a DC at a time (26 neighbours) | 39 ± 0 | – |
| Share of DC surface on T cells | 0.42 ± 0.00 | – |

### Fig. 2A: the target-direction interval Δt (25 min; Δt = 20 s is the default model)

| Δt | M, default model (µm²/min) | M, exact centres | M, paper | ⟨x⟩ at 25 min, default (µm) | exact centres | paper | speed, default / exact (µm/min) |
|---|---|---|---|---|---|---|---|
| 5 s | 3 ± 0 | 37 ± 1 | 3 | 23 ± 0 | 72 ± 1 | 19.5 | 8.4 ± 0.0 / 13.8 ± 0.0 |
| 10 s | 20 ± 1 | 49 ± 3 | 4 | 52 ± 1 | 83 ± 1 | 24 | 9.6 ± 0.0 / 12.2 ± 0.0 |
| 15 s | 40 ± 4 | 65 ± 2 | 55 | 73 ± 1 | 91 ± 1 | 82 | 9.9 ± 0.0 / 11.3 ± 0.0 |
| 20 s | 62 ± 2 | 77 ± 2 | 102 | 88 ± 1 | 99 ± 1 | 108 | 10.0 ± 0.0 / 10.9 ± 0.0 |

The default model: centres rounded to sites, a stopped cell takes a random direction. Exact centres: the comparison model. Both use the paper's μ_max and the permutation sweep. Several seeds: mean ± s.d.

### Fig. 3: streams, minutes 60–100 of 100-min runs (angle between displacement vectors, °)

| Network | 0.8 diam. | 1.0 diam. | 1.5 diam. | 2.0 diam. | 3.0 diam. | 5.0 diam. | 10.0 diam. | 1 min | 2 min | 3 min | 5 min | 10 min | 14 min |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3000 rods, 145 DCs | 81 (78) | 82 (79) | 87 (83) | 88 (86) | 89 (89) | 89 (90) | 90 (90) | 74 (72) | 81 (80) | 84 (84) | 86 (82) | 87 (83) | 88 (86) |
| 1000 rods, 195 DCs | 58 (51) | 60 (52) | 66 (58) | 68 (60) | 69 (61) | 70 (63) | 71 (64) | 56 (64) | 61 (68) | 64 (71) | 66 (72) | 67 (71) | 67 (70) |
| no rods, 220 DCs | 27 (25) | 28 (24) | 31 (29) | 34 (31) | 36 (33) | 38 (35) | 41 (38) | 29 (34) | 33 (37) | 35 (40) | 38 (41) | 39 (41) | 40 (40) |

TissueSim (paper, read from the figure).

### Fig. 4B, C: scanning against T cell speed (μ_max = 0 … 6 × 10⁶, 15 min)

| μ_max (10⁶) | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 0 | 0.5 (0.4) | 163 / 31 | 120 / 20 | 8 / 1 | 6 / 1 |
| 1 | 0.9 (0.6) | 209 / 51 | 160 / 45 | 10 / 2 | 8 / 2 |
| 2 | 2.0 (2.3) | 388 / 133 | 330 / 200 | 19 / 6 | 16 / 10 |
| 3 | 3.4 (4.5) | 638 / 296 | 600 / 410 | 31 / 14 | 28 / 19 |
| 4 | 5.4 (6.5) | 951 / 519 | 900 / 650 | 46 / 25 | 43 / 31 |
| 5 | 7.7 (8.8) | 1316 / 820 | 1230 / 930 | 63 / 39 | 59 / 45 |
| 6 | 10.0 (11.0) | 1698 / 1146 | 1580 / 1240 | 81 / 55 | 75 / 59 |

Means over 3 seeds.


### Fig. 4D, E: scanning against the DC target surface (15 min)

| DC surface | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 8000 | 9.3 | 1080 / 830 | 1080 / 920 | 52 / 40 | 52 / 44 |
| 10000 | 9.5 | 1308 / 950 | 1290 / 1060 | 63 / 45 | 61 / 51 |
| 12000 | 10.0 | 1698 / 1146 | 1580 / 1240 | 81 / 55 | 75 / 59 |
| 14000 | 10.5 | 2132 / 1380 | 1880 / 1450 | 102 / 66 | 90 / 69 |
| 16000 | 11.1 | 2604 / 1632 | 2030 / 1520 | 125 / 78 | 97 / 73 |
| 18000 | 11.7 | 3150 / 1901 | 2410 / 1770 | 151 / 91 | 115 / 85 |
| 20000 | 12.3 | 3768 / 2187 | 2530 / 1760 | 180 / 105 | 121 / 84 |
| 22000 | 12.6 | 4388 / 2417 | 2850 / 1940 | 210 / 116 | 137 / 93 |
| 24000 | 12.9 | 5079 / 2659 | 3230 / 2120 | 243 / 127 | 154 / 101 |

Means over 3 seeds.


### Speed against μ_max: the two models (15 min)

| μ_max (10⁶) | default model (µm/min) | exact centres (µm/min) | paper (µm/min) | unique T cells per DC per h, exact centres | paper |
|---|---|---|---|---|---|
| 0 | 0.5 ± 0.0 | 0.5 ± 0.0 | 0.4 | 31 ± 1 | 20 |
| 1 | 0.9 ± 0.0 | 0.6 ± 0.0 | 0.6 | 46 ± 1 | 45 |
| 2 | 2.0 ± 0.0 | 2.4 ± 0.0 | 2.3 | 243 ± 4 | 200 |
| 3 | 3.4 ± 0.0 | 4.5 ± 0.0 | 4.5 | 466 ± 3 | 410 |
| 4 | 5.4 ± 0.0 | 6.6 ± 0.0 | 6.5 | 711 ± 5 | 650 |
| 5 | 7.7 ± 0.0 | 8.7 ± 0.0 | 8.8 | 977 ± 8 | 930 |
| 6 | 10.0 ± 0.0 | 10.9 ± 0.0 | 11.0 | 1281 ± 5 | 1240 |

### The text's "realistic" DC (surface 24 000, three times a sphere's)

| Observable | TissueSim | Paper (text) |
|---|---|---|
| T cells touching a DC at a time | 77 | 75 |
| Share of DC surface on T cells | 0.39 | 0.4 |
| T cells per DC per hour, total / unique | 5079 / 2659 | 3000 / 2000 |
| DCs per T cell per hour, total / unique | 243 / 127 | 150 / 100 |
