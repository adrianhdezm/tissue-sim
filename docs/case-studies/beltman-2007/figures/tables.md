### Default model (3 seeds, 40 min each; mean ± s.d. over seeds)

| Observable | TissueSim | Paper |
|---|---|---|
| Mean speed over 10-s steps (µm/min) | 10.9 ± 0.0 | ≈ 11 (Fig. 4B at μ_max = 6 × 10⁶) |
| 10-s speeds, 5th–95th percentile (µm/min) | 2 – 21 | 0–25 (text), peaks to 30 (Fig. 5B) |
| Motility coefficient M, slope of ⟨x⟩ against √t (µm²/min) | 97 ± 3 | 102 (Fig. 2A); 50–100 (text) |
| Motility coefficient M, ⟨x²⟩/6t at 10–25 min (µm²/min) | 83 ± 1 | – |
| Persistence time P, Fürth fit (min) | 2.3 ± 0.1 | ≈ 2 (text) |
| Mean displacement at 25 min (µm) | 107 ± 1 | 108 (Fig. 2A) |
| Mean contact duration (min) | 1.11 ± 0.01 | 1.3 (text) |
| Mean of contacts longer than 1 min (min) | 1.96 ± 0.01 | 1.9 (text) |
| Longest contact (min) | 29.9 ± 6.1 | ≈ 10 (text) |
| T cells touching a DC at a time (26 neighbours) | 41 ± 0 | – |
| Share of DC surface on T cells | 0.44 ± 0.00 | – |

### Fig. 2A: the target-direction interval Δt (25 min; Δt = 20 s is the default model)

| Δt | M, default model (µm²/min) | M, exact centres | M, paper | ⟨x⟩ at 25 min, default (µm) | exact centres | paper | speed, default / exact (µm/min) |
|---|---|---|---|---|---|---|---|
| 5 s | 0 | 30 | 3 | 1 | 66 | 19.5 | 0.4 / 12.0 |
| 10 s | 0 ± 0 | 42 | 4 | 1 ± 0 | 75 | 24 | 0.5 ± 0.0 / 10.7 |
| 15 s | 48 ± 1 | 52 | 55 | 77 ± 1 | 80 | 82 | 8.7 ± 0.1 / 9.9 |
| 20 s | 97 ± 3 | 63 | 102 | 107 ± 1 | 87 | 108 | 10.9 ± 0.0 / 9.4 |

The default model: centres rounded to sites, μ_max = 7.5 × 10⁶. Exact centres: the paper's μ_max = 6 × 10⁶. Several seeds: mean ± s.d.

### Fig. 3: streams, minutes 60–100 of 100-min runs (angle between displacement vectors, °)

| Network | 0.8 diam. | 1.0 diam. | 1.5 diam. | 2.0 diam. | 3.0 diam. | 5.0 diam. | 10.0 diam. | 1 min | 2 min | 3 min | 5 min | 10 min | 14 min |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3000 rods, 145 DCs | 80 (78) | 81 (79) | 85 (83) | 86 (86) | 87 (89) | 87 (90) | 87 (90) | 76 (72) | 82 (80) | 83 (84) | 85 (82) | 85 (83) | 86 (86) |
| 1000 rods, 195 DCs | 55 (51) | 56 (52) | 62 (58) | 63 (60) | 65 (61) | 65 (63) | 66 (64) | 55 (64) | 59 (68) | 61 (71) | 62 (72) | 63 (71) | 63 (70) |
| no rods, 220 DCs | 28 (25) | 28 (24) | 32 (29) | 34 (31) | 35 (33) | 36 (35) | 36 (38) | 29 (34) | 32 (37) | 33 (40) | 34 (41) | 34 (41) | 34 (40) |

TissueSim (paper, read from the figure).

### Fig. 4B, C: scanning against T cell speed (μ_max = 0 … 6 × 10⁶ in the paper's units, 15 min)

| μ_max (10⁶, paper's units) | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 0 | 0.4 (0.4) | 252 / 133 | 120 / 20 | 12 / 6 | 6 / 1 |
| 1 | 0.4 (0.6) | 270 / 135 | 160 / 45 | 13 / 6 | 8 / 2 |
| 2 | 0.4 (2.3) | 277 / 131 | 330 / 200 | 13 / 6 | 16 / 10 |
| 3 | 0.4 (4.5) | 298 / 133 | 600 / 410 | 14 / 6 | 28 / 19 |
| 4 | 0.8 (6.5) | 350 / 172 | 900 / 650 | 17 / 8 | 43 / 31 |
| 5 | 6.8 (8.8) | 1351 / 861 | 1230 / 930 | 65 / 41 | 59 / 45 |
| 6 | 10.8 (11.0) | 2002 / 1414 | 1580 / 1240 | 96 / 68 | 75 / 59 |

### Fig. 4D, E: scanning against the DC target surface (15 min)

| DC surface | speed (µm/min) | T cells per DC per h, total / unique | paper | DCs per T cell per h, total / unique | paper |
|---|---|---|---|---|---|
| 8000 | 9.7 | 1229 / 982 | 1080 / 920 | 59 / 47 | 52 / 44 |
| 10000 | 10.0 | 1508 / 1137 | 1290 / 1060 | 72 / 54 | 61 / 51 |
| 12000 | 10.8 | 2002 / 1414 | 1580 / 1240 | 96 / 68 | 75 / 59 |
| 14000 | 11.6 | 2479 / 1687 | 1880 / 1450 | 119 / 81 | 90 / 69 |
| 16000 | 12.4 | 3009 / 1982 | 2030 / 1520 | 144 / 95 | 97 / 73 |
| 18000 | 13.1 | 3610 / 2294 | 2410 / 1770 | 173 / 110 | 115 / 85 |
| 20000 | 13.9 | 4261 / 2613 | 2530 / 1760 | 204 / 125 | 121 / 84 |
| 22000 | 14.3 | 4950 / 2905 | 2850 / 1940 | 237 / 139 | 137 / 93 |
| 24000 | 14.7 | 5679 / 3199 | 3230 / 2120 | 272 / 153 | 154 / 101 |

### Speed against μ_max: the two models (15 min)

| μ_max (10⁶, paper's units) | default model (µm/min) | exact centres (µm/min) | paper (µm/min) | unique T cells per DC per h, exact centres | paper |
|---|---|---|---|---|---|
| 0 | 0.4 | 0.4 | 0.4 | 133 | 20 |
| 1 | 0.4 | 0.5 | 0.6 | 139 | 45 |
| 2 | 0.4 | 2.1 | 2.3 | 278 | 200 |
| 3 | 0.4 | 4.0 | 4.5 | 485 | 410 |
| 4 | 0.8 | 5.7 | 6.5 | 702 | 650 |
| 5 | 6.8 | 7.5 | 8.8 | 938 | 930 |
| 6 | 10.8 | 9.4 | 11.0 | 1207 | 1240 |

### The text's "realistic" DC (surface 24 000, three times a sphere's)

| Observable | TissueSim | Paper (text) |
|---|---|---|
| T cells touching a DC at a time | 78 | 75 |
| Share of DC surface on T cells | 0.40 | 0.4 |
| T cells per DC per hour, total / unique | 5679 / 3199 | 3000 / 2000 |
| DCs per T cell per hour, total / unique | 272 / 153 | 150 / 100 |
