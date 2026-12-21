# Belousov et al. (2024): measured values

## Fig. 2 (Ising chain)
χ² p values against the exact distribution: CT 0.966 (paper 0.966), MA 0.870 (0.986), DT 0.845 (0.997).
## Fig. 3
| t (min) | score, TissueSim | paper simulation | experiment |
|---|---|---|---|
| 10 | 0.112 ± 0.038 | 0.137 | 0.292 |
| 30 | 0.235 ± 0.038 | 0.316 | 0.319 |
| 60 | 0.422 ± 0.033 | 0.450 | 0.370 |
| 100 | 0.590 ± 0.026 | 0.591 | 0.560 |
| 200 | 0.800 ± 0.014 | 0.780 | 0.795 |
| 300 | 0.859 ± 0.013 | 0.853 | 0.878 |
| 480 | 0.926 ± 0.008 | 0.921 | 0.938 |

RMS difference over 0–480 min: 0.024 from the paper's simulation, 0.044 from the experiment (20–480 min).

| t (min) | AR EPI | paper sim | AR PrE | paper sim |
|---|---|---|---|---|
| 0 | 0.633 | 0.643 | 0.645 | 0.644 |
| 100 | 0.669 | 0.673 | 0.570 | 0.563 |
| 200 | 0.652 | 0.646 | 0.506 | 0.508 |
| 400 | 0.608 | 0.612 | 0.462 | 0.485 |
| 600 | 0.612 | 0.624 | 0.494 | 0.520 |
| 750 | 0.633 | 0.637 | 0.524 | 0.555 |

## Fig. 4

| curve | s(480), TissueSim | paper |
|---|---|---|
| fig4b g=0 | 0.052 | 0.238 |
| fig4b g=0.4 | 0.363 | 0.679 |
| fig4b g=0.8 | 0.652 | 0.825 |
| fig4b g=1.2 | 0.757 | 0.884 |
| fig4b g=1.6 | 0.832 | 0.924 |
| fig4c phi-2 | 0.542 | 0.599 |
| fig4c phi-4 | 0.813 | 0.809 |
| fig4c phi-6 | 0.894 | 0.896 |
| fig4c phi-8 | 0.910 | 0.938 |
| fig4c Te0.1 | 0.071 | 0.307 |
| fig4c Te1 | 0.568 | 0.595 |
| fig4c Te3 | 0.941 | 0.879 |
| fig4c Te5 | 0.995 | 0.980 |

Fig. 4(a) inset, s(480) by δα: -1.9: 0.830, -1.0: 0.902, -0.5: 0.916, +0.5: 0.924, +1.0: 0.923, +1.9: 0.906 (paper: 0.855 at −1.9 to 0.91 at 1)

## No growth: the frozen plateau

| reading | runs | gain at 30 min | gain at 200 min |
|---|---|---|---|
| as used: paper connectivity test, cycles continued | 48 | 0.149 | 0.157 ± 0.011 |
| strict box connectivity check | 48 | 0.150 | 0.161 ± 0.011 |
| division volumes drawn afresh at t = 0 | 48 | 0.137 | 0.145 ± 0.018 |
| λ = κ instead of κ/2 | 48 | 0.166 | 0.179 ± 0.011 |
| aggregate grown at 1× rate (4× used) | 24 | 0.116 | 0.119 ± 0.012 |
| aggregate grown at 16× rate | 24 | 0.189 | 0.199 ± 0.017 |
| paper | – | 0.224 | 0.238 |

## Fig. S2(b): fit of the action rates

| rank | α0, αEPI, αPrE | RMS vs experiment |
|---|---|---|
| 1 | 3.18, 1.52, 2.59 | 0.075 |
| 2 | 3.09, 1.17, 3.28 | 0.076 |
| 3 | 2.98, 3.25, 2.23 | 0.076 |
| 4 | 3.35, 2.6, 2.3 | 0.077 |
| 5 | 1.9, 2.64, 3.57 | 0.078 |

