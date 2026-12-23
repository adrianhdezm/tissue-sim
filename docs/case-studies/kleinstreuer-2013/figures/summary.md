# Kleinstreuer et al. (2013): summary of the runs

## Fig. 2: the seven fields at about 5000 MCS

| Field | ours: lowest | ours: highest | paper: lowest | paper: highest |
|---|---|---|---|---|
| vegf_ext | 1.36e-07 | 0.4 | 1.48e-06 | 0.371 |
| vegf_sol | 0.00364 | 0.523 | 0.00544 | 0.563 |
| ccl2 | 6.67e-06 | 0.305 | 6.21e-06 | 0.35 |
| cxcl10 | 7.41e-06 | 0.198 | — | 0.225 |
| sol_flt1 | 0.0418 | 0.108 | — | 0.113 |
| protease | 6.72e-08 | 0.496 | — | 0.496 |
| tie2 | 4.51e-08 | 0.205 | — | 0.21 |

## Fig. 1: the plexus over time, ours and the paper's panels digitised

At 0 MCS the seeding is 625 separate cells, which is not a network; the skeleton measures start at 500.

| MCS | vessels % (ours) | vessels % (paper) | length mm (ours) | length mm (paper) | junctions (ours) | junctions (paper) | lacunarity (ours) | lacunarity (paper) |
|---|---|---|---|---|---|---|---|---|
| 500 | 37.9 | 38.8 | 4.08 | 6.55 | 40 | 68 | 0.486 | 0.502 |
| 1000 | 43.1 | 44.6 | 5.14 | 6.74 | 60 | 70 | 0.435 | 0.456 |
| 3000 | 50.8 | 50.6 | 6.18 | 6.99 | 75 | 70 | 0.382 | 0.411 |
| 10000 | 54.9 | 51.9 | 5.73 | 6.79 | 82 | 63 | 0.367 | 0.406 |

## Fig. 8B: AngioTool measures at 10 000 MCS

Ours, mean ± sd over the seeds run, beside the paper's 30 runs.

| Measure | control (ours) | control (paper) | 5HPP-33 low (4.44 µM) (ours) | 5HPP-33 low (4.44 µM) (paper) | 5HPP-33 high (40 µM) (ours) | 5HPP-33 high (40 µM) (paper) |
|---|---|---|---|---|---|---|
| Explant area | 0.331 ± 0.0064 | 1.39 ± 0.051 | 0.333 ± 0.0066 | 1.28 ± 0.059 | 0.461 ± 0.021 | 1.61 ± 0.11 |
| Vessels area | 0.183 ± 0.0037 | 0.799 ± 0.032 | 0.178 ± 0.0041 | 0.8 ± 0.035 | 0.117 ± 0.0016 | 0.46 ± 0.027 |
| Vessels percentage area | 55.1 ± 1.3 | 57.5 ± 1.8 | 53.4 ± 1.3 | 62.3 ± 1.4 | 25.5 ± 1.2 | 28.7 ± 2.1 |
| Total number of junctions | 79.2 ± 6.9 | 51.4 ± 8.2 | 81.1 ± 7.9 | 64.4 ± 6.5 | 6.3 ± 2.6 | 65.8 ± 11 |
| Junctions density | 239 ± 20 | 37 ± 5.8 | 243 ± 23 | 50.2 ± 5 | 13.7 ± 5.7 | 41.1 ± 7.6 |
| Total vessels length | 6.01 ± 0.25 | 12.8 ± 0.79 | 6.11 ± 0.32 | 13.4 ± 0.67 | 0.853 ± 0.14 | 14.3 ± 0.85 |
| Average vessels length | 3.44 ± 1.8 | 6.2 ± 3.7 | 1.97 ± 1.4 | 8.37 ± 4 | 0.00363 ± 0.00075 | 0.253 ± 0.052 |
| Total number of end points | 40.2 ± 5.2 | 21.7 ± 5.3 | 40.7 ± 5.8 | 14 ± 2.9 | 75.6 ± 11 | 160 ± 17 |
| Number of vessel segments | 2.23 ± 1.1 | — | 4.13 ± 2 | — | 237 ± 14 | — |
| Average lacunarity | 0.355 ± 0.021 | 0.0878 ± 0.0095 | 0.372 ± 0.022 | 0.0658 ± 0.0074 | 0.741 ± 0.072 | 0.251 ± 0.04 |

## The lattice and the coupling: the control at 10 000 MCS

| Variant | vessels % area | junctions | end points | segments | average lacunarity |
|---|---|---|---|---|---|
| hexagonal (n = 30) | 55.1 | 79 | 40 | 2.2 | 0.355 |
| square (n = 5) | 63.5 | 92 | 43 | 3.4 | 0.313 |
| no coupling (n = 30) | 57.4 | 92 | 37 | 2.0 | 0.326 |
| paper (n = 30) | 57.5 | 51 | 22 | ~2 | 0.088 |

## The coupling terms

Mean and highest VEGF165, against the 0.371 at the end of the article's Fig. 2 colour bar.

| Run | at 1500 MCS: mean | highest | at 10 000 MCS: mean | highest |
|---|---|---|---|---|
| the model (coupled, sources once per MCS) | 0.0493 | 0.351 | 0.0598 | 0.325 |
| no coupling | 0.0913 | 0.469 | 0.117 | 0.544 |
| coupled, sources on every solver step | 2.67e+45 | 2.15e+48 | — | — |

