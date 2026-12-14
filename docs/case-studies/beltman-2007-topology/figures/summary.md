# Beltman et al. (2007, J. Exp. Med.): numbers against the paper

## Fig. 2A: motility against the update time Δt

| Δt (s) | Mean 3D speed (µm/min) | M (µm²/min, MSD 10–25 min) | Paper M | Persistence time (min) |
|---|---|---|---|---|
| 5 | 11.9 | 37 | ≈ 3 | 0.8 |
| 10 | 10.7 | 46 | ≈ 4 | 1.2 |
| 15 | 9.9 | 55 | ≈ 55 | 1.7 |
| 20 | 9.4 | 65 | ≈ 102 | 2.2 |

Paper: realistic M = 50–100 µm²/min and persistence times of ~2 min for Δt = 15–20 s.

## Fig. 3: T-cell streams against network density

| Run | Mean speed (µm/min) | Displacement at 10 min (µm) | Angle at 0.8–1.5 diameters (°) | Angle beyond 5 diameters (°) | Angle within 2 min (°) | Angle after 15 min (°) |
|---|---|---|---|---|---|---|
| no rods, 220 DCs, μ_max = 4000 | 8.8 | 58 | 51 | 65 | 48 | 75 |
| 1000 rods, 195 DCs, μ_max = 4500 | 8.1 | 51 | 78 | 90 | 67 | 87 |
| 3000 rods, 145 DCs, μ_max = 6000 | 9.4 | 53 | 82 | 90 | 71 | 87 |

Paper (Fig. 3A-B): far-apart angles ≈ 90° (3000 rods), ≈ 65° (1000 rods), ≈ 38° (no rods); nearby cells < 90° and correlated up to ~2 min with the default network.

## Fig. 4A: contacts

* 131335 complete contacts in 40 min; mean 1.45 min (paper 1.3 min), 2.13 min over those > 1 min (paper 1.9), longest 11.3 min (paper ≲ 10 min).
* 13% last one 10-s sample.

## Fig. 4B-E: scanning rates (first 15 min)

| μ_max | Mean speed (µm/min) | DCs per T cell per h (total / unique) | T cells per DC per h (total / unique) |
|---|---|---|---|
| 0 | 0.4 | 11 / 7 | 235 / 138 |
| 1000 | 0.5 | 12 / 7 | 255 / 144 |
| 2000 | 2.1 | 22 / 14 | 468 / 283 |
| 3000 | 4.0 | 35 / 23 | 730 / 489 |
| 4000 | 5.7 | 46 / 33 | 969 / 696 |
| 5000 | 7.5 | 59 / 45 | 1239 / 939 |
| 6000 | 9.5 | 73 / 59 | 1532 / 1223 |

| Target P | Measured DC surface | DCs per T cell per h (total / unique) | T cells per DC per h (total / unique) |
|---|---|---|---|
| 6000 | 10727 | 53 / 45 | 1103 / 947 |
| 9000 | 10495 | 57 / 47 | 1181 / 989 |
| 12000 | 12337 | 73 / 59 | 1532 / 1223 |
| 15000 | 15196 | 96 / 74 | 2003 / 1537 |
| 18000 | 18104 | 121 / 90 | 2530 / 1884 |
| 21000 | 21054 | 150 / 108 | 3138 / 2248 |
| 24000 | 24026 | 181 / 124 | 3781 / 2580 |
| 30000 | 30004 | 251 / 154 | 5238 / 3208 |

Paper, default: a DC scans 3000 T cells per hour (2000 unique) and is in contact with 75 at a time; a T cell scans 150 DCs per hour (100 unique). Rates grow with the T-cell velocity and the DC surface.

* Default, 40 min: 35 T cells in contact with a DC at any time (paper 75).

* Target surface 24 000, 15 min: 67 T cells in contact with a DC at any time.

## Fig. 5 and Fig. S2: velocity fluctuations

* 3D speed over 10-s steps: mean 9.4 µm/min, 5th–95th percentile 3.3–16.9, max 63 (paper: 0–25 µm/min).

## Calibration: extensions only against extensions and retractions

* Extensions only (the literal Eq. 2): mean speed 3.8 µm/min, displacement after 10 min 20 µm.
* With retractions (default): 9.5 µm/min, 53 µm.

