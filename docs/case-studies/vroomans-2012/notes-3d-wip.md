# 3D Vroomans 2012 (Fig. 5) — first attempt, not validated

Project: vroomans-2012-3d-rare.yaml (100 µm cube, 5000 T cells, 27 DCs on a 3×3×3 grid with the
central one secreting, 3000 rods; the paper's 3D parameters: μp 30, Δt 50 s, R_obst 20,
R_max 100, p 5, d 0.2, D 5, T 5, λ 10). Speed: ~3 MCS/s alone, ~1.5 MCS/s four at a time.

Measured (seed 1, between 400 and 1000 MCS; vroomans_2012 runner with --tracks):

| Setting | 10-s-step speed (µm/min) | 10-min net displacement (µm) | T-cell exits after 00:00 |
|---|---|---|---|
| no connectivity, 26-neighbour copies | 5.0 | 34.3 | 4681 in ~1060 MCS |
| no connectivity, face copies | 4.9 | 33.5 | 4836 in ~1150 MCS |
| connectivity strict, 26-neighbour copies | 0.9 | 1.9 | 0 |
| connectivity strict, face copies | 1.6 | 5.2 | 0 |

Fragmentation of T cells at 600 MCS (examples/connectivity_3d.rs): no constraint 2046 face-split /
220 26-split; with the exemption 58 26-split; strict 0.

Open problems before Fig. 5C can be run:
* Without the constraint almost every T cell "exits" within ~20 min, far faster than the paper's
  flow (search times of 40–50 h). Probably an artefact (fragments or entry blocks overwriting
  cells), not yet traced.
* With strict connectivity the packed T cells barely move, and none leave.
* The runs need a machine that stays up for many hours; the cloud container stops when the
  session goes idle (the 30-min runs were cut at ~1000 MCS).
