# Zebra analysis: log1p predictors and quadratic speed vs log-scale predictors and linear speed (jgraving/unwrap#485)

**Old** is the analysis on main: `zebra_masked5m_k3_M0..M4` (unwrap-data 10b10ab). Own speed and neighbor distance are standardized on log1p, own speed enters as a quadratic (`SpeedZ` + `SpeedSq`, each with its approach interaction), and neighbor speed is the arithmetic mean of the 3 nearest neighbors' speeds.

**New** is this branch: `zebra_masked5m_k3_log_lin_M0..M4` (unwrap-fits f71a592). Own speed and neighbor distance are standardized on log, own speed enters as a straight line (no `SpeedSq`), and neighbor speed is the shifted geometric mean `exp(mean(log((d + 0.05 m) / dt)))` over the 3 nearest neighbors, standardized on log.

Unchanged between the two: the steps (5,862 from 59 zebras), the other predictors, the priors, the sampler settings (tune 2,000, draws 2,000, 4 chains, target_accept 0.95, PyMC on CPU) and seed 42.

Two sensitivity columns sit beside the new fit:

- **quadratic**: the new predictors with `SpeedSq` and `Approach:SpeedSq` put back (`zebra_masked5m_k3_log_lin_Q*`).
- **0.1 m shift**: the new model with the neighbor-displacement shift doubled (`zebra_masked5m_k3_log_lin_shift0p1_M2`).

All columns were computed with the same code (`posthoc` defaults) on machine 161. The old column reproduces `assets/zebra_k3/comparison.md` exactly.

## Predictors

| predictor | correlation, new vs old | new range (standardized) |
|---|---|---|
| SpeedZ | 0.931 | −4.33 to 1.79 |
| DistanceZ | 0.998 | −2.46 to 3.51 |
| NeighborSpeedZ | 0.932 | −3.98 to 1.69 |

The step table still has `SpeedSq` (−0.71 to 12.58 on the log scale), but only the quadratic variants use it.

14 steps have SpeedZ < −3 and 252 have SpeedZ < −2; 245 of the 252 are before the approach, all at most 0.06 m/s. They do not drive the fits, checked on the log-scale quadratic fits:

- Their step-level PSIS Pareto k is at most 0.39 for SpeedZ < −3.
- For SpeedZ < −2 it is at most 0.79 ("Self" only; 0.53 in "+ neighbor alignment").
- Their mean k is close to the other steps': 0.02–0.04 against 0.01–0.03 for SpeedZ < −3, and below the other steps' for SpeedZ < −2.

## Gates

| model | old: div / max R-hat / min bulk ESS | new: div / max R-hat / min bulk ESS | quadratic: div / max R-hat / min bulk ESS |
|---|---|---|---|
| Approach only | 0 / 1.0025 / 3252 | 0 / 1.0024 / 3348 | — |
| Self | 0 / 1.0022 / 2025 | 0 / 1.0025 / 2591 | 0 / 1.0021 / 2405 |
| + neighbor speed | 0 / 1.0069 / 927 | 0 / 1.0058 / 1638 | — |
| + others' motion | 0 / 1.0028 / 1109 | 0 / 1.0025 / 2027 | 0 / 1.0025 / 1874 |
| + neighbor alignment | 0 / 1.0081 / 781 | 0 / 1.0038 / 1327 | 0 / 1.0032 / 1478 |

0.1 m shift: 0 / 1.0030 / 1589. The correlated-steps refits of the new "+ neighbor alignment" model are 0 / 1.0034 / 1025 (every second 5 m step) and 0 / 1.0066 / 923 (2 m steps).

All gates pass: no divergences, no flagged parameters, R-hat ≤ 1.01 and bulk ESS ≥ 400.

## Leave-one-zebra-out (PSIS)

| model | old elpd_loio (se) | old Δ (se) | old k > 0.7 | new elpd_loio (se) | new Δ (se) | new k > 0.7 |
|---|---|---|---|---|---|---|
| + neighbor alignment | −3,024.90 (285.33) | 0.00 (0.00) | 066-5, 074-7 | −3,015.83 (284.66) | 0.00 (0.00) | none |
| + others' motion | −3,366.44 (285.01) | −341.54 (53.82) | 066-5 | −3,356.87 (283.17) | −341.04 (50.23) | none |
| + neighbor speed | −3,537.82 (289.90) | −512.92 (74.52) | 066-5 | −3,531.34 (286.35) | −515.51 (79.89) | none |
| Self | −3,945.30 (314.40) | −920.41 (114.17) | none | −3,944.52 (312.56) | −928.69 (114.95) | 083-8 |
| Approach only | −4,662.56 (323.05) | −1,637.66 (156.44) | 083-8 | −4,662.54 (323.06) | −1,646.71 (155.92) | 083-8 |

Highest Pareto k per model, old → new: Approach only 0.89 → 0.99, Self 0.65 → 0.88, + neighbor speed 0.74 → 0.54, + others' motion 0.72 → 0.47, + neighbor alignment 0.79 → 0.56.

## Ladder gains (`loio_steps`), Δ ± SE (zebras better)

| step | old, all 59 | old, without 066-5, 074-7, 083-8 (56) | new, all 59 | new, without 083-8 (58) |
|---|---|---|---|---|
| Approach only → Self | 717.3 ± 87.8 (53) | 692.4 ± 87.1 (50) | 718.0 ± 85.8 (54) | 714.3 ± 85.4 (53) |
| Self → + neighbor speed | 407.5 ± 63.4 (49) | 365.5 ± 61.8 (46) | 413.2 ± 57.6 (49) | 392.4 ± 55.9 (48) |
| + neighbor speed → + others' motion | 171.4 ± 31.9 (46) | 140.0 ± 28.6 (43) | 174.5 ± 37.9 (44) | 163.5 ± 37.0 (43) |
| + others' motion → + neighbor alignment | 341.5 ± 53.8 (54) | 292.3 ± 43.2 (51) | 341.0 ± 50.2 (55) | 336.4 ± 50.2 (54) |

## Mean resultant length ("+ neighbor alignment"), 90% HDI

| approach | group alignment | old | new | quadratic | 0.1 m shift |
|---|---|---|---|---|---|
| pre | 0.6 | 0.592 [0.548, 0.634] | 0.588 [0.544, 0.633] | 0.590 [0.546, 0.631] | 0.589 [0.548, 0.632] |
| pre | 0.8 | 0.657 [0.622, 0.694] | 0.653 [0.617, 0.691] | 0.654 [0.620, 0.691] | 0.654 [0.620, 0.691] |
| post | 0.6 | 0.753 [0.717, 0.790] | 0.744 [0.708, 0.782] | 0.745 [0.707, 0.782] | 0.745 [0.710, 0.785] |
| post | 0.8 | 0.818 [0.792, 0.843] | 0.810 [0.784, 0.835] | 0.811 [0.783, 0.835] | 0.810 [0.784, 0.837] |

## Approach decomposition at the neighbor direction (0°), density per radian

| factor | old mean [lo, hi] | old share | new mean [lo, hi] | new share | quadratic | 0.1 m shift |
|---|---|---|---|---|---|---|
| Direct | −0.124 [−0.287, 0.042] | −0.135 | −0.165 [−0.272, −0.045] | −0.179 | −0.129 [−0.274, 0.003] | −0.164 [−0.270, −0.041] |
| Speed | 0.601 [0.425, 0.762] | 0.655 | 0.640 [0.504, 0.753] | 0.696 | 0.607 [0.470, 0.742] | 0.639 [0.490, 0.743] |
| Neighbor distance | 0.202 [0.143, 0.277] | 0.221 | 0.200 [0.126, 0.268] | 0.217 | 0.202 [0.131, 0.269] | 0.204 [0.133, 0.268] |
| Neighbor alignment | 0.237 [0.176, 0.285] | 0.259 | 0.245 [0.185, 0.291] | 0.266 | 0.240 [0.178, 0.282] | 0.243 [0.195, 0.295] |
| Total | 0.916 [0.734, 1.132] | 1.000 | 0.920 [0.727, 1.153] | 1.000 | 0.921 [0.682, 1.134] | 0.922 [0.696, 1.120] |
| Indirect | 1.040 [0.808, 1.271] | 1.135 | 1.085 [0.899, 1.284] | 1.179 | 1.050 [0.826, 1.243] | 1.086 [0.858, 1.249] |

| | old | new | quadratic | 0.1 m shift |
|---|---|---|---|---|
| Density, pre-approach → post-approach | 0.770 → 1.687 | 0.786 → 1.706 | 0.782 → 1.703 | 0.783 → 1.705 |
| Direct effect, mediators at pre / post values | −0.131 / −0.117 | −0.149 / −0.181 | −0.154 / −0.104 | — |

## Kappa coefficients of "+ neighbor alignment" (posterior mean, 90% HDI)

| coefficient | old | new | quadratic | 0.1 m shift |
|---|---|---|---|---|
| Intercept | 2.014 [1.823, 2.218] | 2.093 [1.977, 2.212] | 2.057 [1.921, 2.190] | 2.096 [1.974, 2.212] |
| Approach | −0.269 [−0.464, −0.063] | −0.421 [−0.551, −0.294] | −0.373 [−0.521, −0.227] | −0.424 [−0.554, −0.291] |
| SpeedSq | −0.496 [−0.679, −0.334] | — | −0.064 [−0.167, 0.045] | — |
| SpeedZ | −0.219 [−0.443, 0.003] | 0.314 [0.242, 0.389] | 0.242 [0.106, 0.387] | 0.282 [0.207, 0.356] |
| NeighborSpeedZ | 1.281 [1.117, 1.430] | 0.703 [0.604, 0.800] | 0.706 [0.604, 0.804] | 0.729 [0.621, 0.828] |
| DistanceZ | −0.332 [−0.409, −0.252] | −0.318 [−0.402, −0.237] | −0.317 [−0.399, −0.238] | −0.322 [−0.405, −0.242] |
| AlignmentZ | 0.488 [0.420, 0.555] | 0.509 [0.439, 0.580] | 0.509 [0.438, 0.577] | 0.509 [0.440, 0.577] |
| Approach:SpeedSq | 0.336 [0.161, 0.523] | — | 0.143 [−0.007, 0.273] | — |
| Approach:SpeedZ | 0.530 [0.286, 0.787] | 0.156 [0.026, 0.286] | 0.237 [0.062, 0.413] | 0.163 [0.035, 0.300] |
| Approach:NeighborSpeedZ | −0.698 [−0.881, −0.496] | −0.186 [−0.333, −0.042] | −0.209 [−0.359, −0.060] | −0.191 [−0.344, −0.040] |
| Approach:DistanceZ | −0.156 [−0.253, −0.063] | −0.143 [−0.243, −0.047] | −0.156 [−0.258, −0.061] | −0.141 [−0.239, −0.046] |
| Approach:AlignmentZ | 0.254 [0.167, 0.344] | 0.257 [0.166, 0.351] | 0.255 [0.162, 0.343] | 0.255 [0.167, 0.349] |

## Quadratic vs linear own speed

PSIS LOIO, quadratic minus linear, Δ ± SE (zebras the quadratic predicts better):

| model | old (log1p) | first log-scale fits (`_log` vs `_log_L*`) | final log-scale fits (`_log_lin_Q*` vs `_log_lin_M*`) |
|---|---|---|---|
| Self | +25.9 ± 17.0 (31) | −3.5 ± 4.4 (38) | −3.5 ± 4.4 (38) |
| + others' motion | +53.7 ± 19.7 (40) | −1.4 ± 2.2 (31) | −1.4 ± 2.3 (36) |
| + neighbor alignment | +24.8 ± 13.2 (34) | −1.0 ± 2.4 (34) | −1.8 ± 2.5 (32) |

With log1p predictors the straight line and the quadratic gave different decompositions:

- straight line: direct −0.509 [−0.702, −0.318], speed 0.967;
- quadratic: direct −0.124 [−0.287, 0.042].

On the log scale they agree:

- straight line (the new model): total 0.920, speed 0.640, direct −0.165 [−0.272, −0.045];
- quadratic: total 0.921, speed 0.607, direct −0.129 [−0.274, 0.003].

The coefficient on SpeedSq is near 0. So own speed is now a straight line, and the quadratic is kept as a sensitivity variant (`assets/zebra-group/quadratic_speed_decomposition.json`).

## Neighbor-displacement shift: 0.05 m vs 0.1 m

`zebra_masked5m_k3_log_lin_shift0p1_M2` ("+ neighbor alignment", `UNWRAP_ZEBRA_NEIGHBOR_SHIFT_M=0.1`):

- Every kappa coefficient moves by at most 0.033 and stays inside the 0.05 m fit's 90% HDI. The largest change is SpeedZ, 0.314 → 0.282.
- The decomposition and the resultant lengths change in the third decimal (tables above).

## Notebook text

| quantity | old | new |
|---|---|---|
| Alignment range, rise in mean resultant length, pre / post | 0.37–0.44 / 0.19–0.32 | 0.37–0.46 / 0.19–0.38 |
| 0.1 → 1 m/s before the approach | 0.11–0.14 | 0.12–0.16 |
| Post − pre resultant length at the same alignment | about 0.16 | about 0.15 |
| PPC concentration, median gap pre / post | 0.027 / 0.005 | 0.018 / 0.004 |
| Zebra-periods inside the 90% predictive HDI | 100 of 102 | 100 of 102 |
| Alignment thirds inside (PPC panel f) | 86% | 87% |
| Speed share of the total approach effect | about two thirds | about 70% |
| PPC direction numbers (5.8°, −35.5°, −44.6°) | observed data | unchanged |

## Numbers for the paper

| quantity | old (log1p, quadratic) | new (log scale, linear speed) |
|---|---|---|
| Pearson correlation of SpeedZ and NeighborSpeedZ, all 5,862 steps | 0.93 | 0.81 |
| the same, pre-approach / post-approach | 0.67 / 0.94 | 0.59 / 0.86 |
| Alignment PPC bins (panel a, 8 per period) outside their 90% interval, pre / post | 4 / 2 | 3 / 2 |

The composite caption used to hard-code "correlation 0.91 over all steps". It is now computed from the step table (`figures.group_caption`) and reads 0.81.

The k-neighbor sweep was not rerun on the log predictors. These figures still come from the log1p fits (`zebra_group_escape/knn_sweep.py`, `assets/zebra_knn/`):

- k = 3 against all neighbors: +1,014 ± 108 ELPD.
- The all-neighbor decomposition: total +0.43, direct −0.26.
