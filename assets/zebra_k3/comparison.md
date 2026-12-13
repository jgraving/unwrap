# Zebra analysis: current paper vs group predictors from the 3 nearest neighbors

The k = 3 column uses `UNWRAP_ZEBRA_NEIGHBOR_K=3` (experiment/zebra-k3-analysis at 946c5da).
GroupHeading, GroupAlignment, GroupDistance and NeighborSpeed are built from each
step's 3 nearest neighbors, using all of them when fewer than 3 are available
(none of the 5,862 steps has fewer). The steps, priors and sampler settings are
the same as the paper's: tune 2000, draws 2000, 4 chains, target_accept 0.95,
seed 42, PyMC on CPU.

The k = 3 fits were made on jake-MS-7977 and live in `~/zebra_k3/fit_cache`. The
paper column is taken from the committed outputs of
`notebooks/zebra_group_escape/zebra_group_escape.ipynb`, and its kappa
coefficients from the pinned fit `zebra_masked5m_M2.nc` (unwrap-data 56dfcfb).
The `GroupHeading` offset enters the mean of every model, so even "Approach only"
changes with k.

## Gates

| model | paper: div / max R-hat / min bulk ESS | k = 3: div / max R-hat / min bulk ESS | k = 3 wall time (s) |
|---|---|---|---|
| Approach only | 0 / 1.0019 / 2803 | 0 / 1.0025 / 3252 | 332 |
| Self | 0 / 1.0033 / 1454 | 0 / 1.0022 / 2025 | 463 |
| + neighbor speed | 0 / 1.0031 / 1477 | 0 / 1.0069 / 927 | 476 |
| + others' motion | 0 / 1.0053 / 1253 | 0 / 1.0028 / 1109 | 549 |
| + neighbor alignment | 0 / 1.0030 / 1026 | 0 / 1.0081 / 781 | 536 |

All gates pass: no divergences, no flagged parameters, R-hat ≤ 1.01 and bulk ESS ≥ 400.

## Leave-one-zebra-out (PSIS)

| model | paper elpd_loio (se) | paper Δ (se) | paper k > 0.7 | k = 3 elpd_loio (se) | k = 3 Δ (se) | k = 3 k > 0.7 |
|---|---|---|---|---|---|---|
| + neighbor alignment | −4038.25 (308.46) | 0 | none | −3024.90 (285.33) | 0 | 066-5, 074-7 |
| + others' motion | −4406.43 (290.23) | −368.17 (57.97) | none | −3366.44 (285.01) | −341.54 (53.82) | 066-5 |
| + neighbor speed | −4555.25 (299.65) | −517.00 (68.62) | 066-9 | −3537.82 (289.90) | −512.92 (74.52) | 066-5 |
| Self | −4782.87 (316.97) | −744.62 (117.66) | none | −3945.30 (314.40) | −920.41 (114.17) | none |
| Approach only | −5091.13 (322.86) | −1052.88 (143.44) | none | −4662.56 (323.05) | −1637.66 (156.44) | 083-8 |

The best k = 3 model beats the best paper model by about 1,013 ELPD. That matches
the kNN sweep (+1014 ± 108, 56 of 59 zebras better). The highest Pareto k values
for k = 3 are 0.79 ("+ neighbor alignment"), 0.89 ("Approach only"), 0.74 and 0.72.

## Ladder gains (`loio_steps`), Δ ± SE (zebras better)

| step | paper, all 59 | paper, without 066-9 (58) | k = 3, all 59 | k = 3, without 066-5, 074-7, 083-8 (56) |
|---|---|---|---|---|
| Approach only → Self | 308.3 ± 46.6 (51) | 295.2 ± 45.9 (50) | 717.3 ± 87.8 (53) | 692.4 ± 87.1 (50) |
| Self → + neighbor speed | 227.6 ± 68.9 (39) | 174.2 ± 47.0 (38) | 407.5 ± 63.4 (49) | 365.5 ± 61.8 (46) |
| + neighbor speed → + others' motion | 148.8 ± 30.7 (42) | 143.9 ± 30.6 (41) | 171.4 ± 31.9 (46) | 140.0 ± 28.6 (43) |
| + others' motion → + neighbor alignment | 368.2 ± 58.0 (49) | 335.5 ± 51.3 (48) | 341.5 ± 53.8 (54) | 292.3 ± 43.2 (51) |

Every step stays clearly positive. With k = 3 the speed steps roughly double, and
the alignment step is about the same size.

## Mean resultant length ("+ neighbor alignment"), 90% HDI

| approach | group alignment | paper | k = 3 |
|---|---|---|---|
| pre | 0.6 | 0.653 [0.611, 0.696] | 0.592 [0.548, 0.634] |
| pre | 0.8 | 0.728 [0.695, 0.766] | 0.657 [0.622, 0.694] |
| post | 0.6 | 0.722 [0.675, 0.769] | 0.753 [0.717, 0.790] |
| post | 0.8 | 0.822 [0.795, 0.851] | 0.818 [0.792, 0.843] |

## Approach decomposition at the neighbor direction (0°), density per radian

The "share" column is the fraction of the total effect.

| factor | paper mean [lo, hi] | paper share | k = 3 mean [lo, hi] | k = 3 share |
|---|---|---|---|---|
| Total | 0.433 [0.249, 0.615] | 1.000 | 0.916 [0.734, 1.132] | 1.000 |
| Direct | −0.261 [−0.437, −0.103] | −0.603 | −0.124 [−0.287, 0.042] | −0.135 |
| Indirect | 0.695 [0.475, 0.914] | 1.603 | 1.040 [0.808, 1.271] | 1.135 |
| Speed | 0.278 [0.114, 0.417] | 0.641 | 0.601 [0.425, 0.762] | 0.655 |
| Neighbor distance | 0.161 [0.082, 0.234] | 0.372 | 0.202 [0.143, 0.277] | 0.221 |
| Neighbor alignment | 0.256 [0.186, 0.325] | 0.590 | 0.237 [0.176, 0.285] | 0.259 |

| | paper | k = 3 |
|---|---|---|
| Density, pre-approach → post-approach | 0.714 → 1.147 | 0.770 → 1.687 |
| Direct effect, mediators at pre / post values | −0.121 / −0.401 | −0.131 / −0.117 |

With k = 3 the total effect is about twice as large. The direct effect shrinks,
and its interval now includes 0.

## Kappa coefficients of "+ neighbor alignment" (posterior mean, 90% HDI)

| coefficient | paper | k = 3 |
|---|---|---|
| Intercept | 1.827 [1.602, 2.050] | 2.014 [1.823, 2.218] |
| Approach | −0.449 [−0.676, −0.216] | −0.269 [−0.464, −0.063] |
| SpeedSq | −0.523 [−0.693, −0.346] | −0.496 [−0.680, −0.335] |
| SpeedZ | −0.110 [−0.331, 0.115] | −0.219 [−0.443, 0.003] |
| NeighborSpeedZ | 0.892 [0.672, 1.103] | 1.281 [1.117, 1.431] |
| DistanceZ | −0.392 [−0.483, −0.302] | −0.332 [−0.409, −0.252] |
| AlignmentZ | 0.569 [0.474, 0.662] | 0.488 [0.420, 0.555] |
| Approach:SpeedSq | 0.502 [0.311, 0.679] | 0.336 [0.161, 0.522] |
| Approach:SpeedZ | 0.419 [0.187, 0.677] | 0.530 [0.286, 0.787] |
| Approach:NeighborSpeedZ | −0.856 [−1.105, −0.622] | −0.698 [−0.883, −0.498] |
| Approach:DistanceZ | 0.145 [0.045, 0.246] | −0.156 [−0.253, −0.063] |
| Approach:AlignmentZ | 0.286 [0.175, 0.393] | 0.254 [0.166, 0.343] |

The predictors are standardized within each table, so the z-coefficients are per
standard deviation of that table's own predictor. The k = 3 alignment
distribution piles up near 1 (composite panels i, k and l).

One sign changes: Approach:DistanceZ goes from +0.145 to −0.156.

## Notes

- Notebook cell 3 failed only on its version printout (PackageNotFoundError:
  `unwrap-circular` has no package metadata in this editable install). All later
  cells ran, and every fit was a cache hit.
- The composites (`zebra_publication.*`) draw their text as Arial glyph outlines,
  so `pdffonts` lists no fonts. The provenance JSON records Arial.TTF and
  Arialbd.TTF. The notebook PDFs embed only ArialMT and Arial-BoldMT.
