# Locust order and density: wider concentration priors

Same 23,740 steps, samplers and seed (123) as the current fits. Intervals are 90% HDIs. Nothing pinned or in the paper was changed.

| Prior | Current | New |
|---|---|---|
| Concentration slopes, order and density | Normal(0, 0.6) | Normal(0, 2) |
| Concentration interaction | Normal(0, 0.4) | Normal(0, 2) |
| Between-locust SD of the concentration intercept | Normal(inverse_softplus(1), 0.3), positive | HalfNormal(2) |

'final' is density x order with the published fit's sampler; the other rows use nutpie.

## Sampling (limits: 0 divergences, R-hat 1.01, ESS 400)

| Fit | | Divergences | Max R-hat (parameter) | Min bulk ESS | Min tail ESS | Passed |
|---|---|---|---|---|---|---|
| Intercept-only | current | 0 | 1.0081 (kappa_1\|animal_id[263]) | 1513 | 855 | yes |
| Intercept-only | new | 0 | 1.0077 (kappa_1\|animal_id_offset[124]) | 1222 | 632 | yes |
| Density | current | 0 | 1.0070 (kappa_1\|animal_id[10]) | 1522 | 962 | yes |
| Density | new | 0 | 1.0062 (kappa_1\|animal_id_offset[245]) | 1414 | 883 | yes |
| Order | current | 0 | 1.0067 (kappa_1\|animal_id_offset[431]) | 1475 | 723 | yes |
| Order | new | 0 | 1.0069 (kappa_1\|animal_id_offset[268]) | 1121 | 652 | yes |
| Density + Order | current | 0 | 1.0079 (kappa_1\|animal_id_offset[316]) | 1563 | 616 | yes |
| Density + Order | new | 0 | 1.0065 (kappa_1\|animal_id[83]) | 1132 | 709 | yes |
| Density × Order | current | 0 | 1.0071 (kappa_1\|animal_id_offset[184]) | 1673 | 989 | yes |
| Density × Order | new | 0 | 1.0080 (kappa_1\|animal_id[3]) | 1253 | 972 | yes |
| final | current | 0 | 1.0073 (kappa_t_order) | 601 | 1260 | yes |
| final | new | 0 | 1.0108 (kappa_Intercept) | 456 | 895 | NO |

The new 'final' fit fails on R-hat (kappa_Intercept). It was not rerun, and its estimates are left out below.

## Estimates

| Fit | Term | Current | New |
|---|---|---|---|
| Intercept-only | kappa_Intercept | 0.642 [0.438, 0.854] | 0.603 [0.377, 0.832] |
| Intercept-only | kappa_1\|animal_id_sigma | 2.539 [2.384, 2.713] | 2.861 [2.641, 3.087] |
| Density | t_density | -0.064 [-0.087, -0.044] | -0.064 [-0.085, -0.043] |
| Density | kappa_Intercept | 0.524 [0.313, 0.740] | 0.462 [0.230, 0.703] |
| Density | kappa_t_density | 0.719 [0.421, 1.032] | 0.813 [0.424, 1.140] |
| Density | kappa_1\|animal_id_sigma | 2.496 [2.325, 2.665] | 2.806 [2.565, 3.016] |
| Order | t_order | 0.023 [-0.003, 0.051] | 0.025 [-0.003, 0.053] |
| Order | kappa_Intercept | 0.523 [0.367, 0.704] | 0.472 [0.286, 0.659] |
| Order | kappa_t_order | 2.485 [2.215, 2.721] | 2.713 [2.411, 2.991] |
| Order | kappa_1\|animal_id_sigma | 1.961 [1.821, 2.093] | 2.127 [1.953, 2.296] |
| Density + Order | t_density | -0.063 [-0.084, -0.041] | -0.063 [-0.084, -0.043] |
| Density + Order | t_order | 0.033 [0.006, 0.060] | 0.034 [0.007, 0.063] |
| Density + Order | kappa_Intercept | 0.429 [0.258, 0.607] | 0.372 [0.177, 0.553] |
| Density + Order | kappa_t_density | 0.578 [0.311, 0.820] | 0.618 [0.343, 0.910] |
| Density + Order | kappa_t_order | 2.434 [2.194, 2.683] | 2.659 [2.367, 2.939] |
| Density + Order | kappa_1\|animal_id_sigma | 1.937 [1.795, 2.076] | 2.096 [1.932, 2.276] |
| Density × Order | t_density | -0.169 [-0.196, -0.143] | -0.170 [-0.197, -0.144] |
| Density × Order | t_order | -0.013 [-0.041, 0.012] | -0.012 [-0.036, 0.015] |
| Density × Order | t_density:t_order | 0.230 [0.189, 0.269] | 0.231 [0.193, 0.270] |
| Density × Order | kappa_Intercept | 0.416 [0.251, 0.595] | 0.355 [0.168, 0.550] |
| Density × Order | kappa_t_density | 0.503 [0.272, 0.763] | 0.517 [0.238, 0.800] |
| Density × Order | kappa_t_order | 2.373 [2.108, 2.619] | 2.567 [2.294, 2.862] |
| Density × Order | kappa_t_density:t_order | 0.678 [0.316, 0.998] | 0.884 [0.469, 1.321] |
| Density × Order | kappa_1\|animal_id_sigma | 1.922 [1.784, 2.062] | 2.083 [1.915, 2.243] |
| final | t_density | -0.169 [-0.196, -0.141] | failed sampling checks |
| final | t_order | -0.013 [-0.040, 0.012] | failed sampling checks |
| final | t_density:t_order | 0.230 [0.189, 0.271] | failed sampling checks |
| final | kappa_Intercept | 0.428 [0.257, 0.599] | failed sampling checks |
| final | kappa_t_density | 0.487 [0.238, 0.740] | failed sampling checks |
| final | kappa_t_order | 2.390 [2.125, 2.645] | failed sampling checks |
| final | kappa_t_density:t_order | 0.676 [0.324, 0.995] | failed sampling checks |
| final | kappa_1\|animal_id_sigma | 1.917 [1.778, 2.053] | failed sampling checks |

## Share of between-locust variance explained (1 - sigma^2 / sigma0^2, against intercept-only)

| Fit | Current | New |
|---|---|---|
| Order | 0.40 [0.28, 0.51] | 0.44 [0.31, 0.56] |
| Density | 0.03 [-0.15, 0.21] | 0.03 [-0.18, 0.25] |
| Density + Order | 0.41 [0.30, 0.54] | 0.46 [0.34, 0.58] |
| Density × Order | 0.42 [0.31, 0.53] | 0.46 [0.34, 0.58] |

## Leave-one-individual-out (LOIO)

Differences in ELPD, nutpie fits throughout, current and new scored with the same code.

| Comparison | Current | New |
|---|---|---|
| Order minus density x order | -34.5 ± 63.7 | -38.0 ± 63.6 |
| Density + Order minus density x order | -35.6 ± 56.6 | -39.6 ± 57.0 |
| Intercept-only minus density x order | -118.0 ± 60.4 | -118.6 ± 60.8 |
| Density minus density x order | -119.8 ± 54.9 | -120.0 ± 55.3 |
| Order minus intercept-only | 83.4 ± 17.3 | 80.6 ± 16.5 |

New minus current, same specification:

- Intercept-only: 3.4 ± 3.5
- Density: 3.8 ± 3.5
- Order: 0.6 ± 3.3
- Density + Order: 0.1 ± 2.7
- Density × Order: 4.0 ± 3.7

| Fit | Current: max Pareto k | Current: locusts with k > 0.7 | New: max Pareto k | New: locusts with k > 0.7 |
|---|---|---|---|---|
| Intercept-only | 0.81 | 161 | 0.78 | 161 |
| Density | 1.39 | 161, 58 | 1.20 | 123, 161, 58 |
| Order | 1.81 | 118, 133, 155, 161, 58 | 1.82 | 118, 133, 155, 161 |
| Density + Order | 2.05 | 118, 123, 155, 161, 58 | 1.93 | 118, 133, 155, 161, 58 |
| Density × Order | 1.65 | 133, 155, 158, 161, 391, 58 | 1.43 | 118, 155, 158, 161, 58 |

The LOIO estimates for locusts with k above 0.7 are unreliable, under both sets of priors.

### Without the locusts whose estimates are unreliable

Each comparison leaves out every locust with Pareto k above 0.7 in either of its two specifications (nutpie fits). Nothing was refitted: the full-data fits still include those locusts.

| Comparison | Priors | All locusts | Left out | Without them | Locusts better / worse |
|---|---|---|---|---|---|
| Order minus intercept-only | current | 83.4 ± 17.3 (444) | 5: 58, 118, 133, 155, 161 | 92.0 ± 15.3 (439) | 298 / 141 |
| Order minus intercept-only | wider | 80.6 ± 16.5 (444) | 4: 118, 133, 155, 161 | 82.7 ± 15.8 (440) | 302 / 138 |
| Order minus density × order | current | -34.5 ± 63.7 (444) | 7: 58, 118, 133, 155, 158, 161, 391 | 25.6 ± 40.7 (437) | 239 / 198 |
| Order minus density × order | wider | -38.0 ± 63.6 (444) | 6: 58, 118, 133, 155, 158, 161 | 8.6 ± 43.6 (438) | 238 / 200 |
| Density + Order minus order | current | -1.1 ± 28.5 (444) | 6: 58, 118, 123, 133, 155, 161 | -13.2 ± 22.1 (438) | 215 / 223 |
| Density + Order minus order | wider | -1.6 ± 28.4 (444) | 5: 58, 118, 133, 155, 161 | -20.3 ± 23.7 (439) | 216 / 223 |

Contribution of each locust left out:

| Comparison | Priors | Locust | ELPD difference | Pareto k, first model | Pareto k, second model |
|---|---|---|---|---|---|
| Order minus intercept-only | current | 58 | -5.0 | 0.89 | up to 0.7 |
| Order minus intercept-only | current | 118 | -1.7 | 1.12 | up to 0.7 |
| Order minus intercept-only | current | 133 | 2.2 | 0.77 | up to 0.7 |
| Order minus intercept-only | current | 155 | -5.4 | 1.81 | up to 0.7 |
| Order minus intercept-only | current | 161 | 1.3 | 0.72 | 0.81 |
| Order minus intercept-only | wider | 118 | -1.2 | 1.05 | up to 0.7 |
| Order minus intercept-only | wider | 133 | 2.2 | 0.81 | up to 0.7 |
| Order minus intercept-only | wider | 155 | -3.8 | 1.82 | up to 0.7 |
| Order minus intercept-only | wider | 161 | 0.7 | 0.93 | 0.78 |
| Order minus density × order | current | 58 | -26.5 | 0.89 | 1.06 |
| Order minus density × order | current | 118 | 4.5 | 1.12 | up to 0.7 |
| Order minus density × order | current | 133 | -5.3 | 0.77 | 0.78 |
| Order minus density × order | current | 155 | -31.1 | 1.81 | 1.65 |
| Order minus density × order | current | 158 | 19.9 | up to 0.7 | 1.24 |
| Order minus density × order | current | 161 | -6.4 | 0.72 | 1.34 |
| Order minus density × order | current | 391 | -15.2 | up to 0.7 | 0.75 |
| Order minus density × order | wider | 58 | -26.2 | up to 0.7 | 1.08 |
| Order minus density × order | wider | 118 | 4.8 | 1.05 | 0.76 |
| Order minus density × order | wider | 133 | -5.7 | 0.81 | up to 0.7 |
| Order minus density × order | wider | 155 | -31.1 | 1.82 | 1.43 |
| Order minus density × order | wider | 158 | 19.3 | up to 0.7 | 0.87 |
| Order minus density × order | wider | 161 | -7.7 | 0.93 | 1.37 |
| Density + Order minus order | current | 58 | 7.6 | 0.74 | 0.89 |
| Density + Order minus order | current | 118 | -0.2 | 1.10 | 1.12 |
| Density + Order minus order | current | 123 | -8.7 | 0.81 | up to 0.7 |
| Density + Order minus order | current | 133 | -4.5 | up to 0.7 | 0.77 |
| Density + Order minus order | current | 155 | 7.1 | 2.05 | 1.81 |
| Density + Order minus order | current | 161 | 10.8 | 1.26 | 0.72 |
| Density + Order minus order | wider | 58 | 7.4 | 0.96 | up to 0.7 |
| Density + Order minus order | wider | 118 | -0.8 | 1.17 | 1.05 |
| Density + Order minus order | wider | 133 | -5.0 | 0.82 | 0.81 |
| Density + Order minus order | wider | 155 | 6.0 | 1.93 | 1.82 |
| Density + Order minus order | wider | 161 | 11.1 | 1.45 | 0.93 |
