# Log link versus softplus link on concentration

Run on 22 December 2026 on machine 171. This is a comparison only: nothing in the paper or the pinned fits changed, and nothing was pushed.

## Result

No effect the paper reports changes sign, or stops or starts excluding zero, in the three studies whose log-link fits converged, when the priors match the softplus ones. With wider log priors, one bat interval that only just includes zero moves to just excluding it (see Bats). The log-link fit of the locust decision model did not converge, so it has no usable comparison.

LOIO is leave-one-individual-out ELPD, with each held-out individual's own effects integrated out. Differences are log minus softplus, so a positive number favours the log link.

| Study | Log-link fit | LOIO difference ± SE | Individuals better under log | Reported effects |
|---|---|---|---|---|
| Locust order and density | passes | **−59.6 ± 14.5** | 179 of 444 | same signs, same intervals excluding zero |
| Beetles | passes | **+7.5 ± 3.2** | 8 of 10 | same |
| Bats | passes | **+8.1 ± 4.9** | 40 of 67 | same |
| Locust decision | **fails** | not reported | | not reported |

- **Order and density:** softplus predicts new locusts better, by about four standard errors.
- **Beetles:** the gain may come from the priors as much as from the link. Softplus with wider priors gains 6.8 ± 3.6 over the current model. Log with wide priors is then only 3.4 ± 2.3 ahead of softplus with wide priors. With 10 beetles, these standard errors are themselves uncertain.
- **Bats:** the difference is under two standard errors. With wider log priors it is +9.1 ± 5.3. In that run the mode search did not fully converge for at least one draw and bat, which can make the integration slightly less accurate there.

## Priors on log concentration

The medians equal the softplus medians. The SDs were chosen by simulation before fitting, so that the implied concentrations cover a similar range. Priors on directions, mixture weights and between-individual directions are unchanged, as are the sampler settings and seeds, except for the longer decision fit described below.

| Study | Intercept | Slopes | Between-individual SD | Implied κ, central 95% (softplus) |
|---|---|---|---|---|
| Order and density | Normal(log 2, 0.5) | Normal(0, 1), interaction too | HalfNormal(1) | 0.086 to 46 (0.015 to 7.9) |
| Beetles | Normal(log 5, 0.25) | Normal(0, 0.25) | HalfNormal(0.25) | 2.1 to 12.1 (1.7 to 8.5) |
| Bats | Normal(log 5, 0.25) | Normal(0, 0.25) | HalfNormal(0.25) | 2.3 to 11 (2.0 to 8.2) |
| Locust decision | Normal(log 2, 0.25) | none | HalfNormal(0.75) | 0.37 to 11 (0.20 to 5.2) |

For order and density the two ranges have a similar width on the log scale, but the log-link range sits higher.

## Sampling

Limits: R-hat at most 1.01, bulk and tail ESS at least 400, no divergences. Every fit had 0 divergences.

| Fit | Max R-hat | Min bulk ESS | Min tail ESS | Passes | LOIO ELPD | Max Pareto k | k > 0.7 |
|---|---|---|---|---|---|---|---|
| Order and density, softplus (wider priors) | 1.0080 | 1253 | 818 | yes | −33,075.5 | 1.43 | 5 of 444 |
| Order and density, log | 1.0057 | 684 | 1134 | yes | −33,135.2 | 1.27 | 7 of 444 |
| Beetles, softplus (pinned) | 1.0022 | 1730 | 1623 | yes | −157.6 | 0.61 | 0 of 10 |
| Beetles, softplus, wide priors | 1.0026 | 2383 | 1246 | yes | −150.7 | 0.71 | 1 of 10 |
| Beetles, log | 1.0027 | 1605 | 2137 | yes | −150.1 | 0.72 | 1 of 10 |
| Beetles, log, wide priors | 1.0032 | 2262 | 2181 | yes | −147.3 | 0.67 | 0 of 10 |
| Bats, softplus (new direction prior) | 1.0018 | 2439 | 2087 | yes | −18,629.6 | 0.34 | 0 of 67 |
| Bats, log | 1.0019 | 1918 | 1931 | yes | −18,621.5 | 0.59 | 0 of 67 |
| Bats, log, wide priors | 1.0030 | 1846 | 1842 | yes | −18,620.5 | 0.45 | 0 of 67 |
| Locust decision, softplus (pinned) | 1.0071 | 607 | 652 | yes | −3,884.3 | 1.00 | 1 of 52 |
| Locust decision, log | 1.0056 | 618 | **305** | **no** | | | |
| Locust decision, log, twice the draws | **1.0722** | **39** | **11** | **no** | | | |

The scores of individuals with k > 0.7 are unreliable. Leaving them out changes little: order and density −62.2 ± 13.7 (7 locusts left out), beetles +8.1 ± 2.9 (beetle 3 left out).

"Wide priors" are Normal(0, 0.5) slopes, a 0.5 intercept SD and HalfNormal(0.5) for the log link. For softplus on the beetles they are a 2.0 intercept SD, Normal(0, 3) slopes and HalfNormal(3).

## Order and density

Posterior means with 90% intervals. Slopes are on each link's own scale, so compare their signs, not their sizes.

| Quantity | Softplus | Log |
|---|---|---|
| Order, on concentration | 2.57 [2.29, 2.86] | 1.32 [1.17, 1.47] |
| Density, on concentration | 0.52 [0.24, 0.80] | 0.21 [0.07, 0.37] |
| Density × order, on concentration | 0.88 [0.47, 1.32] | 0.33 [0.12, 0.55] |
| Density, on direction | −0.170 [−0.197, −0.144] | −0.170 [−0.197, −0.143] |
| Order, on direction | −0.012 [−0.036, 0.015] | −0.008 [−0.034, 0.017] |
| Density × order, on direction | 0.231 [0.193, 0.270] | 0.242 [0.205, 0.283] |
| κ, order 1 minus order 0, middle density | 2.87 [2.55, 3.18] | 2.57 [2.12, 3.00] |
| κ, density 64 minus density 1, middle order | 0.60 [0.30, 0.95] | 0.32 [0.11, 0.54] |

Only the full density × order model was refitted with the log link. The paper's comparison between the five order and density models was not repeated.

## Beetles

| Quantity | Softplus | Log | Log, wide priors |
|---|---|---|---|
| Direction with the light on | −152.5° | −152.1° | −151.6° |
| Light, on concentration (link scale) | 1.57 [0.29, 2.87] | 0.40 [0.09, 0.74] | 0.63 [0.15, 1.15] |
| κ, on minus off | 1.57 [0.27, 2.84] | 2.56 [0.12, 4.74] | 4.54 [0.27, 9.15] |
| Agreement between beetles, on minus off | 0.731 [0.668, 0.798] | 0.734 [0.669, 0.797] | 0.736 [0.674, 0.804] |
| Resultant length within each beetle, averaged, on minus off | 0.030 [−0.003, 0.065] | 0.040 [0.007, 0.073] | 0.049 [0.008, 0.093] |

The last row is the only interval that moves across zero. I did not find that number in the copy of the paper I checked, which reports the population-level concentration instead.

## Bats

The model is the von Mises and uniform mixture with the new prior on between-bat direction. The softplus reference was sampled again on 171, and it agrees with the fit from machine 139 (kmu_tag 6.06; direction shifts +7.8°, −11.8° and −5.0°). Values are for a bat with its own offsets set to zero. Differences are treatment minus control.

| Difference from control | Softplus | Log |
|---|---|---|
| Within ±30° of the goal, eye cover | −0.083 [−0.160, −0.004] | −0.078 [−0.150, −0.009] |
| Within ±30°, + magnet | −0.094 [−0.178, −0.004] | −0.083 [−0.166, −0.004] |
| Within ±30°, + anosmia | −0.148 [−0.246, −0.050] | −0.130 [−0.211, −0.052] |
| Within ±90°, eye cover | −0.023 [−0.049, 0.002] | −0.027 [−0.054, 0.001] |
| Within ±90°, + magnet | −0.019 [−0.041, 0.003] | −0.021 [−0.045, 0.005] |
| Within ±90°, + anosmia | −0.056 [−0.109, −0.006] | −0.054 [−0.097, −0.010] |
| κ, eye cover | −0.93 [−1.78, −0.10] | −0.80 [−1.50, −0.09] |
| κ, + magnet | −0.61 [−1.46, 0.17] | −0.48 [−1.25, 0.29] |
| κ, + anosmia | −1.49 [−2.40, −0.61] | −1.20 [−1.92, −0.51] |
| Directed weight, eye cover | −0.018 [−0.066, 0.034] | −0.020 [−0.074, 0.033] |
| Directed weight, + magnet | −0.014 [−0.062, 0.030] | −0.012 [−0.059, 0.034] |
| Directed weight, + anosmia | 0.015 [−0.018, 0.048] | 0.012 [−0.025, 0.050] |

With wider log priors, one interval changes: within ±90° with eye cover becomes −0.041 [−0.078, −0.004], which excludes zero. The same interval only just includes zero in the other two fits. Every other row keeps its sign and stays on the same side of zero.

Only the full treatment model was refitted. The paper's comparison of the three treatment codings was not repeated.

## Locust decision

With the study's own settings, one locust's left direction (index 42, counting from 0) had a tail ESS of 305. The study's own check looks only at R-hat and bulk ESS, and the fit would have passed it.

I then ran the fit once more with 2,000 draws per chain instead of 1,000, which is more than its softplus reference has. It failed more clearly. One of the four chains spent 474 of its draws in a second solution for one locust (index 8), where the left direction moves far from the usual one. The first fit's chains never visited that solution, and neither did the pinned softplus fit's. So the shorter fits may also be missing it, and this problem may not be specific to the log link. I did no further tuning.

## Files

Code: unwrap branch bat-direction-wider-prior, commit 497d301, with the scripts in `link/`. The fits are on the unwrap-fits branch `prior-and-link-checks`, in `checks/`, except the two softplus references, which are refits of `bats_vmu_h2` and `locust_density_hier`.

| File | SHA-256 |
|---|---|
| out/od.nc | 8f99f754e56e55a52b9a4be3a874f524ef7551e856921bd0e0e57ab6bff5bd15 |
| out/beetles.nc | 92a8aeda04b8aaeca0e99e6abeaa7665741eaffae61b03a152f604b04f16be7d |
| out/beetlesw.nc | 4986b5ef238e5eff3a59d0013b3c3c4b82bd383334b25855b56fa0a15cec677b |
| out/beetleswide_sp.nc | 60cc3b19321b6edbc36aba2841c12f33290aba231da55f8ae85d63160cdcdf3f |
| out/bats.nc | 4e2decf11188f207aaa78ef2d3e394da2e0eca91ec2934fa1e5dba815918cf5a |
| out/batsw.nc | 94c977f0798ce338f5dd770164650c14e748117569cf4934b96af1175780e778 |
| out/dec.nc (failed) | bd6a77bf8fc99e3c5243f163f95a0fc96336f7b2f0c0a073b1520731c0152adb |
| out/dec2.nc (failed) | f600f24bec00dfd6073ed8020d35fe78da93796f2270d21b824ceb7420082fa8 |
| bat_softplus/bats_vmu_h2.nc | 56d2c45f2dadf586894d50a2fd48efa471bc083ce98a5f5e89f0b5dd90d14ff0 |
| priors/out/locust_4.nc (order and density, softplus) | 266f791b2f85aa6c0615ad6e0c1f3e2a070bf1b1b418cd57624778638194361a |
