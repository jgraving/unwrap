---
title: Convergence checks for angles
---

# Convergence checks for angles

Before reading anything from a fitted model, check that the chains agree:
R-hat below 1.01, bulk and tail effective sample size (ESS) of at least 400,
and no divergent transitions. Angles need **versions of R-hat and ESS that
account for their circular scale**. The ordinary versions treat every
parameter as a number on a line, where an angle and the same angle plus a
full turn look far apart, so they can fail a model that has converged.
Standard tools (ArviZ in Python, the `posterior` package behind brms in R)
use the ordinary versions for every parameter. `unwrap` provides the circular
ones in both languages and uses them by default for the angles you name.

## Why the ordinary R-hat misreads angles

The von Mises likelihood depends on the mean direction only through
$\cos(\theta - \mu)$, so it repeats every full turn: $\mu$ and $\mu + 2\pi$
describe the same direction and fit the data equally well. Every
coefficient that moves the mean direction inherits this. Two chains can
settle on the same direction a whole turn apart, and each mixes well where
it is.

The ordinary (linear) R-hat compares the chains' raw draws. It sees two
groups of chains about $2\pi$ apart and reports that they disagree. In
von Mises regressions fitted with Bambi, we saw linear R-hat of 1.5 to 2.4
on intercepts and group contrasts whose chains all pointed in the same
direction, including with Bambi's default initialisation. Wrapping the
mean direction with the circular-modulo link does not prevent this: it
wraps $\mu$, not the coefficients that build it.

Draws that sit near $\pm\pi$ cause a milder version of the same problem.
Chains that straddle the seam store values near both $-\pi$ and $\pi$, so
their linear mean and variance describe two clusters where there is one.

## The circular R-hat

`unwrap` computes R-hat on the sine and cosine of the draws and of twice
the draws (the first and second circular harmonics), and reports the
largest:

$$
\widehat{R}_{\circ} = \max\bigl(\widehat{R}(\sin\theta),\ \widehat{R}(\cos\theta),\
\widehat{R}(\sin 2\theta),\ \widehat{R}(\cos 2\theta)\bigr).
$$

Adding a whole turn changes none of these, so chains a turn apart agree.
Chains that settle on different directions disagree on at least one
projection, so the check still catches that kind of failure. Each
projection uses the rank-normalised split R-hat of Vehtari et al. (2021).

The second harmonics are there for one multimodal case that sine and cosine
alone miss. Chains that each split between 45° and 225°, and chains that
each split between −45° and 135°, have identical sine and cosine
distributions, so a first-harmonic R-hat is about 1.00 (and about 1.7 if
the same draws are rotated by 45°, so it depends on the origin). Doubling
the angle maps each pair of opposite modes onto one direction, 90° for the
first pair and −90° for the second, so $\sin 2\theta$ separates them at any
origin. This case needs every chain split between a pair of opposite modes,
mirrored between chains; in unimodal posteriors, the usual case for
regression coefficients, it does not arise. Four projections are still not
a fully rotation-invariant statistic: chains split among three or more
symmetric modes would need higher harmonics. Check trace plots for
mixtures.

ESS is computed on the deviations from the circular mean,
$\operatorname{wrap}(\theta - \bar\theta)$, which moves the draws away from
the seam and removes whole-turn offsets between chains. Rotating the origin
rotates the circular mean with the draws, so this ESS is rotation invariant.
In the two-mode example above it is about 18 at every rotation, so the ESS
gate flags it too. Apply both gates together.

On the Bambi fits above, the circular R-hat was 1.00 for every intercept and
contrast, in Python and R alike, where the linear R-hat was 1.5 to 2.4.

## Which parameters are angles

Use the circular diagnostics for every quantity measured in radians on the
circle:

- mean-direction intercepts,
- categorical contrasts on the mean direction (treatment minus control),
- group-level direction offsets (`1|animal`, `treatment|animal`),
- mixture component means,
- predicted directions.

Use the ordinary diagnostics for the rest. A continuous slope of the mean
direction is in radians per unit of the predictor, and a large change in
the predictor can turn by more than a full circle, so it is not an angle.
Concentration coefficients and their group-level scales are not angles
either.

## In code

In Python, name the angular parameters in `circ_var_names` of
`circular_summary`. Its R-hat and ESS columns for those rows are circular
(`circ_diag="circular"`, the default):

```python
from unwrap.circular import circular_summary

summary = circular_summary(
    idata,
    var_names=["Intercept", "treatment", "x", "kappa_Intercept"],
    circ_var_names=["Intercept", "treatment"],   # the angles
)
flagged = summary[(summary["r_hat"] > 1.01) | (summary["ess_bulk"] < 400)]
```

For a single array of draws shaped `[chain, draw]`, call
`unwrap.circular.circular_rhat(draws)` and
`unwrap.circular.circular_ess(draws, method="bulk")` directly.

In R, name them in `circular_parameters` of `diagnose_fit`, or call
`circular_rhat(x)` (the same as `Rhat_unwrap(x)`) on an
iteration by chain matrix:

```r
source(file.path(repo_root, "R", "unwrap_helpers.R"))

diagnose_fit(fit, circular_parameters = c("b_Intercept", "b_treatment"))
```

ArviZ 0.23's `az.summary(..., circ_var_names=...)` made the mean, SD and
interval circular but left R-hat and ESS linear, and ArviZ 1.x dropped the
argument. `circular_summary(..., circ_diag="linear")` reproduces the old
behaviour, for comparison only.

## What R-hat cannot show

A posterior spread evenly around the circle passes the circular R-hat, as
long as each chain explores all of it, and disagreements between chains
split among three or more symmetric modes can pass it. Look at trace plots of the angles
(on the circle, or unwrapped around the circular mean) and at posterior
predictive checks, especially for mixtures, where label switching can
produce chains that disagree for reasons R-hat alone does not explain.

**Next:** [Circular and positive link functions](../links.md).
