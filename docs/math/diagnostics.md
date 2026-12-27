---
title: Circular diagnostics
---

# Circular diagnostics

Before reading anything from a fitted model, check that the chains agree:
R-hat below 1.01, bulk and tail effective sample size (ESS) of at least 400,
and no divergent transitions (steps where the sampler's numerical
approximation broke down). Angles need **versions of R-hat and ESS that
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

![Two panels show the same four chains of draws of a mean direction. Plotted as stored, two chains vary around 43° and two around 403°, one full turn higher, and the ordinary R-hat is 1.73. Centred on the pooled circular mean and wrapped, all four chains overlap around zero, and the circular R-hat is 1.00.](../assets/diagnostics-rhat.svg#only-light)
![Two panels show the same four chains of draws of a mean direction. Plotted as stored, two chains vary around 43° and two around 403°, one full turn higher, and the ordinary R-hat is 1.73. Centred on the pooled circular mean and wrapped, all four chains overlap around zero, and the circular R-hat is 1.00.](../assets/diagnostics-rhat-dark.svg#only-dark)

*Four simulated chains sample one direction, 43°. Two of them sit a full
turn higher, at 403°. The ordinary R-hat on the stored draws is 1.73. The
circular R-hat, on the same draws centred and wrapped as described below, is
1.00.*

The ordinary (linear) R-hat compares the chains' raw draws. The means of the
two groups of chains differ by about $2\pi$, so the variance between chains is
large and so is R-hat, although all chains sample the same direction. In von
Mises regressions fitted with Bambi, we saw linear R-hat of 1.5 to 2.4 on
intercepts and group contrasts whose chains all pointed in the same direction,
including with Bambi's default initialisation. Wrapping $\mu$ would not
prevent this either: the coefficients that build $\mu$ would still sit $2\pi$
apart.

Draws that sit near $\pm\pi$ cause a milder version of the same problem.
Chains that straddle the seam store values near both $-\pi$ and $\pi$, so
their linear mean and variance describe two clusters where there is one.

## The circular R-hat and ESS

`unwrap` first centres the draws on their circular mean and wraps them:

$$
\theta' = \operatorname{wrap}(\theta - \bar\theta), \qquad
\bar\theta = \operatorname{atan2}\Bigl(\sum \sin\theta,\ \sum \cos\theta\Bigr),
$$

where $\bar\theta$ is computed from the draws of **all chains pooled**, and
$\theta'$ is each draw's signed distance from it, between $-\pi$ and $\pi$.
R-hat and ESS are then the usual rank-normalised versions of Vehtari et al.
(2021), computed on $\theta'$:

$$
\widehat{R}_{\circ} = \widehat{R}(\theta'), \qquad
\mathrm{ESS}_{\circ} = \mathrm{ESS}(\theta').
$$

Draws whose values differ by $2\pi$ point the same way, so they get the same
$\theta'$, and chains that agree on a direction agree after centring. The
jump at $\pm\pi$ moves to the side of the circle opposite the draws, so a
posterior near $\pm\pi$ is no longer split in two. Rotating the origin
rotates $\bar\theta$ with the draws, so both diagnostics are rotation
invariant.

One centre is used for every chain. Centring each chain on its own mean
would move the chains on top of each other and hide the disagreement
R-hat is meant to catch. With one pooled centre, chains that settle on
different directions still sit apart after centring: chains stuck at
opposite directions (two at 0°, two at 180°) give R-hat 1.74, and chains
stuck at three directions 120° apart give 2.42. Well-mixed draws spread
over the whole circle give 1.00.

Wrapping the draws to $[-\pi, \pi)$ without centring fixes R-hat but not
ESS. When the posterior sits near $\pm\pi$, the draws jump between $-\pi$
and $\pi$ as the chain moves, and those jumps look like independent draws.
For autocorrelated chains with a known bulk ESS of about 700, wrapped draws
gave about 1,060 with the posterior 0.3 rad from $\pm\pi$ and about 2,560
with it at $\pm\pi$. The centred ESS was about 700 in both cases.

On the Bambi fits above, the circular R-hat was 1.00 for every intercept and
contrast, in Python and R alike, where the linear R-hat was 1.5 to 2.4.

## The Monte Carlo error of a circular mean

The Monte Carlo standard error (MCSE) of the posterior circular mean uses
the same centred draws $\theta'$: their circular SD divided by the square
root of their mean ESS,

$$
\mathrm{MCSE}_{\circ} = \frac{\mathrm{SD}_{\circ}(\theta')}{\sqrt{\mathrm{ESS}_{\mathrm{mean}}(\theta')}},
$$

as in ArviZ (`mcse(..., circular=True)`).

## Which parameters are angles

Use the circular diagnostics for every quantity measured in radians on the
circle:

- mean-direction intercepts,
- contrasts on the mean direction (e.g. the angular difference between a
  treatment group and the control group),
- group-level direction offsets (e.g. an animal's angular deviation from
  the population mean direction, `1|animal`, `treatment|animal`),
- mixture component means,
- predicted directions.

Use the ordinary diagnostics for the rest. A continuous slope of the mean
direction is in radians per unit of the predictor, and a large change in
the predictor can turn by more than a full circle, so it is not an angle.
Concentration coefficients and their group-level scales are not angles
either.

## In code

In Python, name the angular parameters in `angles` of `check_convergence`. It
measures them on the circle and lists every parameter outside the limits:

```python
from unwrap.diagnostics import check_convergence

check = check_convergence(idata, angles=["Intercept", "treatment"])
print(check)
```

In a table from `circular_summary`, name them in `circ_var_names`. Its R-hat,
ESS and `mcse_mean` columns for those rows are circular too
(`circ_diag="circular"`, the default).

For a single array of draws shaped `[chain, draw]`, call
`unwrap.diagnostics.circular_rhat(draws)` and
`unwrap.diagnostics.circular_ess(draws, method="bulk")` and
`unwrap.diagnostics.circular_mcse(draws)` directly.

In R, name them in `circular_parameters` of `diagnose_fit`, or call
`circular_rhat(x)` (the same as `Rhat_unwrap(x)`) and
`circular_mcse(x)` on an iteration by chain matrix:

```r
library(unwrap)

diagnose_fit(fit, circular_parameters = c("b_Intercept", "b_treatment"))
```

ArviZ 0.23's `az.summary(..., circ_var_names=...)` made the mean, SD and
interval circular but left R-hat and ESS linear, and ArviZ 1.x dropped the
argument. `circular_summary(..., circ_diag="linear")` computes R-hat and
ESS the way ArviZ 0.23 did, for comparison only.

The circular R-hat, ESS and MCSE described here, with the same centring on
the pooled circular mean, have since been merged into ArviZ
([arviz-stats#610](https://github.com/arviz-devs/arviz-stats/pull/610)) as
`rhat(..., circular=True)`, `ess(..., circular=True)`,
`mcse(..., circular=True)` and `summary(..., circ_var_names=[...])`. They
will be available from the first arviz-stats release after 1.3.3. Until
then, use `circular_summary`.

## What R-hat cannot show

A posterior spread evenly around the circle passes the circular R-hat, as
long as each chain explores all of it, and disagreements between chains
split among three or more symmetric modes can pass it. Look at trace plots of the angles
(on the circle, or unwrapped around the circular mean) and at posterior
predictive checks, especially for mixtures, where label switching can
produce chains that disagree for reasons R-hat alone does not explain.

**Next:** [Links and wrapping](../links.md).
