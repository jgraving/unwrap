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
direction, including with Bambi's default initialisation. Wrapping $\mu$
would not prevent this either: the coefficients that build $\mu$ would still
sit $2\pi$ apart.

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

The Monte Carlo standard error (MCSE) of the posterior circular mean says
how far the reported mean direction could move if the sampler were run
again. `unwrap` computes it from the same centred draws $\theta'$:

$$
\mathrm{MCSE}_{\circ} = \frac{\mathrm{MCSE}\bigl(\overline{\sin\theta'}\bigr)}{\bar\rho},
\qquad \bar\rho = \overline{\cos\theta'},
$$

the ordinary chain-aware MCSE of the mean of $\sin\theta'$, divided by
the mean resultant length $\bar\rho$ of the draws. The circular mean is
$\operatorname{atan2}$ of the mean sine and the mean cosine. Measured from
the centre, the mean sine is zero, and a small error $\varepsilon$ in it
turns the mean direction by about $\varepsilon / \bar\rho$. That is the
formula above (the delta method).

The circular SD divided by $\sqrt{\mathrm{ESS}}$, which `unwrap` used
before, is right only when the draws are concentrated and von Mises
shaped. The circular SD describes how spread out the draws are, and for
other shapes or wider spreads it does not match the error of their mean.
Panel A below shows the simplest case: independent draws, half at $-60°$
and half at $+60°$. The mean direction is $0°$ and $\bar\rho = 0.5$.
Repeating 1,024 draws 4,000 times (panel B), the mean direction varies
by $\pm 3.1°$ (0.054 rad). The new formula gives $\pm 3.1°$; the circular
SD over $\sqrt{n}$ gives $\pm 2.1°$ (0.037 rad), a third too small.
Panel C repeats this over spreads of the draws: the circular SD estimate
falls further below the truth as $\bar\rho$ drops, for two-direction
draws and for von Mises draws with low concentration, while the new
formula stays on the actual spread.

![A: a circle with draws at −60° and +60° and a blue arrow of length 0.5 pointing to the mean direction at 0°. B: a histogram of the mean direction of 1,024 such draws over 4,000 repeats, with error bars for the actual spread (±3.1°), the new MCSE (±3.1°) and the circular SD over root n (±2.1°). C: the ratio of each estimate to the actual spread against the mean resultant length. The new MCSE stays at 1. The circular SD estimate falls below 1 as the resultant length drops, faster for two-direction draws than for von Mises draws.](../assets/diagnostics-circular-mcse.svg#only-light)
![A: a circle with draws at −60° and +60° and a blue arrow of length 0.5 pointing to the mean direction at 0°. B: a histogram of the mean direction of 1,024 such draws over 4,000 repeats, with error bars for the actual spread (±3.1°), the new MCSE (±3.1°) and the circular SD over root n (±2.1°). C: the ratio of each estimate to the actual spread against the mean resultant length. The new MCSE stays at 1. The circular SD estimate falls below 1 as the resultant length drops, faster for two-direction draws than for von Mises draws.](../assets/diagnostics-circular-mcse-dark.svg#only-dark)

When the draws are spread nearly evenly around the circle, $\bar\rho$ is
near zero and the MCSE grows without bound. That is correct: the mean
direction is barely defined, so its value is not reproducible.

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

In Python, name the angular parameters in `circ_var_names` of
`circular_summary`. Its R-hat, ESS and `mcse_mean` columns for those rows
are circular (`circ_diag="circular"`, the default):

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
`unwrap.circular.circular_ess(draws, method="bulk")` and
`unwrap.circular.circular_mcse(draws)` directly.

In R, name them in `circular_parameters` of `diagnose_fit`, or call
`circular_rhat(x)` (the same as `Rhat_unwrap(x)`) and
`circular_mcse(x)` on an iteration by chain matrix:

```r
source(file.path(repo_root, "R", "unwrap_helpers.R"))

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
