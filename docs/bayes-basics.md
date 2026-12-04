# Bayesian basics

Suppose you release ten beetles one at a time in a circular arena and record
the direction each one leaves, measured clockwise from a reference cue. Two
questions follow. Where do beetles *tend* to head under these conditions,
and how consistently? And where is the *next* beetle likely to go? Bayesian
inference answers both with probability distributions instead of single
numbers, so each answer also says how sure we can be.

## The model has two unknowns

Model each heading with a [von Mises distribution](math/von-mises.md), the
circular counterpart of the normal distribution. It has two parameters:

- the **mean direction** $\mu$, where headings tend to cluster, and
- the **concentration** $\kappa$, how tightly they cluster around $\mu$.

Neither is known before the experiment, and the two are learned
*together*. That matters for how we draw things. The prior, the likelihood
and the posterior are all statements about **pairs of values** $(\mu,\kappa)$,
not about headings. Headings live on the arena's circle. Parameter values
live in their own space, where every point is a complete candidate
description of the beetles' behavior.

We use the priors from the paper's worked regression:

$$
\mu \sim \operatorname{vonMises}(0,\,1),\qquad
\kappa = \operatorname{softplus}(\eta),\quad
\eta \sim \operatorname{Normal}\!\big(\operatorname{softplus}^{-1}(2),\,1\big).
$$

The prior on $\mu$ leans weakly toward the cue but allows any direction. The
prior on $\kappa$ puts 90% of its mass between about 0.7 and 3.4: beetles
are expected to show some directional preference, but neither a perfectly
uniform scatter nor near-identical headings. The [prior guide](priors.md)
explains these choices.

## Prior, likelihood and posterior in parameter space

The figure below shows the whole update. Read the columns from left to
right: the data, then what we believed before the data (prior), what the
data alone say (likelihood), and what we believe after combining them
(posterior). Read the rows from top to bottom: both parameters together,
then each one on its own.

![A grid of panels. Top row: ten headings on a circle, then the prior, the likelihood and the posterior over the mean direction μ (angle) and the concentration κ (radius, with κ = 0 on the inner ring). The prior spreads around the whole circle at low to moderate κ; the likelihood and posterior are compact regions near μ = 43° and κ between about 1.3 and 5. Middle row: μ alone as ring plots, narrowing from a broad prior to a posterior 90% interval from 19° to 63°. Bottom row: κ alone, with a posterior 90% interval from 1.3 to 3.5.](assets/bayes-update.svg)

**Top row: both parameters together.** In these polar plots the angle is a
candidate mean direction $\mu$ and the distance from the inner ring is a
candidate concentration $\kappa$. Zero concentration sits on the inner
ring, not at the centre, so the plot has no crowded middle. Each dot is one
random draw of $(\mu,\kappa)$, and the outline encloses the most probable
90% of them (the 90% highest density region).

- The **prior** is a wide band around the whole circle. Any direction is
  possible, at modest concentrations.
- The **likelihood** asks, for every $(\mu,\kappa)$ pair, how probable the
  ten observed headings would be if those were the true values. Pairs with
  $\mu$ near the middle of the headings and a moderate $\kappa$ explain the
  data best. A large $\kappa$ with the right $\mu$ explains them less well,
  because it predicts tighter clustering than the beetles showed.
- The **posterior** is the prior multiplied by the likelihood, rescaled so
  that it sums to one. With ten headings the likelihood dominates, so the
  posterior looks much like it, nudged by the prior toward the cue and
  toward the prior's preferred concentrations.

**Middle and bottom rows: one parameter at a time.** Summing the joint
distribution over $\kappa$ gives the distribution of $\mu$ alone. It is
drawn as a ring plot: density is zero on the inner ring and grows outward.
Summing over $\mu$ gives the distribution of $\kappa$ alone, drawn on an
ordinary line because concentration is not an angle. The arcs and shading
mark **90% highest density intervals (HDIs)**, the narrowest ranges that
hold 90% of the probability.

For these data the posterior mean direction is about 41°, with a 90% HDI
from 19° to 63°. The concentration has a 90% HDI from 1.3 to 3.5. Given
the model, the priors and these ten headings, there is a 90% probability
that the beetles' mean direction lies between 19° and 63°. That is a direct
statement about the quantity of interest, which is the main practical
appeal of a Bayesian analysis.

Two details show why the joint view matters. First, the posterior HDI for
$\mu$ (19° to 63°) is slightly *wider* on the cue side than the
likelihood's (24° to 63°), because the prior gives a little extra weight to
directions near the cue. Second, the posterior for $\kappa$ is *narrower*
than the likelihood's, because the prior rules out very high
concentrations that ten headings alone cannot exclude. Prior and data each
inform both parameters.

## Each parameter value is a whole distribution of headings

A point in parameter space is easy to misread as a heading. It is not: each
$(\mu,\kappa)$ pair describes a complete von Mises distribution over
headings. Drawing a few of those distributions on the arena circle shows
what the prior and posterior mean for the beetles themselves.

![Left: 40 prior draws of the mean direction and concentration, each drawn as a von Mises density over headings, pointing in all directions with varied widths. Right: 40 posterior draws, all peaking near 43° with similar widths, matching the ten observed headings on the rim.](assets/bayes-heading-curves.svg)

Before the data, plausible heading distributions point anywhere and range
from almost flat to fairly peaked. After the data, they all point roughly
where the beetles went and have similar widths. The spread among the blue
curves is the posterior uncertainty, expressed in the units we care about.

## Predict a new heading

To predict the **next beetle's heading**:

1. draw a $(\mu,\kappa)$ pair from the posterior, then
2. draw a heading from the von Mises distribution with those values.

Repeating both steps many times builds the **posterior predictive
distribution**. Equivalently, it is the average of all the blue curves
above.

![A ring plot over headings. The prior predictive density is broad. The posterior predictive density for the next beetle peaks near the observed headings, with a 90% highest density interval from −37° to 119°.](assets/bayes-heading-prediction.svg)

The predictive interval, −37° to 119°, is far wider than the interval for
the mean direction. It combines two sources of variation: uncertainty about
$\mu$ and $\kappa$, and the beetle-to-beetle scatter that $\kappa$
describes. Collecting more headings shrinks the first source toward zero,
but not the second. Even with thousands of beetles, an individual heading
stays as variable as the beetles themselves.

## Check what the model can reproduce

A model can be precise and still wrong. Simulating data from it and
comparing the simulations with the real observations is the most direct way
to find out.

- **Before fitting, simulate from the prior.** Draw $(\mu,\kappa)$ from the
  prior, simulate ten headings, and repeat. Do the simulated sets look like
  something beetles in this arena could plausibly do? If not, revise the
  prior or the model before looking at the data.
- **After fitting, simulate from the posterior.** Repeat with draws from the
  posterior and compare summaries of the simulated sets with the same
  summaries of the observed headings.

![Left, a ring histogram: circular means of ten headings simulated from the prior spread around the whole circle, while posterior simulations cluster near the observed mean of 43°. Right: MRLs of simulated sets. The prior allows anything from scattered to tight sets; posterior sets resemble the data, and 41% are at least as tight as the observed MRL of 0.81.](assets/bayes-predictive-check.svg)

Choose summaries that probe different parts of the model. The circular mean
checks the mean direction. The
[MRL](angle-basics.md#where-do-the-headings-point-and-how-tightly-do-they-cluster)
checks the concentration: rotating every heading leaves the MRL unchanged,
so it tests $\kappa$ independently of $\mu$. Here the observed mean of 43°
sits in the middle of the posterior simulations, and 41% of simulated sets
are at least as tight as the observed MRL of 0.81. Nothing suggests a
mismatch. A share close to 0% or 100% would suggest that the model
misjudges how consistently the beetles orient.

In a real study, reproduce the sampling design when you simulate: the same
number of animals, the same number of observations per animal, and the same
conditions.

## How this example was computed

With only two parameters, the posterior can be computed exactly on a fine
grid of $(\mu,\kappa)$ values, which is how these figures were made
(`tools/draw_bayes_basics.py`). Real models have many more parameters, and
a grid becomes impossibly large. Samplers such as the Markov chain Monte
Carlo methods used by PyMC and Stan produce draws like the dots above
without ever building the grid.

## Next steps

- Let predictors change both the mean direction and the concentration in
  the [visual regression guide](regression-basics.md).
- [Run the MCMC explorer](mcmc.md) to watch chains draw samples from
  posteriors like these.
- Fit the [circular regression tutorial](examples.md#the-tutorial) in
  Python or R, including predictive checks on simulated headings.
