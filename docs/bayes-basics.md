# Bayesian basics

The example on this page uses ten beetles released one at a time in a
circular arena, with each exit direction measured clockwise from a
reference cue. We want to estimate the beetles' mean direction and how
consistently they hold it, and to predict the heading of the next beetle.
Bayesian inference gives each of these as a probability distribution, so
the uncertainty comes with the estimate.

## The model has two unknowns

Model each heading with a [von Mises distribution](math/von-mises.md), the
circular counterpart of the normal distribution. It has two parameters:

- the **mean direction** $\mu$, where headings tend to cluster, and
- the **concentration** $\kappa$, how tightly they cluster around $\mu$.

Both are unknown and are estimated jointly. The prior, the likelihood
and the posterior are distributions over **pairs of values**
$(\mu,\kappa)$, not over headings. A heading is a point on the circle,
while each point in parameter space specifies a complete distribution of
headings.

Give each parameter a prior:

$$
\mu \sim \operatorname{vonMises}(0,\,1),\qquad
\kappa = \operatorname{softplus}(\eta),\quad
\eta \sim \operatorname{Normal}\!\big(\operatorname{softplus}^{-1}(2),\,1\big).
$$

The prior on $\mu$ is weakly concentrated around the direction of the cue and
gives every direction some density. The prior on $\kappa$ puts 90% of its mass
between about 0.7 and 3.4. This gives most of the probability to a moderate
directional preference, and little to uniform or near-identical headings. The
[prior guide](priors.md) explains these choices.

## Prior, likelihood and posterior in parameter space

The figure shows the data, the prior, the likelihood and the posterior,
first for both parameters jointly and then for each parameter on its
own.

![A grid of panels. Top row: ten headings on a circle, then the prior, the likelihood and the posterior over the mean direction μ (angle) and the concentration κ (radius, with κ = 0 on the inner ring). The prior spreads around the whole circle at low to moderate κ, and the likelihood and posterior are compact regions near μ = 43° and κ between about 1.3 and 5. Middle row: μ alone as ring plots, narrowing from a broad prior to a posterior 90% interval from 19° to 63°. Bottom row: κ alone, with a posterior 90% interval from 1.3 to 3.5.](assets/bayes-update.svg#only-light)
![A grid of panels. Top row: ten headings on a circle, then the prior, the likelihood and the posterior over the mean direction μ (angle) and the concentration κ (radius, with κ = 0 on the inner ring). The prior spreads around the whole circle at low to moderate κ, and the likelihood and posterior are compact regions near μ = 43° and κ between about 1.3 and 5. Middle row: μ alone as ring plots, narrowing from a broad prior to a posterior 90% interval from 19° to 63°. Bottom row: κ alone, with a posterior 90% interval from 1.3 to 3.5.](assets/bayes-update-dark.svg#only-dark)

**Both parameters together.** In the dotted plots of the prior, the likelihood and
the posterior, the angle is a candidate mean direction $\mu$ and the distance from the inner ring is a
candidate concentration $\kappa$, starting from zero. Each dot is one
random draw of $(\mu,\kappa)$.

- The **prior** is a wide band around the whole circle. Any direction is
  possible, at modest concentrations.
- The **likelihood** is the probability density of the ten observed headings,
  calculated for every $(\mu,\kappa)$ pair as if those were the true values.
  Pairs with $\mu$ near the middle of the headings and a moderate $\kappa$
  explain the data best. A large $\kappa$ with the right $\mu$ explains them
  less well, because it predicts tighter clustering than the beetles showed.
- The **posterior** is the prior multiplied by the likelihood, rescaled so
  that it sums to one. With ten headings the likelihood dominates, so the
  posterior is close to it. The prior shifts it slightly toward the direction
  of the cue and toward the concentrations with the highest prior density.

**One parameter at a time.** Summing the joint distribution over $\kappa$
gives the distribution of $\mu$ alone, and summing over $\mu$ gives the
distribution of $\kappa$ alone. Each is summarized by its **90% highest
density interval (HDI)**, the narrowest range that holds 90% of the
probability.

For these data the posterior mean direction is about 41°, with a 90% HDI
from 19° to 63°. The concentration has a 90% HDI from 1.3 to 3.5. Given
the model, the priors and these ten headings, there is a 90% probability
that the mean direction lies between 19° and 63°.

Two details show how prior and data interact. First, the posterior HDI for
$\mu$ (19° to 63°) is slightly *wider* on the cue side than the
likelihood's (24° to 63°), because the prior gives a little extra weight to
directions near the cue. Second, the posterior for $\kappa$ is *narrower*
than the likelihood's, because the prior rules out very high
concentrations that ten headings alone cannot exclude. Prior and data each
inform both parameters.

### Watch the posterior change

The same calculation runs here each time a heading is added. Start with the
prior alone, or enter headings of your own.

<!-- Interactive figure (docs/javascripts/lab/lessons.js). -->
<div class="uw-lab-mount" data-lab="bayes"></div>

## Each parameter value is a whole distribution of headings

A point in parameter space is easy to misread as a heading, but it is not one. Each
$(\mu,\kappa)$ pair describes a complete von Mises distribution over
headings. Drawing a few of those distributions on the arena circle shows
what the prior and posterior mean for the beetles themselves.

![Left: 40 prior draws of the mean direction and concentration, each drawn as a von Mises density over headings, centred on all directions with varied widths. Right: 40 posterior draws, all peaking near 43° with similar widths, matching the ten observed headings on the rim.](assets/bayes-heading-curves.svg#only-light)
![Left: 40 prior draws of the mean direction and concentration, each drawn as a von Mises density over headings, centred on all directions with varied widths. Right: 40 posterior draws, all peaking near 43° with similar widths, matching the ten observed headings on the rim.](assets/bayes-heading-curves-dark.svg#only-dark)

Under the prior, the implied heading distributions are centred anywhere and
range from almost flat to fairly peaked. Under the posterior, they are centred
roughly where the beetles went and have similar widths. The spread among
the posterior curves is the posterior uncertainty, expressed on the scale
of headings.

## Predict a new heading

To predict the **next beetle's heading**:

1. draw a $(\mu,\kappa)$ pair from the posterior, then
2. draw a heading from the von Mises distribution with those values.

Repeating both steps many times builds the **posterior predictive
distribution**. Equivalently, it is the average of all the posterior
curves above.

![A ring plot over headings. The prior predictive density is broad. The posterior predictive density for the next beetle peaks near the observed headings, with a 90% highest density interval from −37° to 119°.](assets/bayes-heading-prediction.svg#only-light)
![A ring plot over headings. The prior predictive density is broad. The posterior predictive density for the next beetle peaks near the observed headings, with a 90% highest density interval from −37° to 119°.](assets/bayes-heading-prediction-dark.svg#only-dark)

<!-- Shown as buttons by docs/javascripts/lab/lessons.js. The text below is the source. -->
<div class="uw-lab-mount" data-lab="question" data-answer="2"></div>

Suppose we release 1,000 more beetles under the same conditions. What happens to the two intervals?

- **Both shrink toward zero.** The interval of the mean direction does. The next beetle still scatters around that direction, so its interval cannot shrink below the spread that $\kappa$ describes.
- **The interval of the mean direction shrinks, and that of the next heading hardly changes.** More beetles reduce the uncertainty about $\mu$ and $\kappa$, but not the scatter between beetles.
- **Neither changes much.** Ten headings leave a lot of uncertainty about the mean direction, and more headings reduce it.

The predictive interval, −37° to 119°, is far wider than the interval for
the mean direction. It combines two sources of variation: uncertainty about
$\mu$ and $\kappa$, and the beetle-to-beetle scatter that $\kappa$
describes. More data shrinks the first source toward zero but not the
second, which is a property of the beetles.

## Check what the model can reproduce

A model can give precise estimates and still describe the data poorly.
The direct check is to simulate data from the model and compare the
simulations with the observations.

Before fitting, draw $(\mu,\kappa)$ from the prior, simulate ten
headings, and repeat. If the simulated sets are not plausible for beetles
in this arena, revise the prior or the model before looking at the data.
After fitting, repeat with draws from the posterior and compare summaries
of the simulated sets with the same summaries of the observed headings.

![Left, a ring histogram: circular means of ten headings simulated from the prior spread around the whole circle, while posterior simulations cluster near the observed mean of 43°. Right: MRLs of simulated sets. The prior allows anything from scattered to tight sets. Posterior sets resemble the data, and 41% are at least as tight as the observed MRL of 0.81.](assets/bayes-predictive-check.svg#only-light)
![Left, a ring histogram: circular means of ten headings simulated from the prior spread around the whole circle, while posterior simulations cluster near the observed mean of 43°. Right: MRLs of simulated sets. The prior allows anything from scattered to tight sets. Posterior sets resemble the data, and 41% are at least as tight as the observed MRL of 0.81.](assets/bayes-predictive-check-dark.svg#only-dark)

Choose summaries that probe different parts of the model. The circular mean
checks the mean direction. The
[MRL](circular-data-basics.md#mean-direction-and-mean-resultant-length)
checks the concentration. Rotating every heading leaves the MRL unchanged,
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
([`draw_bayes_basics.py`](https://github.com/jgraving/unwrap/blob/main/website/diagrams/draw_bayes_basics.py)). Grids do not scale to models with many
parameters. Samplers such as the Markov chain Monte
Carlo methods used by PyMC and Stan produce draws like the dots above
without ever building the grid.

## Next steps

- Let predictors change both the mean direction and the concentration in
  the [visual regression guide](regression-basics.md).
- [Run the MCMC explorer](mcmc.md) to watch chains draw samples from
  posteriors like these.
- Fit the [circular regression tutorial](examples.md#the-tutorial) in
  Python or R, including predictive checks on simulated headings.
