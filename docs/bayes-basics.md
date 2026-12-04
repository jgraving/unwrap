# Bayesian basics

Suppose you record the headings of four beetles leaving a circular arena.
Measured clockwise from a reference cue, the headings are **35°, 55°, 75°,
and 95°**. Two questions follow. Where do beetles *tend* to head under these
conditions? And where is the *next* beetle likely to go? Bayesian inference
answers both with probability distributions instead of single numbers, so
the answer also says how sure we can be.

## Start with a model for the headings

Use a [von Mises distribution](math/von-mises.md), the circular counterpart
of the normal distribution. Its **mean direction** $\mu$ describes where
headings tend to cluster, and its **concentration** $\kappa$ describes how
tightly they cluster. Because it lives on the circle, 359° and 1° are
treated as close neighbors.

In this simulated example each beetle contributes one heading. To focus on
learning the mean direction, we assume the headings are independent and fix
their concentration at $\kappa=2$. A full analysis would estimate the
concentration too, and the [regression guide](regression-basics.md) shows
how.

## Three ingredients: prior, likelihood, posterior

1. **Prior: what we believe before the data.** Beetles in this arena often
   orient toward the cue, so we give more weight to mean directions near
   0°. The prior is a broad von Mises distribution with concentration 2,
   so directions far from the cue remain possible.
2. **Likelihood: what the data say.** For every candidate mean direction,
   ask how probable the four observed headings would be if that were the
   true mean. Candidates near the middle of the observations explain them
   best, so the likelihood peaks at 65°.
3. **Posterior: what we believe after the data.** Multiply the prior by
   the likelihood at every candidate direction, then rescale so the result
   integrates to one. The posterior peaks at 53°, between the prior's
   preference and the data's. Its width shows how uncertain we still are.

![Left: a compass with four headings, the prior centre at 0°, and a posterior mean arrow at 53° with a 90% highest density interval arc from 19° to 86°. Right: prior, scaled likelihood and posterior densities on a common axis, with the posterior's 90% interval shaded.](assets/bayes-heading-update.svg)

The right-hand panel unrolls the circle into a line from −90° to 180° so
the three curves can be compared directly. The ticks along the bottom mark
the four headings. The likelihood is rescaled to unit area for display;
only its shape matters.

The shaded band is the **90% highest density interval (HDI)**: the
narrowest range of directions that holds 90% of the posterior probability.
Here it runs from 19° to 86°. Given the model, the prior and these four
headings, there is a 90% probability that the beetles' mean direction lies
in that range. That is a direct statement about the quantity of interest,
which is the main practical appeal of a Bayesian analysis.

## Seeing the update as adding arrows

For this model the update has an exact geometric form. Represent each
heading as an arrow whose length equals the heading concentration, 2, and
the prior as an arrow of length 2 pointing at the cue. Lay the arrows tip
to tail. The sum points in the **posterior mean direction**, and its length
is the **posterior concentration**.

![A grey prior arrow of length 2 points at the cue. Four teal arrows of length 2 follow tip to tail at 35°, 55°, 75° and 95°. The violet sum points at 53°. A dashed arrow for the data alone points at 65°.](assets/bayes-vector-sum.svg)

The picture shows why the prior matters less as data accumulate. Every new
heading adds another arrow of length 2, while the prior arrow stays the
same length. The headings also add up efficiently only when they agree; if
they pointed every which way, their arrows would cancel and the prior would
keep more influence.

The same arithmetic lets you explore prior strength. A prior arrow of
length 0 is a flat prior that expresses no preference. A long prior arrow
pulls the posterior strongly toward the cue.

![Posterior densities for prior strengths 0, 2 and 8, with means of 65°, 53° and 31° and 90% highest density intervals that narrow and shift toward the cue as the prior strengthens.](assets/bayes-prior-strength.svg)

With only four headings, the choice between these priors changes the
answer noticeably. That is not a flaw: it is an honest report that four
headings are not much information. The [prior guide](priors.md) shows how
to choose priors that express what is biologically plausible.

```python
from cmath import exp, phase
from math import degrees, radians

headings = [35, 55, 75, 95]
heading_kappa = 2
data_vector = heading_kappa * sum(exp(1j * radians(h)) for h in headings)

for prior_strength in (0, 2, 8):
    posterior = data_vector + prior_strength  # prior arrow points at 0°
    print(f"prior {prior_strength}: mean {degrees(phase(posterior)):.1f}°, "
          f"concentration {abs(posterior):.1f}")
```

## Predict a new heading

The posterior describes uncertainty about the **mean direction**. A new
beetle will not walk exactly along the mean, though; individual headings
scatter around it with concentration 2. To predict the **next beetle's
heading**:

1. draw a plausible mean direction from the posterior, then
2. draw a heading from a von Mises distribution with that mean and the
   heading concentration.

Repeating both steps many times builds the **posterior predictive
distribution**.

![The posterior for the mean direction is narrow, with a 90% highest density interval from 19° to 86°. The posterior predictive density for the next beetle's heading has the same centre but its 90% interval runs from −36° to 141°.](assets/bayes-heading-prediction.svg)

The predictive interval is much wider than the interval for the mean,
because it combines two sources of variation: uncertainty about where the
mean is, and the beetle-to-beetle scatter around it. Collecting more
headings shrinks the first source toward zero, but not the second. Even
with thousands of beetles, an individual heading stays as variable as the
beetles themselves.

## Check what the model can reproduce

A model can be precise and still wrong. Simulating data from it and
comparing the simulations with the real observations is the most direct
way to find out.

- **Before fitting, simulate from the prior.** Draw a mean direction from
  the prior, simulate four headings around it, and repeat. Do the
  simulated sets look like something beetles in this arena could plausibly
  do? If not, the prior or the model needs rethinking before you see the
  data.
- **After fitting, simulate from the posterior.** Repeat the exercise with
  mean directions drawn from the posterior and compare summaries of the
  simulated sets with the same summaries of the observed headings.

![Left: circular means of four headings simulated from the prior spread widely around the cue, while posterior simulations centre near 53°; the observed mean of 65° lies within them. Right: MRLs of simulated sets; the observed MRL of 0.93 sits in the upper tail, with 18% of posterior simulations at least as tight.](assets/bayes-predictive-check.svg)

Choose summaries that probe different parts of the model. The circular
mean checks the mean direction: the observed 65° sits comfortably inside
the posterior simulations. The [MRL](angle-basics.md#where-do-the-headings-point-and-how-tightly-do-they-cluster)
checks the concentration. Rotating every heading does not change the MRL,
so this check is unaffected by the mean direction and tests the assumed
$\kappa=2$ directly. The observed headings are tighter than most simulated
sets but not unusually so; 18% of simulations are at least as tight. If
that share were close to zero, it would suggest that the assumed
concentration is too low.

In a real study, reproduce the sampling design when you simulate: the same
number of animals, the same number of observations per animal, and the
same conditions.

## Next steps

- Let predictors change both the mean direction and the concentration in
  the [visual regression guide](regression-basics.md).
- [Run the MCMC explorer](mcmc.md) to watch four chains draw samples from
  posteriors like the ones above, for models that have no exact formula.
- Fit the [circular regression tutorial](examples.md#the-tutorial) in
  Python or R, including predictive checks on simulated headings.
