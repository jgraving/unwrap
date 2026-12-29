# Choosing priors for circular models

Priors in a [circular regression](regression-basics.md) state which
rotations and which levels of consistency are plausible before any headings
are observed. This page covers each kind of parameter in turn and ends with
a way to check what your priors imply before fitting. Model angles
are in radians, but the figures label them in degrees. For the full treatment,
see the priors appendices of the [unwrap paper](index.md#citation).

## Mean direction and angular change

When any baseline direction is plausible, use a prior that is flat around
the circle. The package provides this as `CircularUniformPrior()`. It is a
von Mises distribution with a concentration so close to zero that every
direction is equally likely. If an earlier experiment
instead locates a cue at 45°, a von Mises prior centered there can encode
that information. Its concentration describes your uncertainty about the
**population mean direction**. Animals can still scatter widely around it.

![Left: a ring plot of two priors on the baseline direction, one flat and one peaking at a cue at 45°. Right: mean direction against the predictor on a wrapped axis. Two slopes reach the same heading of 90° at predictor one, but the steeper one wraps through an extra full turn.](assets/prior-angles.svg#only-light)
![Left: a ring plot of two priors on the baseline direction, one flat and one peaking at a cue at 45°. Right: mean direction against the predictor on a wrapped axis. Two slopes reach the same heading of 90° at predictor one, but the steeper one wraps through an extra full turn.](assets/prior-angles-dark.svg#only-dark)

*The cue-centered prior has concentration 4. The two slopes for the predictor
differ by a full turn per unit, so data from only the ends of the predictor
range do not identify which one is correct: both predict a 90° shift. Halfway,
they predict 45° and −135°.*

For a binary treatment, a single signed rotation in $[-\pi,\pi)$ describes
the contrast. A zero-centered von Mises slope prior favors small turns as
its concentration increases. For a continuous predictor, the slope is an
angular **rate** and can exceed $\pi$ radians per unit. A zero-centered
Normal prior allows these rates. With a standardized predictor, try
standard deviations from $\pi/4$ to $\pi$ and check how many turns each
implies over the predictor range you actually measured. A slope of $\pi/2$,
for example, is a quarter turn per predictor standard deviation.

## Concentration on the scale of observed headings

The model draws its concentration intercept $\alpha_0$ and slope $\alpha_1$ on
the real line, then maps them to positive values through
$\kappa(x)=\log(1+\exp(\alpha_0+\alpha_1x))$. Center the intercept prior on
the softplus inverse of the concentration you expect. A symmetric Normal prior
centered at 1 gives a median baseline concentration of 1.31, and one centered
at 3 gives 3.05. Avoid putting much mass near $\kappa=0$: there almost every
heading is equally likely, and the data contain little information about the
mean direction.

![A softplus curve maps the fifth, fiftieth and ninety-fifth percentiles of a Normal prior to concentrations 0.8, 2 and 3.5. A ring plot shows the corresponding heading distributions growing narrower.](assets/prior-concentration.svg#only-light)
![A softplus curve maps the fifth, fiftieth and ninety-fifth percentiles of a Normal prior to concentrations 0.8, 2 and 3.5. A ring plot shows the corresponding heading distributions growing narrower.](assets/prior-concentration-dark.svg#only-dark)

*A Normal intercept prior centered at `inverse_softplus(2.0)` with standard
deviation 1. Its middle 90% allows anything from broadly scattered to fairly
tight headings.*

For the slope $\alpha_1$, a zero-centered Normal prior with standard
deviation 0.5 is a reasonable start for a standardized predictor. At
$\kappa=2$, a one-unit increase with $\alpha_1=0.5$ takes $\kappa$ to 2.45,
but the same slope gives a different change from a different starting
value. Scales of 1–3 allow larger changes. Check the heading spread implied
at both ends of your design before choosing one.

## Between-animal concentration of mean directions

In a [hierarchical model](math/multilevel-circular-glms.md), the angular offset of animal $i$
can have a $\mathrm{vonMises}(0,\kappa_\mu)$ prior. High $\kappa_\mu$ pulls
animal **mean directions** together. The within-animal concentration, $\kappa$,
describes the scatter of an animal's **headings** around its mean direction. Each animal can repeat its own
heading reliably even if the animals move in different directions.

![Three cumulative hyperpriors on the between-animal concentration, and a ring plot of the resulting densities of directional offsets. The half-Normal example allows much wider offsets than either log-normal example.](assets/prior-between-animals.svg#only-light)
![Three cumulative hyperpriors on the between-animal concentration, and a ring plot of the resulting densities of directional offsets. The half-Normal example allows much wider offsets than either log-normal example.](assets/prior-between-animals-dark.svg#only-dark)

*Each implied density averages over its whole hyperprior, so it shows
how far a new animal's baseline direction could sit from the population
direction (0°).*

A prior on a parameter of another prior, such as $\kappa_\mu$ here, is
called a hyperprior. To set a LogNormal hyperprior on $\kappa_\mu$, pick the central 95%
interval $[L,U]$ you find plausible. On the natural-log scale, the mean is
$(\log L+\log U)/2$ and the standard deviation is
$(\log U-\log L)/(2\times1.96)$.

Unless earlier data show that your animals agree closely, start from
LogNormal($\log 10$, 1). It puts 95% of its mass between about 1.4 and 71,
from animals whose mean directions differ widely to animals that almost share
one direction.

We [simulated](https://github.com/jgraving/unwrap/tree/main/assets/paper_figures/simulation_recovery)
5 to 40 animals and fitted them with this hyperprior. The table shows how often
the 90% intervals contained the true value. 99% of the fits converged.

| True $\kappa_\mu$ | Interval for | Contained the true value |
| --- | --- | --- |
| 3 (animals differ widely) | $\kappa_\mu$ | 98% with 5 animals, 91% with 40 |
| 3 (animals differ widely) | Population direction | 81% with 5 animals, 90% with 40 |
| 30 (animals agree closely) | $\kappa_\mu$ | 82–92% |

A hyperprior that puts little mass on small $\kappa_\mu$ makes animals look
more alike than they are. Its intervals can then miss the true values,
especially with few animals.

### When a model does not sample

Before you change the priors or the model, do the usual checks:

- **Find out what fails.** See which parameters have divergences, a high
  $\hat R$ or a low effective sample size, and whether one chain or all of them
  are affected. Compute the [diagnostics of angles](math/diagnostics.md) on the
  circle, and those of mixtures after ordering the components.
- **Check the data and the model code.** Angles should be in radians with the
  same zero and sense of rotation, continuous predictors standardized, and headings
  assigned to the right animals. [Simulate from the priors](#simulate-before-fitting)
  to see whether they imply what you intended. If the cause is still unclear,
  fit a simpler model and add one part at a time.
- **Check the sampler settings.** A low effective sample size alone may only
  need more draws. For a few divergences, try a longer warmup and a higher target
  acceptance rate, and for a chain that is stuck, other starting values.
  Gaussian offsets often sample better in a non-centered parameterization.

If the problem remains, the cause is often the model itself. The remedy then
depends on what fails:

- **The population direction and $\kappa_\mu$ fail together.** When $\kappa_\mu$
  can be close to zero, the animals' directions are nearly uniform and the data
  hardly identify the population direction. If the animals do not share a
  direction, leave the population direction out, as for the
  [beetles](notebooks/beetle_light_pollution.ipynb) with the light off.
- **The animals' directions or $\kappa_\mu$ sample slowly.** Integrate the
  directions out with a [marginal von Mises model](math/marginal-von-mises.md),
  as for the [zebras](notebooks/zebra_group_escape.ipynb) before and after the
  approach. This model does not cover mixtures.
- **Chains drift through full turns.** This can happen when the population
  direction is an unbounded number with a flat prior. A Normal(0, $2\pi$) prior
  prevents it and is still almost uniform once wrapped onto the circle.
- **$\kappa_\mu$ still does not sample.** As a last resort, tighten its hyperprior in small
  steps, and use the widest one that samples, as for the
  [locust decision](notebooks/locust_decision.ipynb) models. A tight hyperprior
  can override the data and make animals look more alike than they are, so
  report the choice and which conclusions depend on it.

[jgraving/unwrap#738](https://github.com/jgraving/unwrap/issues/738) lists every
hyperprior that we tried in the example studies.

If your conclusion depends on the hyperprior, fit the model with a second one
and compare. If a fit fails its checks, report the hyperprior and the
diagnostics, and do not read its estimates. The [MCMC diagnostics](mcmc.md)
page explains the checks.

For a **Gaussian** animal-specific slope, or an animal-specific offset
added to the concentration predictor before the softplus, model
the offset as $\mathrm{Normal}(0,\tau^2)$ and give its standard deviation
$\tau$ a half-Normal or half-Student-$t$ prior. Here *small* $\tau$ pools
animals together. For angular offsets, *large* $\kappa_\mu$ pools them.
The half-Normal example in the figure illustrates what happens if a scale
prior favoring small numbers is applied to a concentration. When several
Gaussian offsets vary together, for example an animal's intercept and its
slope, give each offset its own scale prior and give the correlations between
them an LKJ prior, the standard prior on a correlation matrix in PyMC and Stan.

## Mixture weights for individual animals

In a [two-component mixture](math/mixtures.md), $\omega_i$ is the
mixture weight of component 1 for animal $i$. An animal with $\omega_i=0.5$
moves in the directions of both components equally often. One with
$\omega_i=0.98$ almost always moves in the direction of component 1. A prior on the logit of
$\omega_i$ distinguishes these behaviors even when the two groups of
headings look similar after pooling animals.

![Central 95% intervals for mixture weights widen toward zero and one as logit standard deviation increases. A ring plot shows that an animal with weight 0.50 has two equal peaks, while weight 0.98 makes one peak dominant.](assets/prior-mixture.svg#only-light)
![Central 95% intervals for mixture weights widen toward zero and one as logit standard deviation increases. A ring plot shows that an animal with weight 0.50 has two equal peaks, while weight 0.98 makes one peak dominant.](assets/prior-mixture-dark.svg#only-dark)

*Both von Mises components have concentration 6. The mean direction is +90° for
component 1 and −90° for component 2. Only the weight differs.*

Use tighter Normal offsets on the logit scale when you expect each animal to
switch between strategies, and wider or heavier-tailed offsets when you expect
different animals to commit to different strategies. A baseline prior centered at
$\operatorname{logit}(0.9)$ gives a median weight of 0.9 when one strategy is
expected to dominate. Mixtures with more than two components are much harder to
specify and fit, and are not covered here; see [More than two
components](math/mixtures.md#more-than-two-components).

## Simulate before fitting

Simulate whole experiments with the proposed priors. A flat prior for the
baseline direction can make headings pooled across simulations look uniform
even when the animals within each simulated experiment are tightly aligned.
Compute a circular summary *inside each experiment*, then examine its spread
across experiments. This example uses priors from this page (a uniform
baseline direction, a Normal($0,\pi/2$) angular slope, and the concentration
priors above) with three standardized predictor values and 20 headings per
value.

```python
import numpy as np

rng = np.random.default_rng(163)
x = np.array([-1.0, 0.0, 1.0])
n_sim = 2000
# One shared set of coefficients per hypothetical experiment.
beta0 = rng.uniform(-np.pi, np.pi, (n_sim, 1))
beta1 = rng.normal(0, np.pi / 2, (n_sim, 1))
alpha0 = rng.normal(np.log(np.expm1(2.0)), 1, (n_sim, 1))
alpha1 = rng.normal(0, 0.5, (n_sim, 1))
mu = (beta0 + beta1 * x + np.pi) % (2 * np.pi) - np.pi
kappa = np.logaddexp(0, alpha0 + alpha1 * x)
headings = rng.vonmises(mu[..., None], kappa[..., None], (n_sim, len(x), 20))
mrl = np.abs(np.mean(np.exp(1j * headings), axis=-1))

for value, sample in zip(x, mrl.T):
    lower, median, upper = np.quantile(sample, [0.05, 0.5, 0.95])
    print(f"x={value:+.0f}  median MRL {median:.2f}  (90% range {lower:.2f}–{upper:.2f})")
```

At baseline the median simulated [mean resultant length](circular-data-basics.md) is
0.72, with 90% of experiments between 0.36 and 0.88. Check that this range covers
the directional consistency you would expect in a group of that size, then repeat
with your predictor range and trial counts. For a hierarchical model, draw each
animal's offset once and reuse it for all of its trials. For a mixture, also check
the fraction of animals with weights below 0.1 or above 0.9. These checks need no
observations or fitted chains. The [MCMC explainer](mcmc.md) shows how observed
headings then update a prior.
