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
animal **mean directions** together. The concentration within animals, $\kappa$,
describes the scatter of an animal's **headings** around its mean direction. Each animal can repeat its own
heading reliably even if the animals move in different directions.

![Three cumulative hyperpriors on the concentration between animals, and a ring plot of the resulting densities of directional offsets. The half-Normal example allows much wider offsets than either log-normal example.](assets/prior-between-animals.svg#only-light)
![Three cumulative hyperpriors on the concentration between animals, and a ring plot of the resulting densities of directional offsets. The half-Normal example allows much wider offsets than either log-normal example.](assets/prior-between-animals-dark.svg#only-dark)

*Each implied density averages over its whole hyperprior, so it shows
how far a new animal's baseline direction could sit from the population
direction (0°).*

A prior on a parameter of another prior, such as $\kappa_\mu$ here, is
called a hyperprior. To set a LogNormal hyperprior on $\kappa_\mu$, pick the central 95%
interval $[L,U]$ you find plausible. On the natural-log scale, the mean is
$(\log L+\log U)/2$ and the standard deviation is
$(\log U-\log L)/(2\times1.96)$. An interval of 10–100 gives a median of
31.6 and a log-scale SD of 0.59. A median of 30 with log-scale SD 0.1 puts
95% between about 25 and 36, a much firmer assumption about how strongly
animals are pooled. If your conclusion depends on that assumption, refit
with a broader hyperprior and compare.

A broader hyperprior can stop the model from sampling at all. Prior mass
at low $\kappa_\mu$ lets the animal offsets spread toward uniform, and once
they are nearly uniform the population direction is no longer identified:
any rotation of it can be undone by rotating every offset. The sampler then
wanders along that ridge, with divergences, high $\hat R$ and very low
effective sample sizes. The risk is highest when animals really do
disagree, with few animals, and in models with many offsets or a mixture
likelihood, which often need a log-normal hyperprior with most of its mass
on large concentrations. The dung beetles of the
[beetle example](notebooks/beetle_light_pollution.ipynb) disagree with the
light off. In a model with one direction offset per beetle and lighting
condition
([jgraving/unwrap#523](https://github.com/jgraving/unwrap/issues/523)),
when the hyperprior on each condition's $\kappa_\mu$ was widened from
LogNormal($\log 30$, 0.5) to LogNormal($\log 5$, 1), the light-off $\kappa_\mu$ fell to about 0.9 and the fit failed (1,933
divergences in 8,000 draws, $\hat R$ up to 1.55). Run the sensitivity
refit where it samples cleanly. Where it cannot, report the hyperprior and
the diagnostics of the refit, and do not read its estimates. Use the
[MCMC diagnostics](mcmc.md) to tell the two cases apart.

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

![Central 95% intervals for mixture weights widen toward zero and one as logit standard deviation increases. A ring plot shows that an animal with mixture weight 0.50 has two equal peaks, while mixture weight 0.98 makes one peak dominant.](assets/prior-mixture.svg#only-light)
![Central 95% intervals for mixture weights widen toward zero and one as logit standard deviation increases. A ring plot shows that an animal with mixture weight 0.50 has two equal peaks, while mixture weight 0.98 makes one peak dominant.](assets/prior-mixture-dark.svg#only-dark)

*Both von Mises components have concentration 6. The mean direction is +90° for
component 1 and −90° for component 2. Only the mixture weight differs.*

Use tighter Normal offsets on the logit scale when you expect each animal
to switch between strategies, and wider or heavier-tailed offsets when
you expect different animals to commit to different strategies. A baseline prior
centered at $\operatorname{logit}(0.9)$ gives a median mixture weight of 0.9 when
one strategy is expected to dominate. Mixtures with more than two
components are much harder to specify and fit, and are not covered here;
see [More than two components](math/mixtures.md#more-than-two-components).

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
0.72, with 90% of experiments between 0.36 and 0.88. Check that this range
covers the directional consistency you would expect in a group of that
size, then repeat with your predictor range and trial counts. For a hierarchical
model, draw each animal's offset once and reuse it for all of its trials.
For a mixture, also check the fraction of animals with mixture weights below
0.1 or above 0.9. These checks need no observations or fitted chains.
The [MCMC explainer](mcmc.md) shows how observed headings then update a prior.
