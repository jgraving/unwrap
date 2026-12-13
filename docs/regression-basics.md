# Reading a circular regression

Consider beetles that each leave an arena several times with a light off
and several times with it on. A circular regression can estimate from the
same headings whether the light rotates the mean heading, whether it makes
headings more consistent, and how much individual beetles differ in their
response. This page shows what such a model estimates and how to read its
output.

## A cue can turn headings, concentrate them, or do both

A circular generalized linear model (GLM) assigns a [von Mises
distribution](math/von-mises.md) to the heading observed on each trial. The
distribution has two parameters, and a predictor can act on each of them
separately.

- The **mean direction** $\mu$ is the direction of the peak. A change in $\mu$
  is a **turn**.
- The **concentration** $\kappa$ is how sharp the peak is. A change in
  $\kappa$ is a change in **consistency**: animals head the same way more
  or less reliably.

![Three ring plots share a grey light-off density centred at −45° with concentration 2. Turning moves the amber light-on peak to +45° with the same shape. Increasing the concentration keeps the peak at −45° and raises it to 6. The combined effect does both.](assets/regression-cue-effects.svg#only-light)
![Three ring plots share a grey light-off density centred at −45° with concentration 2. Turning moves the amber light-on peak to +45° with the same shape. Increasing the concentration keeps the peak at −45° and raises it to 6. The combined effect does both.](assets/regression-cue-effects-dark.svg#only-dark)

The polar plots use compass bearings, with 0° at the top and clockwise
positive, and density is drawn outward from the inner ring.

These are different biological effects. A shift in $\mu$ changes where
the beetles go, and an increase in $\kappa$ changes how consistently they
go there, as expected if the light gives them a better reference. A model
of the mean direction alone cannot distinguish an increase in
concentration from no effect.

## Two equations, one set of headings

With `cue` coded as 0 for off and 1 for on, a distributional GLM writes one
linear equation for each parameter:

$$
\begin{aligned}
\mu(x) &= \beta_0+\beta_1 x,\\
\kappa(x) &= \operatorname{softplus}(\alpha_0+\alpha_1 x).
\end{aligned}
$$

The [inverse links](links.md) map each linear predictor onto the scale
of its parameter. $\mu$ uses the identity link (no transformation),
because the von Mises likelihood is periodic, and `softplus` keeps $\kappa$
positive. To report $\mu$, wrap it to $-\pi$ to $\pi$ with
$\operatorname{wrap}$. The coefficients then read as follows.

- $\beta_0$ is the mean direction with the light off.
- $\beta_1$ is the **turn** caused by the light, in radians. In the
  figure it is $+\pi/2$, a quarter turn clockwise.
- $\alpha_0$ sets the concentration with the light off, before the
  softplus transformation.
- $\alpha_1$ is the change in consistency, also on the scale before
  softplus. In the figure it raises the concentration from 2 to 6.

A pure turn has $\alpha_1=0$, and a pure change in concentration has $\beta_1=0$.

The same equations work for a **continuous** predictor, such as light
intensity or wind speed. Then the model supplies a whole heading
distribution at every predictor value.

![Top: ninety simulated headings against a standardized predictor, with the wrapped heading on the vertical axis. The curves are the true values used to simulate the data, not a fit. The mean direction line rises from about −95° to +55°, and the band holding 90% of headings wraps through ±180° at low predictor values and narrows to about ±60° at high values. Bottom: the concentration rises from about 0.3 to 3.](assets/regression-continuous.svg#only-light)
![Top: ninety simulated headings against a standardized predictor, with the wrapped heading on the vertical axis. The curves are the true values used to simulate the data, not a fit. The mean direction line rises from about −95° to +55°, and the band holding 90% of headings wraps through ±180° at low predictor values and narrows to about ±60° at high values. Bottom: the concentration rises from about 0.3 to 3.](assets/regression-continuous-dark.svg#only-dark)

The curves are the true μ(x) and κ(x) used to simulate the headings. No
model has been fitted, so there is no credible interval here. The shaded
band shows where 90% of individual headings fall. The heading axis wraps:
its top and bottom edges, ±180°, are the same
direction, so the band that leaves the bottom on the left re-enters at the
top. As the predictor increases, the mean direction turns clockwise and the
rising concentration narrows the range of likely headings from almost the
whole circle to about ±60°. The two equations
above describe both changes.

## What a Bayesian fit learns

The [Bayesian basics example](bayes-basics.md) updates a prior on one mean
direction and one concentration. A regression does the same thing for all
the coefficients at once. Each candidate set of coefficients implies a $\mu$ and a $\kappa$ for
every trial. The likelihood measures how well those distributions explain
the recorded headings, and the posterior combines it with the [priors on
the coefficients](priors.md).

The result is a set of **posterior draws**: many plausible combinations of
$\beta_0$, $\beta_1$, $\alpha_0$ and $\alpha_1$. Work with the draws
directly, because they keep track of how the estimates vary together. For
the light experiment:

1. For each draw, compute the mean direction and concentration with the
   light off and on.
2. Measure the turn as $\operatorname{wrap}(\mu(1)-\mu(0))$ and the change
   in consistency as $\kappa(1)-\kappa(0)$. Wrapping matters: a move from
   170° to −175° is a turn of 15° clockwise, not 345° anticlockwise.
3. Summarize each quantity across draws with its posterior mean and 90%
   highest density interval.

To **check the fit**, simulate a new heading for every trial from each
draw and check that the replicated headings match the circular mean and
the [MRL](angle-basics.md#mean-direction-and-mean-resultant-length)
of the data in each condition.
The [MCMC explorer](mcmc.md) shows how a sampler produces the draws.

## How repeated headings share information

Experiments usually record several trials from each animal. Treating those
trials as independent overstates how much we know, because animals differ.
A multilevel circular GLM keeps the cue effects and adds parameters for
individual animals.

For animal $i$, the baseline direction becomes $\operatorname{wrap}(\beta_0+b_i)$
and its cue response $\beta_1+b_{1i}$. A separate offset $a_i$ in
$\operatorname{softplus}(\alpha_0+a_i+\alpha_1 x)$ lets some beetles be
more consistent than others under the same light. The offsets come from
shared **population distributions**, whose spread is estimated from the
data. If animals turn out to be very similar, the offsets are small, and if
they differ, the offsets are large.

This structure produces **partial pooling**. Each animal's estimate is a
weighted combination of its own data and the population. The simplest case
is one animal's mean direction with the cue held fixed.

![Two ring plots. Both animals' own headings average −135°, and the population of animal means is centred on 165°. With two headings the posterior for the animal's mean is pulled across the ±180° seam to about −171°, with a 90% highest density interval of ±36°. With twelve headings it stays near −145°, with an interval of ±19°.](assets/regression-partial-pooling.svg#only-light)
![Two ring plots. Both animals' own headings average −135°, and the population of animal means is centred on 165°. With two headings the posterior for the animal's mean is pulled across the ±180° seam to about −171°, with a 90% highest density interval of ±36°. With twelve headings it stays near −145°, with an interval of ±19°.](assets/regression-partial-pooling-dark.svg#only-dark)

Both animals have the same observed circular mean, −135°. Suppose the
population mean is known to be 165°, animals' own means scatter around it
with concentration 5, and each animal's headings scatter around its own
mean with concentration 2.

- With **two headings**, the data are weak, so the estimate is pulled most
  of the way to the population mean, across the ±180° seam, to −171°. The
  interval is wide.
- With **twelve headings**, the data dominate. The estimate stays near the
  animal's own mean, at −145°, and the interval is half as wide.

With both concentrations known, the posterior for the animal's mean is a
von Mises distribution whose parameters come from a vector sum. Each
heading contributes a vector of length 2 (the within-animal concentration)
along its direction, and the population contributes a vector of length 5
(the between-animal concentration) at 165°. The direction of the sum is the
posterior mean direction, and its length is the posterior concentration.
With more headings, the animal's own vectors outweigh the population
term.

The same thing happens across a whole study. Animals measured only a few
times are pulled strongly toward the population. Animals measured many
times keep estimates close to their own data.

![Six animals recorded with 2 to 30 headings, plotted as the turn from the population mean of 165°. Arrows run from each animal's own circular mean to its partially pooled estimate. Animals with few headings move furthest toward the population mean and have wide 90% intervals, while animals with many headings barely move.](assets/regression-shrinkage.svg#only-light)
![Six animals recorded with 2 to 30 headings, plotted as the turn from the population mean of 165°. Arrows run from each animal's own circular mean to its partially pooled estimate. Animals with few headings move furthest toward the population mean and have wide 90% intervals, while animals with many headings barely move.](assets/regression-shrinkage-dark.svg#only-dark)

This is **shrinkage**. An animal's raw mean from two headings is a noisy
estimate, and pooling with the population makes it more accurate on
average. In a fitted model the population mean and spread are
uncertain too and are learned along with everything else. The
[multilevel GLM guide](math/glmms.md) covers both circular offsets and
offsets on the linear predictor scale.

### Predicting for known and new animals

- For a beetle **already measured**, use its fitted offsets.
- For a **new beetle**, draw a fresh set of offsets from the population
  distribution in each posterior draw, and reuse them across that beetle's
  simulated trials.

The difference matters. Predictions for a new animal include the
animal-to-animal variation, so they are wider. Keeping the same offsets
across a simulated beetle's trials preserves the distinction between how
concentrated one beetle's headings are and how much preferred headings vary
across beetles.

## Next steps

See how direction, concentration and individual differences combine to
change the [probability of a heading within a target window](heading-windows.md).

Fit the simulated GLM in [Python](../notebooks/circular_regression.ipynb)
or [R](../notebooks_r/circular_regression.ipynb). For repeated
observations, the [beetle
study](examples.md#artificial-light-reorients-nocturnal-dung-beetles)
shows how animal-level effects enter a real model.
