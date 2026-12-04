# Reading a circular regression

Suppose a beetle leaves an arena several times with a light off and several
more times with it on. Three questions follow. Does the light **turn** the
beetle? Does it make the beetle's exits more **repeatable**? And do **all
beetles** respond alike? A circular regression answers all three from the
same set of headings. This page shows what such a model estimates and how
to read its output.

## A cue can turn headings, tighten them, or do both

A circular generalized linear model (GLM) assigns a [von Mises
distribution](math/von-mises.md) to the heading observed on each trial. The
distribution has two parameters, and a predictor can act on each of them
separately.

- The **mean direction** $\mu$ is where the peak points. A change in $\mu$
  is a **turn**.
- The **concentration** $\kappa$ is how sharp the peak is. A change in
  $\kappa$ is a change in **consistency**: animals head the same way more
  or less reliably.

![Three ring plots share a grey light-off density centred at −45° with concentration 2. Turning moves the amber light-on peak to +45° with the same shape. Tightening keeps the peak at −45° and raises the concentration to 6. The combined effect does both.](assets/regression-cue-effects.svg)

Each plot is a compass, with 0° at the top and bearings increasing
clockwise. Densities are drawn outward from the inner ring, which marks
zero, so the farther a curve reaches toward the rim at a bearing, the more
likely headings are in that direction. Starting at a ring rather than the
centre keeps the peaks from being squeezed into a crowded middle. The grey
curve is the same in every panel: with the light off, headings cluster
around −45° with $\kappa=2$. The amber curve shows the light on. In the left panel the light rotates the whole distribution by
90° without changing its shape. In the middle panel the peak stays at −45°
but becomes taller and narrower. In the right panel both happen.

These are different biological effects. A light that turns beetles changes
*where* they go. A light that tightens headings changes *how reliably* they
go there, as you might expect if it gives them a better reference. A model
that estimates only the mean direction cannot tell the middle panel from
no effect at all.

## Two equations, one set of headings

With `cue` coded as 0 for off and 1 for on, a distributional GLM writes one
linear equation for each parameter:

$$
\begin{aligned}
\mu(x) &= \operatorname{wrap}(\beta_0+\beta_1 x),\\
\kappa(x) &= \operatorname{softplus}(\alpha_0+\alpha_1 x).
\end{aligned}
$$

The [inverse links](links.md) translate each linear predictor onto the
scale its parameter needs. `wrap` keeps $\mu$ on the circle, and
`softplus` keeps $\kappa$ positive. That gives each coefficient a direct
reading.

- $\beta_0$ is the mean direction with the light off.
- $\beta_1$ is the **turn** caused by the light, in radians. In the right
  panel it is $+\pi/2$, a quarter turn clockwise.
- $\alpha_0$ sets the concentration with the light off, before the
  softplus transformation.
- $\alpha_1$ is the change in consistency, also on the scale before
  softplus. In the right panel the concentration rises from 2 to 6.

Setting $\alpha_1=0$ gives the left panel. Setting $\beta_1=0$ while
keeping the concentration effect gives the middle panel.

The same equations work for a **continuous** predictor, such as light
intensity or wind speed. Then the model supplies a whole heading
distribution at every predictor value.

![Left: ninety simulated headings on a polar plot whose radius is the predictor, from −1.5 at the inner ring to 1.5 at the rim. The mean direction spirals clockwise from about −95° to +55°, and the band holding 90% of headings narrows from almost the whole circle to about ±60°. Right: the concentration rises from about 0.3 to 3 across the same range.](assets/regression-continuous.svg)

The left panel keeps headings on the circle and uses the radius for the
predictor: the lowest value sits on the inner ring and the highest at the
rim. Each dot is one trial. The blue line is the mean direction, which
spirals clockwise as the predictor increases. The shaded band holds 90% of
headings at each predictor value. Near the inner ring, where the
concentration is low, the band covers almost the whole circle. Toward the
rim it narrows to about ±60° as the concentration rises (right panel). The
scatter of the simulated headings follows the band.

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
draw and compare the replicated headings with the data in each condition.
Can the model reproduce both their circular mean and their
[MRL](angle-basics.md#where-do-the-headings-point-and-how-tightly-do-they-cluster)?
The [MCMC explorer](mcmc.md) shows how a sampler produces the draws.

## How repeated headings share information

Experiments usually record several trials from each animal. Treating those
trials as independent overstates how much we know, because animals differ.
A circular generalized linear mixed model (GLMM) keeps the cue effects and
adds parameters for individual animals.

For animal $i$, the baseline direction becomes $\operatorname{wrap}(\beta_0+b_i)$
and its cue response $\beta_1+b_{1i}$. A separate offset $a_i$ in
$\operatorname{softplus}(\alpha_0+a_i+\alpha_1 x)$ lets some beetles be
more consistent than others under the same light. The offsets come from
shared **population distributions**, whose spread is estimated from the
data. If animals turn out to be very similar, the offsets are small; if
they differ, the offsets are large.

This structure produces **partial pooling**. Each animal's estimate is a
compromise between its own data and the population. To see the mechanics,
hold the cue fixed and look at one animal's mean direction.

![Two ring plots. Both animals' own headings average −135°, and the population of animal means is centred on 165°. With two headings the posterior for the animal's mean is pulled across the ±180° seam to about −171°, with a 90% highest density interval of ±36°. With twelve headings it stays near −145°, with an interval of ±19°.](assets/regression-partial-pooling.svg)

Both animals have the same observed circular mean, −135°. Suppose the
population mean is known to be 165°, animals' own means scatter around it
with concentration 5, and each animal's headings scatter around its own
mean with concentration 2. The dashed grey curve is the population
distribution of animal means, the dashed amber line is the animal's own
circular mean, and the blue curve is the posterior for the animal's mean
direction, with its 90% HDI as an arc.

- With **two headings**, the data are weak, so the estimate is pulled most
  of the way to the population mean, across the ±180° seam, to −171°. The
  interval is wide.
- With **twelve headings**, the data dominate. The estimate stays near the
  animal's own mean, at −145°, and the interval is half as wide.

With both concentrations known, the arithmetic is simple arrow addition.
Each heading contributes an arrow of length 2 (the within-animal
concentration) pointing along it, and the population contributes an arrow
of length 5 (the between-animal concentration) pointing at 165°. Their sum
points in the animal's estimated direction, and its length is the
posterior concentration. With more headings, the animal's own arrows
outweigh the population arrow.

The same thing happens across a whole study. Animals measured only a few
times are pulled strongly toward the population. Animals measured many
times keep estimates close to their own data.

![A polar plot with one ring per animal, from 2 headings on the innermost ring to 30 on the outermost. Arrows run from each animal's own circular mean to its partially pooled estimate. Animals with few headings move furthest toward the population mean of 165° and have wide 90% intervals; animals with many headings barely move.](assets/regression-shrinkage.svg)

Each ring is one animal, ordered from the fewest headings (inside) to the
most (outside). Open amber circles are the animals' own circular means,
blue dots are the partially pooled estimates, and the arcs are 90% HDIs.

This **shrinkage** is a feature. An animal's raw mean from two headings is
an unreliable guess, and borrowing from the population makes it more
accurate on average. In a fitted model the population mean and spread are
uncertain too and are learned along with everything else; the
[GLMM mathematical guide](math/glmms.md) covers both circular offsets and
offsets on the linear predictor scale.

### Predicting for known and new animals

- For a beetle **already measured**, use its fitted offsets.
- For a **new beetle**, draw a fresh set of offsets from the population
  distribution in each posterior draw, and reuse them across that beetle's
  simulated trials.

The difference matters. Predictions for a new animal include the
animal-to-animal variation, so they are wider. Keeping the same offsets
across a simulated beetle's trials preserves the distinction between how
steadily one beetle points and how much preferred headings vary across
beetles.

## Next steps

Fit the simulated GLM in [Python](../notebooks/circular_regression.ipynb)
or [R](../notebooks_r/circular_regression.ipynb). For repeated
observations, the [beetle
study](examples.md#artificial-light-reorients-nocturnal-dung-beetles)
shows how animal-level effects enter a real model.
