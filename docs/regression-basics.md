# Reading a circular regression

Consider beetles that each leave an arena several times with a light off
and several times with it on. A circular regression can estimate from the
same headings whether the light rotates the mean heading, whether it makes
headings more consistent, and how much individual beetles differ in their
response. This page shows what such a model estimates and how to read its
output.

## A cue can rotate headings, concentrate them, or do both

A circular generalized linear model (GLM) assigns a [von Mises
distribution](math/von-mises.md) to the heading observed on each trial. The
distribution has two parameters, and a predictor can act on each of them
separately.

- The **mean direction** $\mu$ is the direction of the peak. A change in $\mu$
  is a **rotation**.
- The **concentration** $\kappa$ is how sharp the peak is. A change in
  $\kappa$ is a change in **consistency**: animals head the same way more
  or less reliably.

![Three ring plots share a grey light-off density centred at −45° with concentration 2. Rotating moves the amber light-on peak to +45° with the same shape. Increasing the concentration keeps the peak at −45° and raises it to 6. The combined effect does both.](assets/regression-cue-effects.svg#only-light)
![Three ring plots share a grey light-off density centred at −45° with concentration 2. Rotating moves the amber light-on peak to +45° with the same shape. Increasing the concentration keeps the peak at −45° and raises it to 6. The combined effect does both.](assets/regression-cue-effects-dark.svg#only-dark)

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
- $\beta_1$ is the **rotation** caused by the light, in radians. In the
  figure it is $+\pi/2$, 90° clockwise.
- $\alpha_0$ sets the concentration with the light off, before the
  softplus transformation.
- $\alpha_1$ is the change in consistency, also on the scale before
  softplus. In the figure it raises the concentration from 2 to 6.

A pure rotation has $\alpha_1=0$, and a pure change in concentration has $\beta_1=0$.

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
top. As the predictor increases, the mean direction rotates clockwise and the
rising concentration narrows the range of likely headings from almost the
whole circle to about ±60°. The two equations
above describe both changes.

### Fit it yourself

The sliders are the four coefficients of the two equations. The circle shows
the distribution of headings at one value of the predictor.

<!-- Interactive figure (docs/javascripts/lab/lessons.js). -->
<div class="uw-lab-mount" data-lab="regression"></div>

## Treatments with more than two levels

A treatment with several levels enters the same equations through
**indicator** (dummy) variables. Suppose beetles walk under an open sky,
with the sky shaded, or under a polarization filter. With the open sky as
the **reference level**, the model has one indicator for each of the
other levels, equal to 1 for trials in that condition and 0 otherwise:

$$
\mu = \beta_0 + \beta_{\text{shaded}}\,[\text{shaded}] + \beta_{\text{filter}}\,[\text{filter}].
$$

- $\beta_0$ is the mean direction under the open sky.
- $\beta_{\text{shaded}}$ and $\beta_{\text{filter}}$ are each a **rotation
  from the reference**, in radians.
- The rotation between the two non-reference conditions is not a coefficient.
  Compute $\operatorname{wrap}(\beta_{\text{filter}}-\beta_{\text{shaded}})$
  within each posterior draw.

The concentration equation gets its own indicators in the same way. Which
level is the reference changes what the coefficients mean, not the fitted
headings, so choose the control condition. In Bambi, `bmb.Formula("heading ~ sky",
"kappa ~ sky")` uses the first level of a pandas `Categorical`, and in brms
the first level of a `factor`. Writing `heading ~ 0 + sky` instead gives one
coefficient per condition, each that condition's own mean direction, which
suits a [circular uniform prior](priors.md) on every condition.

## Treatments and continuous predictors together

Experiments often combine a treatment with a continuous predictor. Suppose
the beetles walk in wind of varying speed, with an open or a shaded sky.
Code the sky as $g=0$ (open) or $g=1$ (shaded), and standardize the wind
speed $x$ so that 0 is the average wind. The mean direction is then

$$
\mu(x,g) = \beta_0 + \beta_1 x + \beta_2 g + \beta_3\,x g .
$$

Writing out each group shows what the coefficients do.

$$
\begin{aligned}
\text{open sky:}\quad \mu(x,0) &= \beta_0 + \beta_1 x,\\
\text{shaded sky:}\quad \mu(x,1) &= (\beta_0+\beta_2) + (\beta_1+\beta_3)\,x.
\end{aligned}
$$

Each group has its own straight line. $\beta_2$ changes the **intercept**:
it is the rotation between the groups at average wind. The **interaction**
$\beta_3$ changes the **slope**: it is how much faster, in radians per
standard deviation of wind, the shaded beetles rotate as the wind rises.

![Three panels of mean direction against standardized wind speed from −2 to 2. The grey reference line for beetles with an open sky rises from −70° to +10°. Left: the amber line for shaded beetles is parallel and 90° higher, a change in intercept only. Middle: the amber line crosses the grey one at average wind and rises more steeply, from −170° to +110°, a change in slope only. Right: the amber line is 90° higher at average wind and also steeper, so it rises from −80° and passes the ±180° seam near 1.7 standard deviations.](assets/regression-treatment-interaction.svg#only-light)
![Three panels of mean direction against standardized wind speed from −2 to 2. The grey reference line for beetles with an open sky rises from −70° to +10°. Left: the amber line for shaded beetles is parallel and 90° higher, a change in intercept only. Middle: the amber line crosses the grey one at average wind and rises more steeply, from −170° to +110°, a change in slope only. Right: the amber line is 90° higher at average wind and also steeper, so it rises from −80° and passes the ±180° seam near 1.7 standard deviations.](assets/regression-treatment-interaction-dark.svg#only-dark)

The three panels are three biological answers.

- **Different intercept** ($\beta_3=0$). Shading causes the beetles to rotate by
  the same angle at every wind speed, and the wind rotates both groups at
  the same rate. The lines are parallel, and the treatment effect is one number.
- **Different slope** ($\beta_2=0$). The groups agree at average wind,
  but shaded beetles follow the wind more strongly, as expected if they
  rely on it when they cannot see the sky. The lines cross at $x=0$.
- **Both**. Shading rotates the beetles and also changes how they respond
  to the wind. The rotation between the groups is different at every wind
  speed.

The arrows mark the rotation between the groups. In general it is

$$
\operatorname{wrap}\bigl(\mu(x,1)-\mu(x,0)\bigr)=\operatorname{wrap}(\beta_2+\beta_3 x),
$$

so with an interaction, "the treatment effect" only has a meaning at a
stated wind speed. Report it at a few values that matter, such as the
average, the calmest and the windiest conditions, computing it within each
posterior draw. In "Different intercept and slope", the shaded line leaves the top of the
axis and re-enters at the bottom: the direction keeps rotating past ±180°,
and the rotation between the groups is still measured on the circle.

Two points help when reading these coefficients.

- **Where zero is matters.** $\beta_2$ is the rotation at $x=0$. With a
  standardized predictor that is the average wind. With wind in m/s, it
  would be the rotation in still air, which may be outside the data. Center or
  standardize continuous predictors before reading $\beta_2$ on its own.
- **Keep the intercept term.** A slope-only model forces the groups to
  share a direction at $x=0$, a claim that depends on where zero is. Fit
  the full interaction and let the posterior of $\beta_2$ show whether it
  is near zero.

In a formula, `wind * sky` is shorthand for `wind + sky + wind:sky`, where
`wind:sky` is the interaction. In Bambi with `unwrap` links,

```python
bmb.Formula("heading ~ wind * sky", "kappa ~ wind * sky")
```

and in brms, `bf(heading ~ wind * sky, kappa ~ wind * sky)` with
`family = unwrap_von_mises`. The same structure works for concentration,
and the two equations can differ: shading might change the rate of rotation
without changing consistency.

### Interactions on concentration

An interaction in the concentration equation changes the slope of
$\eta_\kappa=\alpha_0+\alpha_1x+\alpha_2g+\alpha_3xg$, before softplus.
Because softplus bends, a treatment effect on $\kappa$ itself varies with
the predictor even when $\alpha_3=0$.

![Two panels against standardized wind speed. Left: the concentration linear predictors of the two groups are parallel lines one unit apart. Right: after softplus the concentrations are not parallel. The shaded group's concentration is about 0.4 higher at −1.5 standard deviations and about 0.9 higher at +1.5.](assets/regression-treatment-concentration.svg#only-light)
![Two panels against standardized wind speed. Left: the concentration linear predictors of the two groups are parallel lines one unit apart. Right: after softplus the concentrations are not parallel. The shaded group's concentration is about 0.4 higher at −1.5 standard deviations and about 0.9 higher at +1.5.](assets/regression-treatment-concentration-dark.svg#only-dark)

Here $\alpha_2=1$ with no interaction, yet shading raises $\kappa$ by
about 0.4 in light wind and 0.9 in strong wind. So report differences in
predicted $\kappa$, or in mean resultant length, at stated predictor
values, and read $\alpha_3$ as a change in the slope of $\eta_\kappa$, not
of $\kappa$. The zebra group escape study ([Python](../notebooks/zebra_group_escape.ipynb)
· [R](../notebooks_r/zebra_group_escape.ipynb)) fits this kind of
interaction on concentration: the effect of speed and distance on how closely zebras
follow their neighbors can change after a person approaches.

## What a Bayesian fit estimates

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
2. Measure the rotation as $\operatorname{wrap}(\mu(1)-\mu(0))$ and the change
   in consistency as $\kappa(1)-\kappa(0)$. Wrapping matters: a move from
   170° to −175° is a rotation of 15° clockwise, not 345° anticlockwise.
3. Summarize each quantity across draws with its posterior mean and 90%
   highest density interval.

To **check the fit**, simulate a new heading for every trial from each
draw and check that the replicated headings match the circular mean and
the [MRL](circular-data-basics.md#mean-direction-and-mean-resultant-length)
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

<!-- Interactive figure (docs/javascripts/lab/lessons.js). -->
<div class="uw-lab-mount" data-lab="pooling"></div>

The same thing happens across a whole study. Animals measured only a few
times are pulled strongly toward the population. Animals measured many
times keep estimates close to their own data.

![Six animals recorded with 2 to 30 headings, plotted as the difference from the population mean of 165°. Arrows run from each animal's own circular mean to its partially pooled estimate. Animals with few headings move furthest toward the population mean and have wide 90% intervals, while animals with many headings barely move.](assets/regression-shrinkage.svg#only-light)
![Six animals recorded with 2 to 30 headings, plotted as the difference from the population mean of 165°. Arrows run from each animal's own circular mean to its partially pooled estimate. Animals with few headings move furthest toward the population mean and have wide 90% intervals, while animals with many headings barely move.](assets/regression-shrinkage-dark.svg#only-dark)

This is **shrinkage**. An animal's raw mean from two headings is a noisy
estimate, and pooling with the population makes it more accurate on average.
In a fitted model the population mean and spread are uncertain too and are
estimated together with all other parameters. The [multilevel GLM
guide](math/multilevel-circular-glms.md) covers both circular offsets and offsets on the linear
predictor scale.

### A cue can act within individuals, between them, or both

With repeated headings there are two concentrations, and a cue can change
either one.

- **Within individuals**, $\kappa$ is how closely an animal's headings follow its
  own mean direction. Raising it makes each animal more consistent.
- **Between individuals**, $\kappa_\mu$ is how closely the animals' mean directions
  agree with each other. Raising it brings the animals onto a shared direction.

![Four ring plots of the headings of seven animals, with their mean directions as dots inside the ring. Without the cue the curves are broad and the mean directions are spread out. When the cue makes individuals more consistent, the curves become narrow but the mean directions stay spread out. When it brings individuals into closer agreement, the curves stay broad but the mean directions sit close together near 0°. With both, the curves are narrow and close together.](assets/regression-within-between.svg#only-light)
![Four ring plots of the headings of seven animals, with their mean directions as dots inside the ring. Without the cue the curves are broad and the mean directions are spread out. When the cue makes individuals more consistent, the curves become narrow but the mean directions stay spread out. When it brings individuals into closer agreement, the curves stay broad but the mean directions sit close together near 0°. With both, the curves are narrow and close together.](assets/regression-within-between-dark.svg#only-dark)

<!-- Shown as buttons by docs/javascripts/lab/lessons.js. The text below is the source. -->
<div class="uw-lab-mount" data-lab="question" data-answer="3"></div>

With a new light on, the headings pooled over all animals are more concentrated. What did the light do?

- **It made each animal more consistent.** That is possible, but the pooled headings would look the same if the animals had come to agree on a direction.
- **It brought the animals onto a shared direction.** That is possible, but the pooled headings would look the same if each animal had become more consistent.
- **The pooled headings cannot tell.** Either change, or both, makes the pooled headings more concentrated. Repeated headings of each animal, and a model with both concentrations, tell them apart.

The two effects have different explanations. A cue that each animal reads in
its own way can make every animal more consistent without giving the group a
shared direction. A cue that all animals read in the same way brings their
mean directions together. Pooling everyone's headings hides the difference,
because either effect makes the pooled headings more concentrated. A model
with both concentrations decomposes the variation: it estimates the
within-animal concentration and the between-animal concentration as separate
parameters.

The floodlight in the [beetle example](notebooks/beetle_light_pollution.ipynb) changes
the agreement between beetles, and the multilevel GLM guide shows [how to put predictors
on both
concentrations](math/multilevel-circular-glms.md#predictors-on-both-concentrations).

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
change the [probability of heading toward a goal](heading-toward-a-goal.md).

Fit the simulated GLM in [Python](../notebooks/circular_regression.ipynb)
or [R](../notebooks_r/circular_regression.ipynb). For repeated
observations, the [beetle
study](examples.md#artificial-light-reorients-nocturnal-dung-beetles)
shows how animal-level effects enter a real model.
