---
title: Visual glossary
---

# Visual glossary

Short definitions of the terms used across these docs and the paper, each
with a small picture of what the term means. Every entry links to the page
that explains it in full. The pictures are schematic and drawn from
simulated data.

<nav class="uw-gloss-index" aria-label="Glossary terms" markdown>
[Alignment](#alignment-and-polarization) ·
[Autocorrelation](#autocorrelation) ·
[Bessel functions](#bessel-functions) ·
[Circular data](#circular-data) ·
[Circular uniform](#circular-uniform-distribution) ·
[Circular variance](#circular-variance) ·
[Concentration (κ)](#concentration) ·
[Contrast](#contrast) ·
[Divergence](#divergent-transition) ·
[ELPD](#elpd) ·
[ESS](#effective-sample-size-ess) ·
[GLM](#generalized-linear-model-glm) ·
[Goalward component](#goalward-component) ·
[HDI](#highest-density-interval-hdi) ·
[Heading, bearing, track](#heading-bearing-and-track) ·
[Hierarchical bootstrap](#hierarchical-bootstrap) ·
[Interaction](#interaction) ·
[Intercept and slope](#intercept-and-slope) ·
[Label switching](#label-switching-and-identifiability) ·
[Linear predictor (η)](#linear-predictor) ·
[Link function](#link-function) ·
[LOIO](#leave-one-individual-out-loio) ·
[LOO-CV](#leave-one-out-cross-validation-loo-cv) ·
[MCMC](#mcmc-hmc-and-nuts) ·
[Mean direction (μ)](#mean-direction) ·
[Mean resultant length](#mean-resultant-length-mrl) ·
[Mixture model](#mixture-model) ·
[Multilevel model](#multilevel-hierarchical-model) ·
[Pareto k̂](#psis-and-pareto-k) ·
[Partial pooling](#partial-pooling) ·
[Posterior predictive check](#posterior-predictive-check) ·
[Predictive density and mass](#predictive-density-and-predictive-mass) ·
[Prior, likelihood, posterior](#prior-likelihood-and-posterior) ·
[PSIS](#psis-and-pareto-k) ·
[Radian](#radian) ·
[Rediscretization](#rediscretization-and-step-length) ·
[R-hat](#r-hat) ·
[Softplus](#softplus) ·
[Unimodal, bimodal, axial](#unimodal-bimodal-and-axial) ·
[Unit vector](#unit-vector) ·
[von Mises distribution](#von-mises-distribution) ·
[Wrapping](#wrapping-and-the-circular-modulo)
</nav>

## Angles and circular summaries

<div class="uw-gloss" markdown>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Headings as dots on a circle, where 0° and 360° meet.](assets/glossary/circular-data.svg#only-light)
![Headings as dots on a circle, where 0° and 360° meet.](assets/glossary/circular-data-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Circular data

Observations on a circle, where values a full turn apart (360° or 2π
radians) are the same. Compass headings, time of day, day of year and
phase are all circular. Statistics that treat them as numbers on a line
go wrong near wherever the circle is cut.

[Circular data basics](circular-data-basics.md#angles-are-periodic)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![An arc as long as the radius, subtending one radian.](assets/glossary/radian.svg#only-light)
![An arc as long as the radius, subtending one radian.](assets/glossary/radian-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Radian

The unit of angle used inside every model and helper: the angle at which
the arc is as long as the radius, about 57.3°. A full turn is 2π radians,
a half turn π. Convert with $\theta_{\text{rad}} = \theta_{\deg}\,\pi/180$.

[Choose a reference and convert to radians](circular-data-basics.md#choose-a-reference-and-convert-to-radians)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A track of positions, the heading of the last step, and the bearing to a goal.](assets/glossary/heading-bearing-track.svg#only-light)
![A track of positions, the heading of the last step, and the bearing to a goal.](assets/glossary/heading-bearing-track-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Heading, bearing and track

A **track** (trajectory) is the sequence of an animal's tracked positions.
A **heading** is the direction it moves or faces, here the direction of one
step. A **bearing** is the direction of one place seen from another, such as
the bearing to a goal or the bearing at which a beetle leaves an arena.

[Rediscretizing trajectories](rediscretization.md) ·
[Probability of heading toward a goal](heading-toward-a-goal.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![An arrow of length one with components cos θ and sin θ.](assets/glossary/unit-vector.svg#only-light)
![An arrow of length one with components cos θ and sin θ.](assets/glossary/unit-vector-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Unit vector

A vector of length 1. The angle $\theta$ corresponds to the unit vector
$(\cos\theta, \sin\theta)$, which has no discontinuity: 350° and −10° give
the same vector. Circular summaries average these vectors rather than the
angles.

[Angles as unit vectors](circular-data-basics.md#angles-as-unit-vectors)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Headings on a circle and the direction of their mean vector.](assets/glossary/mean-direction.svg#only-light)
![Headings on a circle and the direction of their mean vector.](assets/glossary/mean-direction-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Mean direction

The circular counterpart of the arithmetic mean: the direction of the
average unit vector, $\bar\theta = \operatorname{atan2}\bigl(\sum\sin\theta_i,
\sum\cos\theta_i\bigr)$. In a von Mises model the mean direction $\mu$ is
also the direction of highest density. It is undefined when the vectors
cancel.

[Mean direction and mean resultant length](circular-data-basics.md#mean-direction-and-mean-resultant-length)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A long mean vector for clustered headings and a short one for spread headings.](assets/glossary/mean-resultant-length.svg#only-light)
![A long mean vector for clustered headings and a short one for spread headings.](assets/glossary/mean-resultant-length-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Mean resultant length (MRL)

The length of the average unit vector,
$\bar R = \sqrt{\bar C^2 + \bar S^2}$ with $\bar C$ and $\bar S$ the mean
cosine and sine. It runs from 1, all headings identical, to 0, when the
vectors cancel. A value near 0 can mean scattered headings or two opposite
clusters, so look at the data too.

[Circular data basics](circular-data-basics.md#a-low-mrl-does-not-tell-you-which-pattern-you-have)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Mean resultant length rising and circular variance falling as κ grows.](assets/glossary/circular-variance.svg#only-light)
![Mean resultant length rising and circular variance falling as κ grows.](assets/glossary/circular-variance-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Circular variance

A measure of spread, $V = 1 - \bar R$, from 0 (no spread) to 1. It falls
as the concentration $\kappa$ rises. Also called directional variance. It is
not the variance of the angles as numbers.

[Concentration and circular variation](math/von-mises.md#concentration-and-circular-variation)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A sawtooth: the wrapped value restarts at −π each time it passes π.](assets/glossary/wrapping.svg#only-light)
![A sawtooth: the wrapped value restarts at −π each time it passes π.](assets/glossary/wrapping-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Wrapping and the circular modulo

Bringing any angle back into one turn,
$\operatorname{wrap}(\eta) = \bigl((\eta + \pi) \bmod 2\pi\bigr) - \pi$, so
that it lies in $[-\pi, \pi)$. The models leave mean directions
**unwrapped** while fitting and wrap draws, predictions and contrasts only
to report them (`circular_modulo`).

[Wrapping for reporting](links.md#wrapping-for-reporting-the-circular-modulo)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Ring plots of a unimodal, a bimodal and an axial density.](assets/glossary/modality.svg#only-light)
![Ring plots of a unimodal, a bimodal and an axial density.](assets/glossary/modality-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Unimodal, bimodal and axial

A **unimodal** distribution has one preferred direction; a **bimodal** one
has two; an **axial** one has two opposite peaks, as for animals moving
back and forth along one line. A single von Mises is unimodal, so two
directions call for a mixture.

[Mixture extensions](math/mixtures.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A densely sampled track resampled into equal-length steps.](assets/glossary/rediscretization.svg#only-light)
![A densely sampled track resampled into equal-length steps.](assets/glossary/rediscretization-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Rediscretization and step length

Resampling a track into steps of equal length (the **step length**) before
taking headings. Steps of equal length give each part of the path equal
weight whatever the animal's speed. A step long enough that successive
turning angles are no more correlated than when shuffled no longer
oversamples the path. Successive headings remain partly dependent, which
longer steps reduce but do not remove.

[Rediscretizing trajectories](rediscretization.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Correlation between headings falling as steps get further apart.](assets/glossary/autocorrelation.svg#only-light)
![Correlation between headings falling as steps get further apart.](assets/glossary/autocorrelation-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Autocorrelation

Correlation between observations close together in a sequence, such as
successive headings along one track (serial dependence). The models
treat headings as independent given the predictors, so strong
autocorrelation makes uncertainty look smaller than it is.

[Choosing the step length](rediscretization.md#choosing-the-step-length) ·
[Correlated steps example](notebooks/correlated_steps.ipynb)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A polarized group with arrows pointing one way, and a disordered group.](assets/glossary/alignment.svg#only-light)
![A polarized group with arrows pointing one way, and a disordered group.](assets/glossary/alignment-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Alignment and polarization

How far a group heads the same way at one moment. **Polarization**, an order
parameter of collective motion, is the mean resultant length of the group's
headings. How closely the *mean directions* of individuals agree over many
headings is a different quantity, the
[between-individual concentration](#concentration), $\kappa_\mu$.

[Locust marching example](notebooks/locust_marching.ipynb)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A heading and its projection on the goal direction.](assets/glossary/goalward.svg#only-light)
![A heading and its projection on the goal direction.](assets/glossary/goalward-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Goalward component

The part of a movement directed toward a goal: the step's projection on
the goal direction, $\cos(\theta - \theta_{\text{goal}})$ for a unit step.
A heading within ±90° of the goal has a positive goalward component, even
when it is far from pointing straight at the goal.

[Choose the sector from the question](heading-toward-a-goal.md#choose-the-sector-from-the-question) ·
[Bat homing example](notebooks/bat_homing.ipynb)
</div>
</div>

</div>

## The von Mises distribution and mixtures

<div class="uw-gloss" markdown>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A von Mises density with its peak at μ.](assets/glossary/von-mises.svg#only-light)
![A von Mises density with its peak at μ.](assets/glossary/von-mises-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### von Mises distribution

The circular counterpart of the normal distribution, and the likelihood
for headings in every model here:
$p(y \mid \mu, \kappa) = \dfrac{\exp\bigl(\kappa\cos(y - \mu)\bigr)}{2\pi I_0(\kappa)}$.
It has a mean direction $\mu$ and a concentration $\kappa$.

[The von Mises distribution](math/von-mises.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Three von Mises densities with κ of 0.5, 2 and 8.](assets/glossary/concentration.svg#only-light)
![Three von Mises densities with κ of 0.5, 2 and 8.](assets/glossary/concentration-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Concentration

How tightly headings cluster around the mean direction, the parameter
$\kappa \ge 0$ of the von Mises. Larger $\kappa$ gives a sharper peak; at
$\kappa = 0$ every direction is equally likely. Report it as a mean
resultant length, $I_1(\kappa)/I_0(\kappa)$, which is easier to read.

A multilevel model has a **within-individual concentration**, $\kappa$, of the
headings around each individual's mean direction, and a **between-individual
concentration**, $\kappa_\mu$, of these mean directions around the population's.

[Concentration and circular variation](math/von-mises.md#concentration-and-circular-variation) ·
[Reading concentration effects](links.md#reading-concentration-effects) ·
[Between-animal concentration](math/multilevel-circular-glms.md#circular-offsets-between-animal-concentration)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![I0 and I1 growing with κ, and their ratio rising from 0 toward 1.](assets/glossary/bessel.svg#only-light)
![I0 and I1 growing with κ, and their ratio rising from 0 toward 1.](assets/glossary/bessel-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Bessel functions

The modified Bessel functions $I_0(\kappa)$ and $I_1(\kappa)$ appear in the
von Mises density and its moments. $I_0$ makes the density integrate to
one, and the **Bessel ratio** $I_1(\kappa)/I_0(\kappa)$ is the expected mean
resultant length of a von Mises with concentration $\kappa$
(`resultant_length_from_concentration`).

[Concentration and circular variation](math/von-mises.md#concentration-and-circular-variation)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A flat ring density with headings spread all around.](assets/glossary/uniform.svg#only-light)
![A flat ring density with headings spread all around.](assets/glossary/uniform-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Circular uniform distribution

Every direction equally likely, density $1/2\pi$. It is a von Mises with
$\kappa = 0$, the null hypothesis of the Rayleigh test, the uniform
component of a von Mises–uniform mixture, and a common prior for a mean
direction (`CircularUniformPrior`).

[Coming from classical tests](classical-tests.md) ·
[Mean direction priors](priors.md#mean-direction-and-angular-change)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A mixture of a von Mises component and a uniform component.](assets/glossary/mixture.svg#only-light)
![A mixture of a von Mises component and a uniform component.](assets/glossary/mixture-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Mixture model

A distribution made of several component distributions. The **mixture
weight** of a component is the probability that a heading comes from it, and
the weights sum to one. In a von Mises–uniform mixture, the von Mises component
describes the directed headings and the uniform component the undirected ones.
A mixture of two von Mises components describes headings around two directions.
Predictors can change the mixture weights.

The **posterior component probability**, also called the **responsibility**, is
the probability that one particular heading came from a component, given its
angle. The mixture weight is the same probability before the angle is known.

[Mixture extensions](math/mixtures.md) ·
[Mixture weight priors](priors.md#mixture-weights-for-individual-animals)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Two mixture components exchanging labels halfway through sampling.](assets/glossary/label-switching.svg#only-light)
![Two mixture components exchanging labels halfway through sampling.](assets/glossary/label-switching-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Label switching and identifiability

A parameter is **identifiable** when different values give different
distributions of the data. Mixture components are not identifiable by
their labels alone: swapping them gives the same fit, so chains can
**switch labels**. Ordering or distinct priors fix the labels.

[Component labels and interpretation](math/mixtures.md#component-labels-and-interpretation)
</div>
</div>

</div>

## Regression and multilevel models

<div class="uw-gloss" markdown>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Predictors, linear predictor, inverse link, and the von Mises parameters.](assets/glossary/glm.svg#only-light)
![Predictors, linear predictor, inverse link, and the von Mises parameters.](assets/glossary/glm-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Generalized linear model (GLM)

A regression in which predictors combine additively into a linear
predictor, an inverse link maps it to a parameter of the outcome's
distribution, and the outcome follows that distribution. A circular GLM
has one linear predictor for $\mu$ and one for $\kappa$.

[Circular GLMs](math/circular-glms.md) ·
[Visual guide to circular regression](regression-basics.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A straight line of η against a predictor, passing beyond ±π.](assets/glossary/linear-predictor.svg#only-light)
![A straight line of η against a predictor, passing beyond ±π.](assets/glossary/linear-predictor-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Linear predictor

The weighted sum of predictors, $\eta = \beta_0 + \beta_1 x_1 + \dots$,
written $\eta_\mu$ for the mean direction and $\eta_\kappa$ for the
concentration. It can take any real value; the inverse link turns it into
a valid parameter.

[Two regression equations, one angular outcome](math/circular-glms.md#two-regression-equations-one-angular-outcome)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A line with its intercept at x = 0 and its slope as rise per unit of x.](assets/glossary/intercept-slope.svg#only-light)
![A line with its intercept at x = 0 and its slope as rise per unit of x.](assets/glossary/intercept-slope-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Intercept and slope

The coefficients of a linear predictor. The **intercept** $\beta_0$ is its
value when every predictor is zero (the reference condition); a
**slope** $\beta_1$ is its change for a one-unit increase in a predictor.
For $\mu$ a slope is an angle per unit; for $\kappa$ it is on the
pre-softplus scale.

[Example: a cue can affect direction and consistency separately](math/circular-glms.md#example-a-cue-can-affect-direction-and-consistency-separately)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![The identity link for μ and the softplus link for κ.](assets/glossary/link-function.svg#only-light)
![The identity link for μ and the softplus link for κ.](assets/glossary/link-function-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Link function

The function $g$ connecting a parameter to its linear predictor; its
inverse $g^{-1}$ maps $\eta$ to the parameter. Here the mean direction
uses the **identity** link, because the von Mises is already periodic in
$\mu$, and the concentration uses **softplus** or **log** to keep
$\kappa > 0$. A mixture weight uses **logit** to stay between 0 and 1.

[Links and wrapping](links.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Softplus straightening out where exp grows ever more steeply.](assets/glossary/softplus.svg#only-light)
![Softplus straightening out where exp grows ever more steeply.](assets/glossary/softplus-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Softplus

The default inverse link for concentration, $\kappa = \log(1 + e^{\eta})$. Like the
exponential it keeps $\kappa$ positive, but it grows like $\eta$ itself
for large $\eta$, which keeps gradients stable for the sampler. Its
inverse, `inverse_softplus`, puts a prior value of $\kappa$ on the
$\eta$ scale.

[Concentration: softplus or log](links.md#concentration-softplus-or-log)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Two lines with different slopes for control and treatment.](assets/glossary/interaction.svg#only-light)
![Two lines with different slopes for control and treatment.](assets/glossary/interaction-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Interaction

A term letting the effect of one predictor depend on another, such as a
slope that differs between conditions ($x_1 \times x_2$ in a formula).
Interpret it through predictions at chosen predictor values rather than
coefficient by coefficient.

[Locust marching example](notebooks/locust_marching.ipynb)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Posteriors for two conditions and the posterior of their difference.](assets/glossary/contrast.svg#only-light)
![Posteriors for two conditions and the posterior of their difference.](assets/glossary/contrast-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Contrast

A comparison computed from the posterior, such as the difference in mean
direction or concentration between two conditions. Compute it draw by
draw, wrap angular contrasts, and summarize the resulting distribution
with a mean and an HDI.

[Getting the numbers](reporting.md#getting-the-numbers) ·
[Beetle light pollution example](notebooks/beetle_light_pollution.ipynb)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Individual mean directions scattered around a population mean.](assets/glossary/multilevel.svg#only-light)
![Individual mean directions scattered around a population mean.](assets/glossary/multilevel-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Multilevel (hierarchical) model

A model for repeated measures, in which each individual (or group) has its
own coefficients: population-level values plus individual **offsets**, the
group- or individual-level effects. The mixed-model literature calls them
random effects, but in a Bayesian model every parameter is a random
variable. The offsets come from a shared distribution whose spread is
estimated, so the model describes both the population and each individual.

[Multilevel circular GLMs](math/multilevel-circular-glms.md) ·
[Choose the level of prediction](math/multilevel-circular-glms.md#choose-the-level-of-prediction)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Individual estimates pulled toward the population mean, most for small samples.](assets/glossary/partial-pooling.svg#only-light)
![Individual estimates pulled toward the population mean, most for small samples.](assets/glossary/partial-pooling-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Partial pooling

The compromise a multilevel model makes between fitting each individual
alone (no pooling) and ignoring individual differences (complete
pooling). Individual estimates are **shrunk** toward the population, most
for individuals with few observations or unusual values.

[How repeated headings share information](regression-basics.md#how-repeated-headings-share-information) ·
[Partial pooling on the predictor scale](math/multilevel-circular-glms.md#partial-pooling-on-the-predictor-scale)
</div>
</div>

</div>

## Bayesian inference

<div class="uw-gloss" markdown>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A broad prior and a likelihood combining into a narrower posterior.](assets/glossary/prior-posterior.svg#only-light)
![A broad prior and a likelihood combining into a narrower posterior.](assets/glossary/prior-posterior-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Prior, likelihood and posterior

The **prior** states what is plausible for a parameter before the data.
The **likelihood** scores how well each value explains the observed
headings. The **posterior**, proportional to their product, is what the
analysis reports: every value's plausibility after the data.

[Prior, likelihood and posterior](bayes-basics.md#prior-likelihood-and-posterior-in-parameter-space) ·
[Choosing priors](priors.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![The observed MRL inside the distribution of MRLs from simulated data sets.](assets/glossary/posterior-predictive-check.svg#only-light)
![The observed MRL inside the distribution of MRLs from simulated data sets.](assets/glossary/posterior-predictive-check-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Posterior predictive check

A check that the fitted model can reproduce the data. Simulate new data
sets from the **posterior predictive distribution** (headings predicted
with parameters drawn from the posterior) and compare a summary, such as
the mean direction or MRL, with the observed value.

[Check what the model can reproduce](bayes-basics.md#check-what-the-model-can-reproduce)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Individuals resampled with replacement, then observations within each.](assets/glossary/hierarchical-bootstrap.svg#only-light)
![Individuals resampled with replacement, then observations within each.](assets/glossary/hierarchical-bootstrap-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Hierarchical bootstrap

A resampling estimate of the uncertainty in an observed summary that
respects repeated measures: resample individuals with replacement, then
observations within each chosen individual. The examples compare these
intervals with posterior predictive ones in their checks.

[Check, evaluate and compare](workflow.md#3-check-evaluate-and-compare)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A skewed posterior with its 90% highest density interval shaded.](assets/glossary/hdi.svg#only-light)
![A skewed posterior with its 90% highest density interval shaded.](assets/glossary/hdi-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Highest density interval (HDI)

The narrowest interval holding a given share of the posterior, 90%
throughout these docs. Every value inside is more probable than every
value outside. For angles it is an arc on the circle (`circ_hdi`).

[Getting the numbers](reporting.md#getting-the-numbers)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A predicted density, its height at a goal, and the shaded mass within ±30° of it.](assets/glossary/predictive-density.svg#only-light)
![A predicted density, its height at a goal, and the shaded mass within ±30° of it.](assets/glossary/predictive-density-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Predictive density and predictive mass

Two ways to test a directional hypothesis with a fitted model. The
**predictive density** is the height of the predicted heading
distribution at a hypothesized direction, compared with the uniform
$1/2\pi$. The **predictive mass** is the probability of a heading within a
sector around it, such as ±30°.

[Probability of heading toward a goal](heading-toward-a-goal.md) ·
[The density at the goal](heading-toward-a-goal.md#the-density-at-the-goal)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Three MCMC chains converging during warm-up and then mixing.](assets/glossary/mcmc.svg#only-light)
![Three MCMC chains converging during warm-up and then mixing.](assets/glossary/mcmc-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### MCMC, HMC and NUTS

**Markov chain Monte Carlo** draws samples from the posterior by taking
steps whose long-run distribution is the posterior. Several **chains**
run from different starts, and early **warm-up** draws are discarded.
**Hamiltonian Monte Carlo** uses gradients to take long steps; **NUTS**
tunes their length automatically.

[MCMC explorer](mcmc.md) ·
[Why gradients matter](links.md#why-gradients-matter)
</div>
</div>

</div>

## Diagnostics and model comparison

<div class="uw-gloss" markdown>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Two chains a full turn apart look unconverged as a line but agree on the circle.](assets/glossary/rhat.svg#only-light)
![Two chains a full turn apart look unconverged as a line but agree on the circle.](assets/glossary/rhat-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### R-hat

A convergence diagnostic ($\hat R$) comparing the spread between chains
with the spread within them; values near 1 (below 1.01) mean the chains
agree. Chains for an angle can settle a full turn apart, so angular
parameters need the **circular R-hat** (`circular_rhat`, `Rhat_unwrap`).

[Circular diagnostics](math/diagnostics.md)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A slowly moving trace with low ESS and a well-mixed trace with high ESS.](assets/glossary/ess.svg#only-light)
![A slowly moving trace with low ESS and a well-mixed trace with high ESS.](assets/glossary/ess-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Effective sample size (ESS)

The number of independent draws that would carry as much information as
the correlated MCMC draws. Low ESS means noisy posterior summaries. Aim
for bulk and tail ESS of at least 400, with the circular version for
angles (`circular_ess`).

[The circular R-hat and ESS](math/diagnostics.md#the-circular-r-hat-and-ess)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A funnel-shaped posterior with divergent transitions at its narrow neck.](assets/glossary/divergence.svg#only-light)
![A funnel-shaped posterior with divergent transitions at its narrow neck.](assets/glossary/divergence-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Divergent transition

A warning from HMC that its simulated path left the posterior, usually in
a region of sharp curvature such as the neck of a multilevel funnel. Any
divergences mean parts of the posterior may be missed; reparameterize or
revisit priors rather than ignore them.

[MCMC explorer](mcmc.md) ·
[What R-hat cannot show](math/diagnostics.md#what-r-hat-cannot-show)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![Three models compared by ELPD difference with standard errors.](assets/glossary/elpd.svg#only-light)
![Three models compared by ELPD difference with standard errors.](assets/glossary/elpd-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### ELPD

The **expected log predictive density**: how well a model is expected to
predict new data, summed over observations. Higher is better. Compare
models by their ELPD difference relative to its standard error; a
difference of a few standard errors is clear.

[Leave-one-individual-out](math/multilevel-circular-glms.md#leave-one-individual-out)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![A fit without one observation, scored on that left-out observation.](assets/glossary/loo.svg#only-light)
![A fit without one observation, scored on that left-out observation.](assets/glossary/loo-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Leave-one-out cross-validation (LOO-CV)

Estimating ELPD by leaving each observation out in turn, fitting to the
rest, and scoring the prediction for the left-out one. Refitting once per
observation is too slow, so in practice it is approximated from a single
fit with PSIS.

[Leave-one-individual-out](math/multilevel-circular-glms.md#leave-one-individual-out)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![One Pareto k-hat per observation, with two above the 0.7 threshold.](assets/glossary/pareto-k.svg#only-light)
![One Pareto k-hat per observation, with two above the 0.7 threshold.](assets/glossary/pareto-k-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### PSIS and Pareto k̂

**Pareto smoothed importance sampling** reweights the posterior draws to
mimic a fit without one observation (or individual), stabilizing the
weights by smoothing their largest values. The **Pareto $\hat k$** of each
estimate flags when this fails: above 0.7 the estimate is unreliable
(`pareto_k_report`).

[Leave-one-individual-out](math/multilevel-circular-glms.md#leave-one-individual-out)
</div>
</div>

<div class="uw-gloss__entry" markdown>
<div class="uw-gloss__art" markdown>
![All observations of one individual held out together.](assets/glossary/loio.svg#only-light)
![All observations of one individual held out together.](assets/glossary/loio-dark.svg#only-dark)
</div>
<div class="uw-gloss__text" markdown>
### Leave-one-individual-out (LOIO)

Cross-validation that holds out all of one individual's observations at
once, so the score measures prediction for a new individual rather than
for a new heading from a known one. Used to compare multilevel models
(`loo_group_marginal`, then `compare_elpd`, or `compare_group_loo` in R).

[Leave-one-individual-out](math/multilevel-circular-glms.md#leave-one-individual-out) ·
[Zebra group escape example](notebooks/zebra_group_escape.ipynb)
</div>
</div>

</div>
