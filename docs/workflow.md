---
title: Analysis workflow
---

# Analysis workflow

An analysis with `unwrap` goes through four stages, from the experiment to
the conclusions. The stages are those of the paper's graphical abstract.
Select a stage in the figure to see what happens in it, or read the
sections below in order.

<!-- Interactive figure (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="workflow" data-root="../"></div>

The stages are not strictly one after another. A failed check in stage 3
sends you back to the model in stage 2, and the conclusions of stage 4
usually suggest the next experiment.

## 1. Design, collect and preprocess

Start by deciding what one observation is. A heading can be a single
bearing per trial, such as the direction in which a beetle leaves an
arena, or one of many headings taken from a tracked path.

- Record which animal and which condition each heading belongs to. Most
  experiments measure each animal several times, and the models describe this
  grouping with separate parameters for each animal.
- Store angles in radians with one convention for zero and for the
  direction of rotation. [Circular data basics](circular-data-basics.md) explains the
  conventions and why angles cannot be averaged like ordinary numbers.
- For tracked animals, resample each track at a fixed step length and
  take the direction of each step as one heading.
  [Rediscretizing trajectories](rediscretization.md) explains why and how
  to choose the step length.
- Match the design to a model before collecting data, if you can.
  [Choose a circular model](choose-a-model.md) lists the question each
  model answers and a worked example for each.

## 2. Specify the model and fit it

A circular regression has two formulas. One describes the mean direction
$\mu$ and one describes the concentration $\kappa$, which measures how
tightly headings cluster around the mean.

- Write the predictors of each formula, and add individual effects when
  animals are measured more than once. The
  [visual guide to circular regression](regression-basics.md) shows what
  each term does, and the mathematical guide gives the equations for
  [GLMs](math/circular-glms.md), [multilevel GLMs](math/multilevel-circular-glms.md) and
  [mixtures](math/mixtures.md).
- Choose priors for the directions, the concentrations and the variation
  between animals. [Choosing priors](priors.md) gives defaults and shows
  what each prior implies for headings.
- Sample the posterior with MCMC. The [MCMC explorer](mcmc.md) shows four
  chains fitting a circular model. Setup is described for
  [Python](getting-started.md) and [R](getting-started-r.md).

## 3. Check, evaluate and compare

Check the fit before reading any result from it.

- Confirm that the chains agree. Angles need the circular R-hat and
  effective sample size, because the ordinary versions misread chains
  that sit on either side of ±180°. See
  [Circular diagnostics](math/diagnostics.md).
- Compare headings simulated from the fitted model with the observed
  headings. [Bayesian basics](bayes-basics.md#check-what-the-model-can-reproduce)
  shows such a predictive check, and
  [`predictive_check`](reference/python/predictive.md#unwrap.predictive.predictive_check)
  runs one for your own data.
- Compare candidate models by how well each predicts the headings of
  animals left out of the fit, as described under
  [leave-one-individual-out](math/multilevel-circular-glms.md#leave-one-individual-out).

If a check fails, return to stage 2 and change the model, not the sampler
settings alone.

## 4. Summarize and interpret

Report results on scales that a reader can interpret without knowing the
model.

- Give mean directions in degrees and differences between conditions as
  wrapped angles, each with an interval.
- Translate concentration into mean resultant length or circular standard
  deviation, or into the
  [probability of heading toward a goal](heading-toward-a-goal.md).
- Say whether a prediction is for the population, for an animal that was
  measured, or for a new animal. The
  [visual guide to circular regression](regression-basics.md) explains the
  difference.
- [Report your analysis](reporting.md) has a checklist, a methods
  paragraph to adapt and example results sentences. The
  [worked examples](examples.md) show complete analyses.
