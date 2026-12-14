---
title: Bayesian circular regression in Python and R
---

<div class="unwrap-brand">
  <img class="unwrap-logo-light" src="assets/unwrap-logo.svg" alt="unwrap — Bayesian circular regression" width="260" height="89">
  <img class="unwrap-logo-dark" src="assets/unwrap-logo-dark.svg" alt="unwrap — Bayesian circular regression" width="260" height="89">
</div>

<!-- Interactive hero (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="hero"></div>

`unwrap` is a package for Bayesian regression on circular data, such as
animal headings, in Python and R. It fits von Mises generalized linear
models (GLMs) and multilevel GLMs, which estimate how the mean direction and
the concentration of headings change with experimental conditions, and how
much individual animals differ. Models are written with PyMC or Bambi in
Python and with brms on CmdStan in R.

Use it to answer questions such as:

- Do animals turn toward a cue?
- Do their headings become more consistent?
- Do individuals respond differently?

<!-- The swap rules ship with the page, so a cached stylesheet cannot show both maps. -->
<style>.unwrap-map-dark{display:none}[data-md-color-scheme="slate"] .unwrap-map-light{display:none}[data-md-color-scheme="slate"] .unwrap-map-dark{display:block}</style>
<object class="unwrap-model-map unwrap-map-light" type="image/svg+xml" data="assets/unwrap-model-map.svg" aria-label="Getting started map. Each box links to a page; the same links appear in the lists on this page and in the model chooser."></object>
<object class="unwrap-model-map unwrap-map-dark" type="image/svg+xml" data="assets/unwrap-model-map-dark.svg" aria-label="Getting started map. Each box links to a page; the same links appear in the lists on this page and in the model chooser."></object>

[Choose a circular model and worked example](choose-a-model.md), or follow the [visual lessons](#learn-the-foundations) in order.

<div class="uw-callout">
<p class="uw-callout__title">Is your outcome an angle?</p>
<p>Circular regression is for an outcome that is an angle, such as a heading. If the periodic quantity is a predictor, such as time of day or season, and the outcome is a count or a rate, you need an ordinary regression with a periodic predictor instead. The daily activity example shows how, in <a href="notebooks/periodic_not_circular/">Python</a> and <a href="notebooks_r/periodic_not_circular/">R</a>.</p>
</div>

## The analysis workflow

An analysis goes through four stages. Select a stage to see what happens
in it and where these docs cover it. The [analysis workflow](workflow.md)
page describes each stage in full.

<!-- Interactive figure (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="workflow" data-more="workflow/"></div>

## Start from what you know

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-art="slope,directed,book,agent" data-label="What you already know"></div>

- **I know regression and GLMs.** The model is a GLM with two formulas, one for mean direction and one for concentration. Next: [Angle basics](angle-basics.md), [visual guide to circular regression](regression-basics.md), [link functions](links.md).
- **I know circular statistics.** Each classical test corresponds to a term in the model. Next: [which term replaces each test](classical-tests.md), [Bayesian basics](bayes-basics.md).
- **I’m new to statistical modeling.** The first two lessons use ten beetle headings and no equations beyond the model itself. Next: [Angle basics](angle-basics.md), [Bayesian basics](bayes-basics.md).
- **I’m using a coding agent.** Give the agent your question and your data, with the Agent Skill or the prompt. Next: [Agent Skill](coding-agents.md), [copyable prompt](coding-agents.md#copyable-prompt).

[Choose a circular model](choose-a-model.md#start-from-what-you-know) has a longer reading path for each.

## Python and R

The tutorial and all the [biological examples](examples.md) fit the same
model to the same observations in each language. Pick the one you already
use.

| | Python | R |
| --- | --- | --- |
| Models written in | **Bambi** formulas or explicit **PyMC** | **brms** formulas, sampled with **CmdStan** |
| Install | `uv add unwrap-circular` or `pip install unwrap-circular` | `remotes::install_github("jgraving/unwrap")` |
| `unwrap` supplies | Softplus concentration link, circular priors, a wrap function for reporting, circular summaries and convergence checks | A von Mises family for brms with the same links, plus the same priors, wrap function, summaries and convergence checks |
| Setup | [Python setup](getting-started.md) | [R setup](getting-started-r.md) |
| Tutorial | [Circular regression in Python](../notebooks/circular_regression.ipynb) | [Circular regression in R](../notebooks_r/circular_regression.ipynb) |
| Reference | [Python API guide](api.md) | [R API guide](api-r.md) |

Each study has a Python notebook and an R notebook that do the same
analysis on the same observations. The two regression tutorials each
simulate their own data from the same design, so their numbers differ
slightly.

## Learn the foundations

Three lessons, in order. Each uses figures you can read without the
equations.

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-ordered data-label="Foundation lessons" data-titles="Headings on a circle|Priors and posteriors|Regression and sampling" data-art="img:angle-basics,img:bayes-update,img:regression-cue-effects"></div>

1. [Read a heading on a circle](angle-basics.md) and connect its mean vector to [von Mises concentration](math/von-mises.md). For tracked animals, see [how trajectories become headings](rediscretization.md).
2. [Update a prior on direction and concentration with ten beetle headings](bayes-basics.md) and learn [how to choose priors](priors.md).
3. [See what GLMs and multilevel GLMs estimate](regression-basics.md), then [watch four MCMC chains fit circular models](mcmc.md).

For an agent-assisted analysis in either language, start with the
[coding-agent prompt](coding-agents.md#copyable-prompt).

## What the models estimate

A **Bayesian generalized linear model (GLM)** relates an outcome such as
heading to predictors such as treatment or neighbor density. The circular GLMs here use a von Mises
distribution, a circular counterpart of the normal distribution, so that 359° and 1° are
treated as nearby directions. Predictors can explain **mean direction** and
**directional concentration** together, which is the direction animals move in and how
tightly their headings cluster.

Most experiments measure each animal more than once. A **multilevel GLM**
(also called a hierarchical model) gives each animal its own baseline and
response, drawn from a shared population, so you learn the population
response and how much individuals differ from it at the same time.

## Start with a biological question

[Use the model map](choose-a-model.md) to match your questions to a model and
find an example in Python or R.

| Your question | What the model describes |
| --- | --- |
| Does a treatment change the direction animals move in? | A change in mean direction |
| Are headings more consistent under one condition? | A change in directional concentration |
| Do individuals differ in their responses? | Animal-specific intercepts or treatment effects in a multilevel GLM |
| Are there two preferred directions? | A mixture of directional distributions |
| Does behavior follow a daily rhythm rather than a compass heading? | A periodic (not circular) regression on time of day |
| What should optimal goal-directed steering do? | The von Mises navigation policy |

The [circular regression tutorial](#python-and-r) generates its own
observations and shows how to fit a model, interpret its predictions, and
check how well it describes the data. The
[visual regression guide](regression-basics.md) shows what GLMs and
multilevel GLMs estimate, and the [Python](api.md#model-formulas-with-bambi)
and [R](api-r.md) guides write them as model formulas.

## Read a fitted model

See [Bayesian basics](bayes-basics.md) for a visual walkthrough from prior
expectations through observed headings to a posterior.

**Mean direction** tells you where observations tend to cluster. **Concentration**
tells you how tightly they cluster. Near zero, directions are nearly uniform,
and larger values mean greater directional consistency. Concentration is not the
same as certainty about an estimated mean. Both estimates have uncertainty.

Bayesian models combine **priors**, which describe plausible parameter values
before fitting, with the **likelihood**, which describes how those parameters
could generate the observed angles. The result is a **posterior distribution**
describing parameter uncertainty given the data and model. The examples show
predicted directions and differences between conditions, together with uncertainty
intervals. Before interpreting a result, check both the sampling diagnostics
and whether observations simulated from the fitted model resemble the measured
behavior. This comparison is a **posterior predictive check**. For angles,
use sampling diagnostics that account for their circular scale: the ordinary
R-hat treats angles as numbers on a line and can report chains that agree on
a direction, but sit a full turn apart, as unconverged
([circular diagnostics](math/diagnostics.md)).

A multilevel GLM also accounts for repeated measurements within animals. This
separates consistency within an animal from alignment between animals. Each
animal's headings can be concentrated around its own mean direction while
the mean directions vary between animals.

## Go further

- [Examples](examples.md): the tutorial, the biological studies, and the method examples.
- [Mathematical guide](math/von-mises.md): build from the von Mises likelihood to GLMs, multilevel GLMs, and mixtures.
- [Circular diagnostics](math/diagnostics.md): why the ordinary R-hat and ESS can misjudge angles, and the versions `unwrap` provides.
- [Links and wrapping](links.md): how predictors map to directions and concentration.
- [Python API guide](api.md): the links, priors and circular functions for Bambi and PyMC models.
- [R API guide](api-r.md): the von Mises family, priors and circular functions for brms models.
- [MATLAB guide](api-matlab.md): native MATLAB and MatlabStan versions of the models.

The [development guide](development.md#notebook-execution-local-only) describes
how to run and check the notebooks locally. The docs build displays their saved outputs.

## Citation

Choose a format, then click the box to copy it.

=== "Plain text"

    ```text
    Graving, J. M., Sayin, S., Costelloe, B. R., Goldshtein, A., and Foster, J. J. Unwrapping Circular Statistics with Bayesian Multilevel Models.
    ```

=== "BibTeX"

    ```bibtex
    @misc{graving_unwrapping_circular_statistics,
      author = {Graving, J. M. and Sayin, S. and Costelloe, B. R. and Goldshtein, A. and Foster, J. J.},
      title  = {Unwrapping Circular Statistics with {Bayesian} Multilevel Models},
      url    = {https://circularstats.org/unwrap/}
    }
    ```

=== "RIS"

    ```text
    TY  - GEN
    AU  - Graving, J. M.
    AU  - Sayin, S.
    AU  - Costelloe, B. R.
    AU  - Goldshtein, A.
    AU  - Foster, J. J.
    TI  - Unwrapping Circular Statistics with Bayesian Multilevel Models
    UR  - https://circularstats.org/unwrap/
    ER  - 
    ```
