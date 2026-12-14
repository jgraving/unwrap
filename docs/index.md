---
title: Bayesian circular regression in Python and R
---

<div class="unwrap-brand">
  <img class="unwrap-logo-light" src="assets/unwrap-logo.svg" alt="unwrap — Bayesian circular regression" width="260" height="89">
  <img class="unwrap-logo-dark" src="assets/unwrap-logo-dark.svg" alt="unwrap — Bayesian circular regression" width="260" height="89">
</div>

<!-- Interactive hero (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="hero"></div>

`unwrap` fits Bayesian regressions to circular data, such as animal
headings. The models estimate how the mean direction and the concentration
of headings change with experimental conditions, and how much individual
animals differ.

<!-- The swap rules ship with the page, so a cached stylesheet cannot show both maps. -->
<style>.unwrap-map-dark{display:none}[data-md-color-scheme="slate"] .unwrap-map-light{display:none}[data-md-color-scheme="slate"] .unwrap-map-dark{display:block}</style>
<object class="unwrap-model-map unwrap-map-light" type="image/svg+xml" data="assets/unwrap-model-map.svg" aria-label="Getting started map. Each box links to a page; the same links appear in the lists on this page and in the model chooser."></object>
<object class="unwrap-model-map unwrap-map-dark" type="image/svg+xml" data="assets/unwrap-model-map-dark.svg" aria-label="Getting started map. Each box links to a page; the same links appear in the lists on this page and in the model chooser."></object>

<div class="uw-callout">
<p class="uw-callout__title">Is your outcome an angle?</p>
<p>Circular regression is for an outcome that is an angle, such as a heading. If the periodic quantity is a predictor, such as time of day or season, and the outcome is a count or a rate, you need an ordinary regression with a periodic predictor instead. The daily activity example shows how, in <a href="notebooks/periodic_not_circular/">Python</a> and <a href="notebooks_r/periodic_not_circular/">R</a>.</p>
</div>

## The analysis workflow

Select a stage to see what happens in it and where these docs cover it.

<!-- Interactive figure (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="workflow" data-more="workflow/"></div>

## Start from what you know

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-art="slope,directed,book,agent" data-label="What you already know"></div>

- **I know regression and GLMs.** The model is a GLM with two formulas, one for mean direction and one for concentration. Next: [Angle basics](angle-basics.md), [visual guide to circular regression](regression-basics.md), [link functions](links.md).
- **I know circular statistics.** Each classical test corresponds to a term in the model. Next: [which term replaces each test](classical-tests.md), [Bayesian basics](bayes-basics.md).
- **I’m new to statistical modeling.** The first two lessons use ten beetle headings and no equations beyond the model itself. Next: [Angle basics](angle-basics.md), [Bayesian basics](bayes-basics.md).
- **I’m using a coding agent.** Give the agent your question and your data, with the Agent Skill or the prompt. Next: [Agent Skill](coding-agents.md), [copyable prompt](coding-agents.md#copyable-prompt).

## Python and R

Every example fits the same model to the same observations in both
languages.

=== "Python"

    Models are written as **Bambi** formulas or in **PyMC**.

    ```bash
    pip install unwrap-circular
    ```

    <p class="uw-btn-row"><a class="uw-btn" href="getting-started/">Python setup</a><a class="uw-btn" href="notebooks/circular_regression/">Tutorial</a><a class="uw-btn" href="api/">Python API guide</a></p>

=== "R"

    Models are written as **brms** formulas and sampled with **CmdStan**.

    ```r
    remotes::install_github("jgraving/unwrap")
    ```

    <p class="uw-btn-row"><a class="uw-btn" href="getting-started-r/">R setup</a><a class="uw-btn" href="notebooks_r/circular_regression/">Tutorial</a><a class="uw-btn" href="api-r/">R API guide</a></p>

## Learn the foundations

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-ordered data-label="Foundation lessons" data-titles="Headings on a circle|Priors and posteriors|Regression and sampling" data-art="img:angle-basics,img:bayes-update,img:regression-cue-effects"></div>

1. Read a heading on a circle and connect its mean vector to von Mises concentration. For tracked animals, turn trajectories into headings. Next: [Angle basics](angle-basics.md), [von Mises concentration](math/von-mises.md), [trajectories to headings](rediscretization.md).
2. Update a prior on direction and concentration with ten beetle headings, and learn how to choose priors. Next: [Bayesian basics](bayes-basics.md), [choosing priors](priors.md).
3. See what GLMs and multilevel GLMs estimate, then watch four MCMC chains fit circular models. Next: [visual guide to circular regression](regression-basics.md), [MCMC explorer](mcmc.md).

## Go further

<p class="uw-btn-row"><a class="uw-btn" href="examples/">Examples</a><a class="uw-btn" href="math/von-mises/">Mathematical guide</a><a class="uw-btn" href="math/diagnostics/">Circular diagnostics</a><a class="uw-btn" href="reporting/">Report your analysis</a><a class="uw-btn" href="api-matlab/">MATLAB guide</a></p>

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
