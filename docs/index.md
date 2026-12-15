---
title: Bayesian circular regression in Python and R
---

<div class="unwrap-brand">
  <img class="unwrap-logo-light" src="assets/unwrap-logo.svg" alt="unwrap — Bayesian circular regression" width="260" height="89">
  <img class="unwrap-logo-dark" src="assets/unwrap-logo-dark.svg" alt="unwrap — Bayesian circular regression" width="260" height="89">
</div>

<!-- Without scripts there is no hero, so show the static logo. -->
<noscript><style>.md-typeset > .unwrap-brand { display: block !important; }</style></noscript>

<!-- Interactive hero (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="hero"></div>

<span class="uw-wordmark">unwrap</span> fits Bayesian regression models to circular data, such as animal
headings. The models estimate how the mean direction and the concentration
of headings change with experimental conditions, and how much individual
animals differ.

<!-- The swap rules ship with the page, so a cached stylesheet cannot show both maps. -->
<style>.unwrap-map-dark{display:none}[data-md-color-scheme="slate"] .unwrap-map-light{display:none}[data-md-color-scheme="slate"] .unwrap-map-dark{display:block}</style>
<object class="unwrap-model-map unwrap-map-light" type="image/svg+xml" data="assets/unwrap-model-map.svg" aria-label="Getting started map. Each box links to a page; the same links appear in the lists on this page and in the model chooser."></object>
<object class="unwrap-model-map unwrap-map-dark" type="image/svg+xml" data="assets/unwrap-model-map-dark.svg" aria-label="Getting started map. Each box links to a page; the same links appear in the lists on this page and in the model chooser."></object>

## Is your outcome an angle?

<div class="uw-which">
<div class="uw-which__card"><svg class="uw-which__art" viewBox="-31 -35 62 64" aria-hidden="true"><circle r="24" fill="none" stroke="var(--uw-fig-axis)" stroke-width="1"/><circle cx="-15.0" cy="-26.0" r="2.3" fill="var(--uw-fig-obs)"/><circle cx="-7.3" cy="-29.1" r="2.3" fill="var(--uw-fig-obs)"/><circle cx="-1.0" cy="-30.0" r="2.3" fill="var(--uw-fig-obs)"/><circle cx="5.2" cy="-29.5" r="2.3" fill="var(--uw-fig-obs)"/><circle cx="12.2" cy="-27.4" r="2.3" fill="var(--uw-fig-obs)"/><circle cx="19.3" cy="-23.0" r="2.3" fill="var(--uw-fig-obs)"/><path d="M0 0L1.5 -17" stroke="var(--uw-fig-blue)" stroke-width="1.8" stroke-linecap="round" fill="none"/><circle cx="1.5" cy="-17" r="2" fill="var(--uw-fig-blue)"/></svg><p class="uw-which__title">The outcome is an angle</p><p class="uw-which__text">A heading or a bearing. Use circular regression.</p><p class="uw-btn-row"><a class="uw-btn" href="choose-a-model/">Choose a model</a></p></div>
<div class="uw-which__card"><svg class="uw-which__art" viewBox="-51 -33 102 64" aria-hidden="true"><path d="M-48 28V-30M-48 28H48" fill="none" stroke="var(--uw-fig-axis)" stroke-width="1"/><path d="M-44 14.6 L-42 11.8 L-40 8.2 L-38 4.1 L-36 -0.1 L-34 -4.2 L-32 -7.8 L-30 -10.6 L-28 -12.4 L-26 -13.0 L-24 -12.4 L-22 -10.6 L-20 -7.8 L-18 -4.2 L-16 -0.1 L-14 4.1 L-12 8.2 L-10 11.8 L-8 14.6 L-6 16.4 L-4 17.0 L-2 16.4 L0 14.6 L2 11.8 L4 8.2 L6 4.1 L8 -0.1 L10 -4.2 L12 -7.8 L14 -10.6 L16 -12.4 L18 -13.0 L20 -12.4 L22 -10.6 L24 -7.8 L26 -4.2 L28 -0.1 L30 4.1 L32 8.2 L34 11.8 L36 14.6 L38 16.4 L40 17.0 L42 16.4 L44 14.6" fill="none" stroke="var(--uw-fig-blue)" stroke-width="1.8" stroke-linecap="round"/><circle cx="-40" cy="5.6" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="-31" cy="-8.9" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="-22" cy="-11.9" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="-13" cy="7.3" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="-4" cy="18.3" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="5" cy="1.9" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="14" cy="-15.5" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="23" cy="-6.0" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="32" cy="5.8" r="2.2" fill="var(--uw-fig-obs)"/><circle cx="41" cy="14.2" r="2.2" fill="var(--uw-fig-obs)"/></svg><p class="uw-which__title">Only the predictor is periodic</p><p class="uw-which__text">A count or a rate over time of day or season. Use an ordinary regression with a periodic predictor.</p><p class="uw-btn-row"><a class="uw-btn" href="notebooks/periodic_not_circular/">Daily activity example</a></p></div>
</div>

## The analysis workflow

<!-- Interactive figure (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="workflow" data-more="workflow/"></div>

## Start from what you know

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-art="slope,directed,book,agent" data-label="What you already know"></div>

- **I know regression and GLMs.** The model is a GLM with two formulas, one for mean direction and one for concentration. Next: [Circular data basics](angle-basics.md), [visual guide to circular regression](regression-basics.md), [link functions](links.md).
- **I know circular statistics.** Each classical test corresponds to a term in the model. Next: [which term replaces each test](classical-tests.md), [Bayesian basics](bayes-basics.md).
- **I’m new to statistical modeling.** The first two lessons use ten beetle headings and no equations beyond the model itself. Next: [Circular data basics](angle-basics.md), [Bayesian basics](bayes-basics.md).
- **I’m using a coding agent.** Give the agent your question and your data, with the Agent Skill or the prompt. Next: [Agent Skill](coding-agents.md), [copyable prompt](coding-agents.md#copyable-prompt).

## Python and R

=== "Python"

    Models are written as Bambi formulas or in PyMC.

    ```bash
    pip install unwrap-circular
    ```

    <p class="uw-btn-row"><a class="uw-btn" href="getting-started/">Python setup</a><a class="uw-btn" href="notebooks/circular_regression/">Tutorial</a><a class="uw-btn" href="api/">Python API guide</a></p>

=== "R"

    Models are written as brms formulas and sampled with CmdStan.

    ```r
    remotes::install_github("jgraving/unwrap")
    ```

    <p class="uw-btn-row"><a class="uw-btn" href="getting-started-r/">R setup</a><a class="uw-btn" href="notebooks_r/circular_regression/">Tutorial</a><a class="uw-btn" href="api-r/">R API guide</a></p>

## Learn the foundations

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-ordered data-label="Foundation lessons" data-titles="Headings on a circle|Priors and posteriors|Regression and sampling" data-art="img:angle-basics,img:bayes-update,img:regression-cue-effects"></div>

1. Read a heading on a circle and connect its mean vector to von Mises concentration. For tracked animals, turn trajectories into headings. Next: [Circular data basics](angle-basics.md), [von Mises concentration](math/von-mises.md), [trajectories to headings](rediscretization.md).
2. Update a prior on direction and concentration with ten beetle headings, and learn how to choose priors. Next: [Bayesian basics](bayes-basics.md), [choosing priors](priors.md).
3. See what GLMs and multilevel GLMs estimate, then watch MCMC chains fit circular models. Next: [visual guide to circular regression](regression-basics.md), [MCMC explorer](mcmc.md).

## Go further

<p class="uw-btn-row"><a class="uw-btn" href="examples/">Examples</a><a class="uw-btn" href="math/von-mises/">Mathematical guide</a><a class="uw-btn" href="math/diagnostics/">Circular diagnostics</a><a class="uw-btn" href="reporting/">Report your analysis</a><a class="uw-btn" href="api-matlab/">MATLAB guide</a></p>

## Citation

Click a box to copy it.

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

### Citing the datasets

The examples analyse published data. If you reanalyse one of these
datasets, cite its original study and data deposit too. The
[datasets page](datasets.md) has every citation in plain text and BibTeX,
with each dataset's licence and provenance.

<!-- dataset-citations-short -->
