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

## The analysis workflow

<!-- Interactive figure (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="workflow" data-more="workflow/"></div>

## Start from what you know

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-art="slope,directed,book,agent" data-label="What you already know"></div>

- **I know regression and GLMs.** The model is a GLM with two formulas, one for mean direction and one for concentration. Next: [Circular data basics](circular-data-basics.md), [visual guide to circular regression](regression-basics.md), [link functions](links.md).
- **I know circular statistics.** Each classical test corresponds to a term in the model. Next: [which term replaces each test](classical-tests.md), [Bayesian basics](bayes-basics.md).
- **I’m new to statistical modeling.** The first two lessons use ten beetle headings and no equations beyond the model itself. Next: [Circular data basics](circular-data-basics.md), [Bayesian basics](bayes-basics.md).
- **I’m using an agent.** Paste one prompt and the agent sets itself up, then asks about your question and your data. Next: [copyable prompt](coding-agents.md#copyable-prompt).

## Get started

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

=== "Agent"

    Paste this into Claude Code, Codex, Cursor or Copilot, opened in the folder with your data.

    <!-- Same prompt as docs/coding-agents.md; change both together. -->
    ```text
    Help me analyse my circular data with unwrap.

    Install its Agent Skill in this project with
      npx skills add jgraving/unwrap --skill unwrap-circular-analysis
    If you can't install skills, read and follow
    skills/unwrap-circular-analysis/SKILL.md in
    https://github.com/jgraving/unwrap instead.

    Then ask me what you need to know about my study, and stop at
    each checkpoint for me to confirm.
    ```

    <p class="uw-btn-row"><a class="uw-btn" href="coding-agents/">Agent guide</a></p>

## Learn the foundations

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-ordered data-label="Foundation lessons" data-titles="Headings on a circle|Priors and posteriors|Regression and sampling" data-art="img:angle-basics,img:bayes-update,img:regression-cue-effects"></div>

1. Read a heading on a circle and connect its mean vector to von Mises concentration. For tracked animals, turn trajectories into headings. Next: [Circular data basics](circular-data-basics.md), [von Mises concentration](math/von-mises.md), [trajectories to headings](rediscretization.md).
2. Update a prior on direction and concentration with ten beetle headings, and learn how to choose priors. Next: [Bayesian basics](bayes-basics.md), [choosing priors](priors.md).
3. See what GLMs and multilevel GLMs estimate, then watch MCMC chains fit circular models. Next: [visual guide to circular regression](regression-basics.md), [MCMC explorer](mcmc.md).

## Go further

<p class="uw-btn-row"><a class="uw-btn" href="examples/">Examples</a><a class="uw-btn" href="math/von-mises/">Mathematical guide</a><a class="uw-btn" href="math/diagnostics/">Circular diagnostics</a><a class="uw-btn" href="reporting/">Report your analysis</a><a class="uw-btn" href="api-matlab/">MATLAB guide</a><a class="uw-btn" href="faq/">FAQ</a></p>

## Citation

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
datasets, cite its original study and data deposit too. Each card opens
the dataset's citations, licence and provenance on the
[datasets page](datasets.md).

<!-- dataset-citations-short -->
