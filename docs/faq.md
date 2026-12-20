# Frequently asked questions

Select a question to see a short answer and a link to the page that covers it.

## Getting started

<details class="uw-faq" markdown>
<summary>Should I use Python or R?</summary>

Use the language you already work in. Both packages fit the same models, and every worked example exists in both. See [Python setup](getting-started.md), [R setup](getting-started-r.md) or the [MATLAB guide](api-matlab.md).

</details>

<details class="uw-faq" markdown>
<summary>How do I install it?</summary>

In Python, `pip install unwrap-circular` (Python 3.12 or newer; import it as `unwrap`). In R, `remotes::install_github("jgraving/unwrap")`, then `cmdstanr::install_cmdstan()` once.

</details>

<details class="uw-faq" markdown>
<summary>Can I try it without installing anything?</summary>

Yes. Every Python example has an "Open in Colab" button. Start with the [regression tutorial](notebooks/circular_regression.ipynb).

</details>

<details class="uw-faq" markdown>
<summary>Can an AI agent run the analysis for me?</summary>

An agent can work through it with you, stopping for you to confirm each step. Paste the [copyable prompt](coding-agents.md#copyable-prompt) into your agent, opened in the folder with your data.

</details>

## Preparing your data

<details class="uw-faq" markdown>
<summary>Degrees or radians?</summary>

Radians, in every model and helper. Convert to degrees only for reporting. See [Choose a reference and convert to radians](angle-basics.md#choose-a-reference-and-convert-to-radians).

</details>

<details class="uw-faq" markdown>
<summary>Compass bearings or mathematical angles?</summary>

Either, as long as every observation uses the same zero and the same sense of rotation. A compass bearing converts as $\pi/2-\theta_{\mathrm{compass}}$. State the convention when you report.

</details>

<details class="uw-faq" markdown>
<summary>How do I measure headings relative to a cue or a goal?</summary>

Subtract the cue direction and wrap the difference with `circular_modulo`. See the [worked example](angle-basics.md#choose-a-reference-and-convert-to-radians).

</details>

<details class="uw-faq" markdown>
<summary>I have tracks, not headings. Which headings do I use?</summary>

Resample each track to steps of a fixed length and take the direction of each step, not the heading between every pair of fixes. See [Rediscretizing trajectories](rediscretization.md).

</details>

<details class="uw-faq" markdown>
<summary>I measured each animal more than once. Does that matter?</summary>

Yes. Use a [multilevel model](math/glmms.md) with animal-specific effects such as `(1 | animal)`, so repeated headings are not counted as separate animals.

</details>

## Choosing a model

<details class="uw-faq" markdown>
<summary>When is a classical test enough?</summary>

When you have one heading per animal, one question and no predictors. Otherwise, see [which model term replaces each test](classical-tests.md).

</details>

<details class="uw-faq" markdown>
<summary>Which link functions should I use?</summary>

Identity for mean direction and softplus for concentration. [Links and wrapping](links.md) explains why.

</details>

<details class="uw-faq" markdown>
<summary>My headings look bimodal, or partly random. What then?</summary>

Fit a [mixture](math/mixtures.md): von Mises–uniform for directed plus undirected headings, or two von Mises components for two directions.

</details>

<details class="uw-faq" markdown>
<summary>My predictor is time of day or season. Is that circular data?</summary>

Only if the outcome is an angle. Enter time as sine and cosine terms and keep the outcome's own likelihood. See [Periodic predictors](choose-a-model.md#periodic-predictors).

</details>

<details class="uw-faq" markdown>
<summary>How do I choose priors?</summary>

See [Choosing priors](priors.md). Never use a flat prior on a mean-direction effect: the posterior cannot be normalized.

</details>

## Reading the results

<details class="uw-faq" markdown>
<summary>Why is my mean direction outside −180° to 180°?</summary>

The identity link leaves it unwrapped; $3\pi/2$ and $-\pi/2$ are the same direction. Wrap with `circular_modulo` before reporting, and summarize on the circle.

</details>

<details class="uw-faq" markdown>
<summary>What does κ mean, and how do I report it?</summary>

Concentration: 0 is uniform, larger is tighter. Report it as mean resultant length with `bessel_ratio`. See [Concentration and circular variation](math/von-mises.md#concentration-and-circular-variation).

</details>

<details class="uw-faq" markdown>
<summary>Why isn't my concentration coefficient a change in κ?</summary>

It acts before the softplus link. Report predicted κ or mean resultant length at chosen predictor values. See [Reading concentration effects](links.md#reading-concentration-effects).

</details>

<details class="uw-faq" markdown>
<summary>Is a prediction for the population, an animal I measured, or a new animal?</summary>

All three come from one fit and differ. Say which you report. See [Choose the level of prediction](math/glmms.md#choose-the-level-of-prediction).

</details>

<details class="uw-faq" markdown>
<summary>How do I know the sampler converged?</summary>

Check R-hat, ESS and divergences, using the circular R-hat and ESS for angles. See [Circular diagnostics](math/diagnostics.md).

</details>

<details class="uw-faq" markdown>
<summary>How do I compare models?</summary>

With repeated measures, leave out whole animals. See [leave-one-individual-out](math/glmms.md#leave-one-individual-out).

</details>

## Practical questions

<details class="uw-faq" markdown>
<summary>The example notebooks take a long time. Can I skip the fits?</summary>

Yes, load the saved fits from [unwrap-fits](datasets.md#unwrap-fits). See [Skip the refit with the saved fits](getting-started-r.md#skip-the-refit-with-the-saved-fits).

</details>

<details class="uw-faq" markdown>
<summary>Where do the example datasets come from?</summary>

Published studies. [Datasets and citations](datasets.md) lists each one's source and licence.

</details>

<details class="uw-faq" markdown>
<summary>How do I write up the methods and results?</summary>

See [Report your analysis](reporting.md), and cite unwrap with the [citation](index.md#citation).

</details>

<details class="uw-faq" markdown>
<summary>My question isn't here.</summary>

Open an issue on [GitHub](https://github.com/jgraving/unwrap/issues), or look the term up in the [visual glossary](glossary.md).

</details>
