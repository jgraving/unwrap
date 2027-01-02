# Frequently asked questions

Select a question to open its answer. Each answer links to the page that
covers it in full.

## Getting started

<div class="uw-faq-group" markdown>

<details class="uw-faq" markdown>
<summary>Should I use Python or R?</summary>

Use the language you already work in. Both packages fit the same models,
and every worked example exists in both, analysing the same data with the
same model.

- **Python.** Models are written as Bambi formulas, or directly in PyMC when
  Bambi does not support the model (some mixtures, for example). `unwrap`
  supplies the links, priors, circular summaries and inference helpers. See
  [Python setup](getting-started.md) and the [Python reference](api.md).
- **R.** Models are written as brms formulas with the `unwrap_von_mises`
  family and sampled with CmdStan. See [R setup](getting-started-r.md) and
  the [R reference](api-r.md).
- **MATLAB.** Examples with a native sampler and a MatlabStan route are in
  the [MATLAB guide](api-matlab.md).

</details>

<details class="uw-faq" markdown>
<summary>How do I install it?</summary>

In Python, install `unwrap-circular` from PyPI (the import name is
`unwrap`). Python 3.12 or newer is needed. With
[uv](https://docs.astral.sh/uv/), `uv venv --python 3.12` fetches a Python
3.12 for you if you do not have one.

```bash
pip install unwrap-circular
```

In R, install the package from GitHub, then CmdStan once. The package is
not on CRAN. On Windows, install Rtools first.

```r
install.packages("remotes")
remotes::install_github("jgraving/unwrap")
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                       getOption("repos")))
cmdstanr::install_cmdstan()
```

To run the worked examples rather than your own analysis, the R notebooks
use a pinned environment (`renv.lock`), described under
[The pinned environment for the examples](getting-started-r.md#the-pinned-environment-for-the-examples).

</details>

<details class="uw-faq" markdown>
<summary>Can I try it without installing anything?</summary>

Yes. Every Python example notebook has an "Open in Colab" button that runs
it in Google Colab, which installs the package and the notebook
dependencies for you. Start with the
[regression tutorial](notebooks/circular_regression.ipynb): it simulates
its own data, fits a circular regression, and compares the fitted mean
direction and concentration with the curves that generated the headings.

</details>

<details class="uw-faq" markdown>
<summary>Can an AI agent run the analysis for me?</summary>

An agent can set up the analysis and work through it with you. Open
Claude Code, Codex, Cursor or Copilot in the folder with your data and
paste the [copyable prompt](coding-agents.md#copyable-prompt). The agent
installs the unwrap Agent Skill, asks about your question, your data and
your angle convention, then works through the data, the model, the priors,
the fit checks and the results, stopping for you to confirm each step.

Check what comes back as you would check a colleague's analysis: the angle
convention, the model formulas, the priors, the convergence diagnostics
and the predictive checks.
[Check what comes back](coding-agents.md#check-what-comes-back) lists what
to look at.

</details>

</div>

## Preparing your data

<div class="uw-faq-group" markdown>

<details class="uw-faq" markdown>
<summary>Degrees or radians?</summary>

Radians, in every model and helper in both packages. Convert degrees with
`np.deg2rad` in Python or `x * pi / 180` in R before fitting, and convert
back to degrees only for reporting and figures.

Summaries must be taken on the circle too: the average of 179° and −179°
is 180°, not 0°. Use `circular_mean` and the mean resultant length rather than
an ordinary mean and standard deviation. See
[Circular data basics](circular-data-basics.md).

</details>

<details class="uw-faq" markdown>
<summary>Compass bearings or mathematical angles?</summary>

Either works, as long as every observation uses the same zero direction
and the same sense of rotation.

- **Compass bearings** put zero at north and increase clockwise.
- **Mathematical (Cartesian) angles** put zero to the right and increase
  anticlockwise.

A compass bearing converts to a mathematical angle as
$\theta_{\mathrm{cart}}=\pi/2-\theta_{\mathrm{compass}}$. Mixing the two
silently mirrors part of your data. State the convention when you report
the results, for example "degrees clockwise from north". See
[Choose a reference and convert to radians](circular-data-basics.md#choose-a-reference-and-convert-to-radians).

</details>

<details class="uw-faq" markdown>
<summary>How do I measure headings relative to a cue or a goal?</summary>

Subtract the cue direction from each heading, in the same convention, and
wrap the difference back into one turn with `circular_modulo`. A compass
heading of 10° with a cue at 350° is 20° clockwise of the cue, not −340°.

```python
import numpy as np
from unwrap.link.numpy import circular_modulo

relative = circular_modulo(np.deg2rad(heading_deg - cue_deg))
```

The [angle basics page](circular-data-basics.md#choose-a-reference-and-convert-to-radians)
has the worked example. When the reference changes from one observation to
the next, such as the direction of the rest of the group, there are two
options: subtract it from each heading, or enter it as an offset in the
mean direction. The [bat example](notebooks/bat_homing.ipynb) subtracts the
direction to each bat's goal. The
[zebra example](notebooks/zebra_group_escape.ipynb) goes one step further: the
direction of the nearest neighbors is one of several directions that a heading
can depend on, each with its own concentration.

</details>

<details class="uw-faq" markdown>
<summary>I have tracks, not headings. Which headings do I use?</summary>

Do not take the heading between every pair of tracking fixes. Each fix
then adds one heading, so:

- slow stretches and long tracks get more weight than fast or short ones,
- pauses add headings set by tracking error alone, spread around the
  whole circle,
- short steps magnify positional error,
- consecutive frames repeat each other, so the likelihood counts them as
  independent observations and the intervals are too narrow, and
- the results change with the recording rate.

Instead, **rediscretize**: resample each track to steps of a fixed length
and take the direction of each step. Then a stretch of path contributes
the same number of headings however fast it was covered, and a pause
contributes none. `unwrap.trajectory` does this in Python. Choose the step
length from the scale of the behaviour, and check that the conclusions do
not hinge on it. [Rediscretizing trajectories](rediscretization.md)
explains how, and what rediscretizing does not fix: successive steps can
still be correlated, which the
[correlated steps example](notebooks/correlated_steps.ipynb) measures.

</details>

<details class="uw-faq" markdown>
<summary>I measured each animal more than once. Does that matter?</summary>

Yes. Headings from the same animal are not independent: an animal can
repeat its own preferred direction reliably while animals differ from each
other. Treating every heading as a separate animal overstates how much
data you have and gives intervals that are too narrow.

Use a [multilevel model](math/multilevel-circular-glms.md) with animal-specific effects, such
as `(1 | animal)` on the mean direction and on the concentration. Then:

- every heading is used,
- animals with few headings are pooled toward the population,
- the model estimates how much animals differ in direction (an angular
  offset with its own concentration) and in consistency, and
- you can predict for an animal you measured or for a new one.

The [visual regression guide](regression-basics.md#how-repeated-headings-share-information)
shows what pooling does, and the
[beetle example](notebooks/beetle_light_pollution.ipynb) fits it to
repeated trials per beetle.

</details>

</div>

## Choosing a model

<div class="uw-faq-group" markdown>

<details class="uw-faq" markdown>
<summary>When is a classical test enough?</summary>

A Rayleigh, V or Watson-Williams test is a reasonable choice when you have
one independent heading per animal, one question and at most a single
grouping. A model is worth the extra work when any of these holds:

- animals were measured more than once,
- you want the size of an effect with an interval, not only whether there
  is one,
- a treatment could change direction, concentration or both,
- you have a continuous predictor, or more than one predictor, or
- headings may have more than one mode, or some of them may be undirected.

Each test corresponds to a model term. The Rayleigh test becomes the
concentration (`kappa ~ 1`), the Watson-Williams test a treatment effect
on direction (`heading ~ treatment`), a test of equal dispersion a
treatment effect on concentration (`kappa ~ treatment`), and second-order
tests on animal means become animal-specific effects. One fit answers all
of them. [Coming from classical tests](classical-tests.md) has the full
mapping.

</details>

<details class="uw-faq" markdown>
<summary>Which link functions should I use?</summary>

The identity link for mean direction and the softplus link for
concentration. These are the defaults throughout unwrap. In a mixture, use
the logit link for the weight.

- **Mean direction: identity.** The von Mises likelihood depends on the
  mean direction only through $\cos(y-\mu)$, which repeats every full
  turn, so the likelihood wraps it already. The predictor stays on the
  real line, the gradient is constant, and the sampler moves freely.
  Links that squash the predictor into one turn, such as $2\arctan$, have
  gradients that vanish far from zero.
- **Concentration: softplus**, $\kappa=\log(1+e^{\eta})$. It keeps
  $\kappa$ positive, and a coefficient is approximately a difference in
  $\kappa$. With a log link, a coefficient describes a ratio, which suits
  concentrations that vary widely.
  [Which one to use](links.md#which-one-to-use) explains how to choose.
- **Mixture weight: logit.** It keeps the weight between 0 and 1.

Wrap reported angles with `circular_modulo` afterwards; that is for
reporting, not a link. [Links and wrapping](links.md) compares the
options and their effect on sampling.

</details>

<details class="uw-faq" markdown>
<summary>My headings look bimodal, or partly random. What then?</summary>

A single von Mises distribution has one preferred direction, so it
describes two clusters, or a cluster plus scattered headings, as one weak
cluster with a low concentration. Use a [mixture](math/mixtures.md):

- **von Mises–uniform** when some headings are directed and the rest are not.
  The mixture weight is the probability that a heading is directed, and the
  concentration describes only the directed headings, so the model estimates
  how often animals orient and how precisely they do as separate parameters.
  The [bat homing example](notebooks/bat_homing.ipynb) fits it.
- **Two von Mises components** when there are two competing directions.
  The [locust decision-making example](notebooks/locust_decision.ipynb)
  fits it.

Weights, directions and concentrations can each depend on predictors and vary among
animals. Watch for label switching when two components have the same form, and compare
the mixture with a single von Mises model (see "How do I compare models?" below). These
patterns can all have the same low mean resultant length; see [A low MRL does not tell
you which pattern you
have](circular-data-basics.md#a-low-mrl-does-not-tell-you-which-pattern-you-have).

</details>

<details class="uw-faq" markdown>
<summary>My predictor is time of day or season. Is that circular data?</summary>

Not unless the outcome is an angle. A predictor that repeats, such as time
of day or day of the year, enters the model as a sine and a cosine of its
phase $\theta=2\pi t/T$:

$$
\eta(t) = \beta_0 + \beta_s \sin\theta + \beta_c \cos\theta .
$$

The pair places one peak at any phase, and the curve joins up at the end
of each cycle. Add a second pair at $2\theta$ for two peaks, such as dawn
and dusk. The outcome keeps its own likelihood: a count stays Poisson, a
proportion stays binomial. Use a von Mises model only when the outcome is
itself a direction. See the
[black bear activity example](notebooks/bear_activity.ipynb).

</details>

<details class="uw-faq" markdown>
<summary>How do I choose priors?</summary>

Set a prior for each kind of parameter on a scale you can reason about:

- **Baseline mean direction:** `CircularUniformPrior()` when any direction
  is plausible, or a von Mises prior centered on a known cue.
- **Effects on mean direction:** a von Mises prior centered at zero for a
  treatment contrast, or a Normal prior on a slope for a continuous
  predictor (a slope is a rate and can exceed half a turn per unit).
- **Concentration intercept:** a Normal prior centered at
  `inverse_softplus` of the $\kappa$ you expect, with little mass near
  $\kappa=0$.
- **Between-animal spread:** a hyperprior on the concentration of animal
  offsets in direction, or on the standard deviation of Gaussian offsets.

Never use a flat prior on a mean-direction effect, the brms default for
regression coefficients: the likelihood repeats every full turn, so the
posterior repeats forever and cannot be normalized. Simulate headings from
the priors before fitting to check what they imply.
[Choosing priors](priors.md) covers each case with figures.

</details>

</div>

## Reading the results

<div class="uw-faq-group" markdown>

<details class="uw-faq" markdown>
<summary>Why is my mean direction outside −180° to 180°?</summary>

The identity link leaves the mean direction unwrapped on the real line, so
an estimate can sit at $3\pi/2$ instead of $-\pi/2$. Both describe the
same direction, and the likelihood treats them identically.

Wrap draws, predictions and contrasts into $[-\pi,\pi)$ with
`circular_modulo` before you report them, and summarize them on the
circle with `circular_mean` or `circular_summary(..., circ_var_names=[...])`,
never with an ordinary mean. On a linear plot axis, draw directions with
`circular_band` and `plot_wrapped_band` so lines do not jump at ±180°. See
[Wrapping for reporting](links.md#wrapping-for-reporting-the-circular-modulo).

</details>

<details class="uw-faq" markdown>
<summary>What does κ mean, and how do I report it?</summary>

$\kappa$ is the concentration of the von Mises distribution: zero is
uniform around the circle, and larger values cluster headings more tightly
around the mean direction. It has no natural scale for most readers, so
report it in one of these forms as well:

- **Mean resultant length** (0 to 1), with `resultant_length_from_concentration(kappa)`:
  $\kappa=1$ gives 0.45, $\kappa=2$ about 0.70, $\kappa=4$ about 0.86 and
  $\kappa=8$ about 0.94. `concentration_from_resultant_length` goes the other way.
- **Circular standard deviation**, $\sqrt{-2\ln R}$, an angle: about 31°
  at $\kappa=4$.
- **Probability of a heading within a sector** around a goal, which
  combines direction and concentration. Above about $\kappa=5$ the mean
  resultant length barely changes but this probability keeps climbing.
  See [Probability of heading toward a goal](heading-toward-a-goal.md).

Give $\kappa$ too if readers will reuse it. See
[Concentration and circular variation](math/von-mises.md#concentration-and-circular-variation).

</details>

<details class="uw-faq" markdown>
<summary>Why isn't my concentration coefficient a change in κ?</summary>

A concentration coefficient acts on the predictor scale, before the
softplus link. Softplus is curved, so the same coefficient changes
$\kappa$ by different amounts from different starting values: one unit
from 0 to 1 on the predictor scale raises $\kappa$ by 0.62, one unit from
3 to 4 by 0.97, and the change in mean resultant length is smaller still
at high concentration.

Report concentration effects as predicted $\kappa$ or mean resultant
length at chosen predictor values, for example in each treatment group,
with intervals. See
[Reading concentration effects](links.md#reading-concentration-effects).

</details>

<details class="uw-faq" markdown>
<summary>Is a prediction for the population, an animal I measured, or a new animal?</summary>

All three come from the same fit and give different answers:

- **An animal you measured:** the population coefficients plus that
  animal's fitted offsets.
- **The population relationship:** offsets set to zero, which describes a
  reference animal.
- **A new animal:** fresh offsets drawn from the population distribution
  in each posterior draw. This includes the variation between animals, so
  it is wider than the reference animal.

The reference animal is not the average over animals, because averaging
spreads the headings and softplus is curved. Say which one you report.
See [Choose the level of prediction](math/multilevel-circular-glms.md#choose-the-level-of-prediction)
and [Predicting for known and new animals](regression-basics.md#predicting-for-known-and-new-animals).

</details>

<details class="uw-faq" markdown>
<summary>How do I know the sampler converged?</summary>

Check these before reading any result:

- **R-hat** (at most 1.01) and **bulk and tail effective sample size**
  (at least 400 is a common bar) for every parameter.
- The **circular R-hat and ESS** for every angle: mean-direction
  intercepts, direction contrasts, animal direction offsets, mixture
  component means and predicted directions. The ordinary versions misread
  chains that sit on either side of ±180°. Slopes in radians per unit and
  concentration parameters are not angles, so they use the ordinary ones.
- **Divergent transitions**: there should be none. A divergence means
  part of the posterior may not have been explored.

In Python, `check_convergence(idata, angles=[...])` checks all three. In
R, name them in `circular_parameters` of `diagnose_fit`, or use
`Rhat_unwrap`. R-hat cannot catch everything, especially label switching
in mixtures, so also look at trace plots and compare simulated headings
with the observed ones in a
[posterior predictive check](bayes-basics.md#check-what-the-model-can-reproduce).
[Circular diagnostics](math/diagnostics.md) has the details.

</details>

<details class="uw-faq" markdown>
<summary>How do I compare models?</summary>

By how well each predicts data it was not fitted to, as expected log
predictive density (ELPD). Which data to leave out depends on what the
models differ in.

- **Different likelihoods, same predictors**: for example a single von
  Mises against a von Mises–uniform or two-component mixture. Use pointwise
  **PSIS-LOO**, which leaves out one heading at a time: `loo(fit)` in R, or
  `loo_pointwise` and `elpd_diff_from_pointwise` in Python. The
  [bat homing](notebooks/bat_homing.ipynb) and
  [locust decision-making](notebooks/locust_decision.ipynb) examples
  compare a mixture with a single von Mises this way.
- **Different predictors, with repeated headings per animal**: for example
  which covariates predict concentration, or whether a treatment effect is
  needed. Use **leave-one-individual-out** (LOIO), which leaves out all of one
  animal's headings and scores them with that animal's offsets drawn from the
  population. Pointwise LOO would let the animal's other headings stay in the
  fit, so the score measures the predictions for new headings of the same
  animals and not for new animals. `loo_group_marginal` does this from one
  fit, in Python and R, and `compare_elpd` (`compare_group_loo` in R) ranks
  the models. See
  [leave-one-individual-out](math/multilevel-circular-glms.md#leave-one-individual-out) and the
  [zebra example](notebooks/zebra_group_escape.ipynb).

Both use Pareto smoothed importance sampling to avoid refitting. Report
the ELPD difference with its standard error, and the Pareto $\hat k$
values: a heading or animal above 0.7 has an unreliable score, and if it
matters, refit without it.

</details>

</div>

## Practical questions

<div class="uw-faq-group" markdown>

<details class="uw-faq" markdown>
<summary>The example notebooks take a long time. Can I skip the fits?</summary>

Yes. Every fit in the examples is seeded, and the fits are published in
the [unwrap-fits](https://github.com/jgraving/unwrap-fits) repository.
Clone only the snapshots you need, then point the notebooks at them:

- Python: `UNWRAP_PY_FIT_CACHE=1` and `UNWRAP_PY_FIT_CACHE_DIR=<fits>/fit_cache`.
- R: `UNWRAP_R_FIT_CACHE=1` and `UNWRAP_R_FIT_CACHE_DIR=<fits>/fit_cache`.

A snapshot is reused only when it matches the fit cell (model, seed, draw
budget and input data). Otherwise the cell refits as usual. The R
notebooks also run shorter draw budgets with `UNWRAP_R_QUICK=1`, for
trying things out; leave the cache off for those runs.
[Skip the refit with the saved fits](getting-started-r.md#skip-the-refit-with-the-saved-fits)
has the commands.

</details>

<details class="uw-faq" markdown>
<summary>Where do the example datasets come from?</summary>

From published studies. The notebooks download them from the
[unwrap-data](https://github.com/jgraving/unwrap-data) repository the
first time they run: Python keeps them in `~/.cache/unwrap-data`, and R in
a folder inside your copy of the unwrap repository. Set `UNWRAP_DATA_ROOT` to keep
them somewhere else in both. Later runs reuse the local copy without network
access. If a notebook says that its data differ from the data of a saved fit,
the copy may be old. Update it in Python with
`unwrap.datasets.ensure_clone(update=True)`, or in R by running `git pull` in
the folder. [Datasets and citations](datasets.md) lists each dataset's
original study, data deposit and license. Cite those if you reanalyse the
data.

</details>

<details class="uw-faq" markdown>
<summary>How do I write up the methods and results?</summary>

[Report your analysis](reporting.md) has a checklist (data, model, priors,
sampling and convergence, model checks and comparison, results), a methods
paragraph to adapt, and example results sentences. In short, state the
angle convention, the likelihood and links, both formulas, every prior,
the software versions, the convergence diagnostics including the circular
ones, and give directions wrapped and summarized on the circle and
concentration as mean resultant length. Cite unwrap with the entry under
[Citation](index.md#citation), and the original data if you used an
example dataset.

</details>

<details class="uw-faq" markdown>
<summary>My question isn't here.</summary>

Open an issue on [GitHub](https://github.com/jgraving/unwrap/issues). The
[visual glossary](glossary.md) defines the terms used across the docs.

</details>

</div>
