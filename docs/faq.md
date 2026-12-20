# Frequently asked questions

Short answers to the questions that come up most often. Each answer links
to the page that covers it in full.

## Getting started

### Should I use Python or R?

Use the language you already work in. Both packages fit the same models
and every worked example exists in both. In Python, models are written as
Bambi formulas or in PyMC. In R, they are written as brms formulas with the
`unwrap_von_mises` family and sampled with CmdStan. The
[Python setup](getting-started.md) and [R setup](getting-started-r.md)
pages cover installation. MATLAB examples are in the
[MATLAB guide](api-matlab.md).

### How do I install it?

In Python, install `unwrap-circular` from PyPI (the import name is
`unwrap`). Python 3.12 or newer is needed.

```bash
pip install unwrap-circular
```

In R, install the package from GitHub, then CmdStan once. The package is
not on CRAN.

```r
remotes::install_github("jgraving/unwrap")
cmdstanr::install_cmdstan()
```

### Can I try it without installing anything?

Yes. Every Python example notebook has an "Open in Colab" button that runs
it in Google Colab, which installs the package for you. Start with the
[regression tutorial](notebooks/circular_regression.ipynb), which simulates
its own data.

### Can an AI agent run the analysis for me?

An agent can set up the analysis and work through it with you. Paste the
[copyable prompt](coding-agents.md#copyable-prompt) into Claude Code,
Codex, Cursor or Copilot, opened in the folder with your data. The agent
installs the unwrap Agent Skill, asks about your study and your angle
convention, and stops for you to confirm each step. Check what comes back
as you would check a colleague's analysis:
[Check what comes back](coding-agents.md#check-what-comes-back) lists
what to look at.

## Preparing your data

### Degrees or radians?

Radians. Every model and helper in both packages takes and returns
radians. Convert degrees with `np.deg2rad` in Python or `x * pi / 180` in
R, and convert back to degrees only for reporting and figures. See
[Choose a reference and convert to radians](angle-basics.md#choose-a-reference-and-convert-to-radians).

### Compass bearings or mathematical angles?

Either works, as long as every observation uses the same zero direction
and the same sense of rotation. Compass bearings put zero at north and
increase clockwise. Mathematical angles put zero to the right and increase
anticlockwise. A compass bearing converts to a mathematical angle as
$\pi/2-\theta_{\mathrm{compass}}$. State the convention when you report
the results.

### How do I measure headings relative to a cue or a goal?

Subtract the cue direction from each heading, in the same convention, and
wrap the difference back into one turn with `circular_modulo`. A heading of
10° with a cue at 350° is 20° from the cue, not −340°. The
[angle basics page](angle-basics.md#choose-a-reference-and-convert-to-radians)
has a worked example. For headings relative to a direction that changes
from one observation to the next, such as the direction of the group, the
[zebra example](notebooks/zebra_group_escape.ipynb) shows the setup.

### I have tracks, not headings. Which headings do I use?

Do not take the heading between every pair of tracking fixes. Pauses,
slow stretches and short noisy steps then dominate the data, and the
results depend on the recording rate. Resample each track to steps of a
fixed length first and take the direction of each step.
[Rediscretizing trajectories](rediscretization.md) explains why and how
to choose the step length.

### I measured each animal more than once. Does that matter?

Yes. Headings from the same animal are not independent, so treating them
as separate animals overstates how much data you have. Use a
[multilevel model](math/glmms.md) with animal-specific effects, such as
`(1 | animal)`, on the mean direction and on the concentration. It uses
every heading, pools animals with few trials toward the population, and
estimates how much animals differ. The
[visual regression guide](regression-basics.md#how-repeated-headings-share-information)
shows what pooling does.

## Choosing a model

### When is a classical test enough?

A Rayleigh, V or Watson-Williams test is a reasonable choice when you
have one independent heading per animal, one question and at most a
single grouping. Use a model when animals were measured more than once,
when you want the size of an effect and not only whether there is one,
when a treatment could change direction, concentration or both, or when
you have continuous predictors.
[Coming from classical tests](classical-tests.md) maps each test to the
model term that answers the same question.

### Which link functions should I use?

The identity link for mean direction and the softplus link for
concentration. The von Mises likelihood repeats every full turn, so the
mean direction needs no wrapping link, and a constant gradient keeps the
sampler efficient. Softplus keeps concentration positive with a bounded
gradient, which the exponential link does not. Links that squash the mean
direction into one turn, such as $2\arctan$, have gradients that vanish
far from zero. [Links and wrapping](links.md) compares them.

### My headings look bimodal, or partly random. What then?

A single von Mises distribution has one preferred direction, so it
describes two clusters as one weak one. Use a
[mixture](math/mixtures.md): a von Mises–uniform mixture when some
headings are directed and others are not, or two von Mises components
when there are two competing directions. The
[bat homing](notebooks/bat_homing.ipynb) and
[locust decision-making](notebooks/locust_decision.ipynb) examples fit
each. A low mean resultant length alone cannot tell these patterns apart;
see [A low MRL does not tell you which pattern you have](angle-basics.md#a-low-mrl-does-not-tell-you-which-pattern-you-have).

### My predictor is time of day or season. Is that circular data?

Not unless the outcome is an angle. A periodic predictor enters the model
as a sine and a cosine of its phase, and the outcome keeps its own
likelihood: a count stays Poisson, a proportion stays binomial. Use a von
Mises model only when the outcome is a direction. See
[Periodic predictors](choose-a-model.md#periodic-predictors) and the
[black bear activity example](notebooks/periodic_not_circular.ipynb).

### How do I choose priors?

Use a circular uniform prior for a baseline direction when any direction
is plausible, and center concentration priors on the softplus inverse of
the concentration you expect. Avoid flat priors on mean-direction effects:
the likelihood repeats every full turn, so a flat prior gives a posterior
that cannot be normalized. Simulate headings from the priors before
fitting to check what they imply.
[Choosing priors](priors.md) covers each kind of parameter.

## Reading the results

### Why is my mean direction outside −180° to 180°?

The identity link leaves the mean direction unwrapped, so an estimate can
sit at $3\pi/2$ instead of $-\pi/2$. Both describe the same direction.
Wrap draws, predictions and contrasts with `circular_modulo` before you
summarize or report them, and summarize them on the circle with
`circ_mean` or `circular_summary`, never with an ordinary mean.

### What does κ mean, and how do I report it?

$\kappa$ is the concentration of the von Mises distribution: zero is
uniform around the circle, and larger values cluster headings more tightly
around the mean direction. Readers find mean resultant length, which runs
from 0 to 1, easier to interpret. `bessel_ratio(kappa)` converts one to the
other: $\kappa=2$ gives about 0.70 and $\kappa=4$ about 0.86. See
[Concentration and circular variation](math/von-mises.md#concentration-and-circular-variation).
For a question about reaching a goal, report the
[probability of heading toward the goal](heading-windows.md), which
combines direction and concentration.

### Why isn't my concentration coefficient a change in κ?

A concentration coefficient acts on the predictor scale, before the
softplus link. Softplus is curved, so the same coefficient changes
$\kappa$ by different amounts from different starting values. Report
concentration effects as predicted $\kappa$ or mean resultant length at
chosen predictor values; see
[Reading concentration effects](links.md#reading-concentration-effects).

### Is a prediction for the population, an animal I measured, or a new animal?

All three come from the same fit and give different answers. An animal
you measured uses its fitted offsets. The population relationship sets the
offsets to zero. A new animal draws fresh offsets from the population
distribution, so its predictions are wider. Say which one you report. See
[Choose the level of prediction](math/glmms.md#choose-the-level-of-prediction).

### How do I know the sampler converged?

Check R-hat, effective sample size and divergent transitions. For every
angular parameter, use the circular R-hat and ESS: the ordinary versions
misread chains that sit on either side of ±180°. In Python, name the
angles in `circ_var_names` of `circular_summary`. In R, name them in
`circular_parameters` of `diagnose_fit`.
[Circular diagnostics](math/diagnostics.md) explains which parameters
are angles. Then compare simulated headings with the observed ones in a
[posterior predictive check](bayes-basics.md#check-what-the-model-can-reproduce).

### How do I compare models?

By how well each predicts data it was not fitted to. With repeated
headings per animal, leave out whole animals rather than single headings:
[leave-one-individual-out](math/glmms.md#leave-one-individual-out)
(`loo_group_marginal` in Python and R) scores each model on animals it
has not seen, without refitting once per animal. Report the difference in
expected log predictive density with its standard error.

## Practical questions

### The example notebooks take a long time. Can I skip the fits?

Yes. The saved fits are published in the
[unwrap-fits](datasets.md#unwrap-fits) repository. Point
`UNWRAP_PY_FIT_CACHE_DIR` (Python) or `UNWRAP_R_FIT_CACHE_DIR` (R) at its
`fit_cache/` folder and turn the cache on with `UNWRAP_PY_FIT_CACHE=1` or
`UNWRAP_R_FIT_CACHE=1`. A snapshot is reused only when it matches the fit
cell. [Skip the refit with the saved fits](getting-started-r.md#skip-the-refit-with-the-saved-fits)
has the commands. The R notebooks also run shorter draw budgets with
`UNWRAP_R_QUICK=1`, for trying things out.

### Where do the example datasets come from?

From published studies. The notebooks download them from the
`jgraving/unwrap-data` repository the first time they run and reuse the
local copy after that. [Datasets and citations](datasets.md) lists each
dataset's original study, data deposit and licence. Cite those if you
reanalyse the data.

### How do I write up the methods and results?

[Report your analysis](reporting.md) has a checklist, a methods paragraph
to adapt and example results sentences. Cite unwrap with the entry under
[Citation](index.md#citation).

### My question isn't here.

Open an issue on [GitHub](https://github.com/jgraving/unwrap/issues). The
[visual glossary](glossary.md) defines the terms used across the docs.
