---
name: unwrap-circular-analysis
description: Analyse directional or angular data (animal headings, bearings, orientations, phases) with Bayesian von Mises GLMs, multilevel GLMs, or mixtures using unwrap, in Python (Bambi/PyMC), R (brms/CmdStan) or MATLAB/Octave. Use when the user wants to model circular outcomes, compare headings between conditions, or adapt one of unwrap's worked examples to their own data.
license: See LICENSE.md in the jgraving/unwrap repository
---

# Circular regression with unwrap

unwrap fits Bayesian regression models in which the outcome is an angle.
The von Mises likelihood has a **mean direction** `mu` and a
**concentration** `kappa`, and predictors can act on either or both.
In Python, models are written in Bambi or PyMC with the identity link
for `mu` (the likelihood is periodic, so no wrapping link is needed), and
unwrap supplies the softplus link, circular priors, the `circular_modulo`
wrap for reporting angles, and circular summaries. In R, models use brms with the
`unwrap_von_mises` custom family of the unwrap R package. MATLAB and GNU
Octave have a smaller set of models with their own sampler.

Your job is to help a researcher answer a scientific question with a
model that respects the geometry of the circle, fits cleanly, and is
reported honestly. Prefer a simple model that has been checked to a rich
model that has not.

## Sources

Read these before writing model code. Do not rely on memory of the API.

- Docs index for agents: https://circularstats.org/unwrap/llms.txt
  (one-file full text: https://circularstats.org/unwrap/llms-full.txt).
- Source and examples: https://github.com/jgraving/unwrap. If you can,
  clone it next to the user's project (`git clone --depth 1
  https://github.com/jgraving/unwrap`) so you can read the notebooks and
  the `R/` family files locally. Its `AGENTS.md` maps the repository.
- Language specifics: [references/python.md](references/python.md) or
  [references/r.md](references/r.md). Read the one for the user's
  language. For MATLAB or Octave, read the
  [MATLAB guide](https://circularstats.org/unwrap/api-matlab/) and start from
  `Matlab/AnalyzeYourData.m`.
- Figures: [references/plotting.md](references/plotting.md).
- Before you report, check [references/checklist.md](references/checklist.md).

## Workflow

Work in phases. Stop at each **checkpoint** and show the user what you
found before continuing. If the user said to run without stopping, write
the checkpoint summaries into the deliverable instead.

### 1. Understand the data and the question

- Load the data without modifying the original file. Report rows,
  columns, missing values, and counts per condition and per group
  (animal, trial, colony, session).
- Establish the angle convention: degrees or radians, where zero points,
  which way is positive (compass bearings are clockwise from north,
  maths angles counterclockwise from east), and whether the angle is
  relative to a cue or goal. Ask if it is ambiguous. A wrong convention
  silently mirrors or rotates every result.
- Classify the outcome:
  - A direction (0° and 360° are the same, 180° is the opposite) gets a
    von Mises model.
  - For an axis with no head or tail (0° and 180° are the same), double
    the angles, model them, then halve the estimated directions.
  - A non-angular outcome with a periodic predictor (activity over a
    24-hour day, for example) is not a circular outcome. Put the
    periodicity in the predictor with sine and cosine terms, as in
    unwrap's "Periodic predictors" example.
- If the data are tracked positions, not headings, cut each trajectory into
  steps of equal length and use the direction of each step
  (`unwrap.trajectory`, and "Rediscretizing trajectories" in the docs). The
  heading of every recorded position weights slow stretches and pauses too
  much. For a goal, `unwrap.targets` gives the direction to a point or an area.
- Plot the raw angles on the circle, per condition and per group, before
  modelling. Note multiple modes, a near-uniform spread, or one animal
  dominating the data.

**Checkpoint:** summarise the design, the angle convention, the outcome
type, and anything odd in the plots.

### 2. Choose the model

- Pick the closest worked example and name it. In the unwrap repository:
  `circular_regression` (one continuous predictor, simulated),
  `classical_tests` (each common circular test beside its model, simulated),
  `beetle_light_pollution` (treatment within individuals, multilevel),
  `locust_marching` (continuous predictors, multilevel, model comparison
  with LOO), `zebra_group_escape` (a before/after treatment with
  continuous predictors and their interactions; neighbor direction as an offset;
  then a mean direction that combines the neighbors' direction, the animal's own
  previous heading and a group direction, written in PyMC and as a nonlinear
  brms formula; causal mediation; multilevel by individual),
  `bat_homing` (von Mises plus uniform mixture),
  `locust_decision` (two-direction mixture),
  `correlated_steps` (dependence between successive steps, and what it does
  to the intervals), `periwinkle_rotation` (why the mean direction has an
  identity link), `normative_mechanistic` (what a direction and a
  concentration can mean, simulations only),
  `bear_activity` (periodic predictor, non-circular outcome).
  Python notebooks are in `notebooks/`, their R versions in `notebooks_r/`;
  each has its own folder with the notebook and its scripts.
- Decide what each predictor should affect: `mu` (does the preferred
  direction change?), `kappa` (does consistency change?), or both. These
  are separate biological claims. Model both when the question is about
  either, unless the data are too thin.
- Repeated measures need group effects. Fitting a model without them
  treats correlated observations as independent and overstates certainty.
  Use the sampling design to decide what varies by group: a baseline
  direction, a treatment response, a baseline concentration. Closely
  spaced steps of one trajectory may also need thinning or a model of
  time dependence.
- Consider a mixture only when the question or the plots call for it (for example a
  goal-directed component plus a uniform component, or two preferred directions).
  Compare it with the unimodal model using PSIS-LOO and posterior predictive checks.

**Checkpoint:** state the formula for `mu` and for `kappa`, the group
structure, and which example it follows, in a sentence each.

### 3. Priors

- Say what every prior means on the scale of headings. Defaults that
  are reasonable for a Gaussian regression can be badly scaled here.
- Mean-direction intercept: circular uniform (`CircularUniformPrior()`
  in Python, `unwrap_von_mises(0, 2.220446049250313e-16)` in R) unless
  there is prior knowledge of the direction.
- Angular treatment shifts: von Mises centred on zero. Continuous
  mean-direction slopes are angular rates and can exceed pi per unit:
  use a Normal, scaled to the predictor's range, and count how many
  full rotations it allows across the observed range.
- Concentration coefficients are on the pre-softplus scale. Centre the
  intercept with `inverse_softplus(k)` (alias `inv_softplus`, the
  mathematical inverse `log(exp(k) - 1)`) for a plausible baseline
  `kappa` `k`. There is no reciprocal-softplus link. Softplus is the
  default, but compare it with a log link when concentration changes
  strongly across a predictor. Mixture weights use the logit link.
- Between-animal concentration, of their mean directions (`kappa_mu`): large
  values pool animals together. Start from LogNormal(log 10, 1). If the model
  does not sample, first check which parameters fail, the data coding and the
  sampler settings. Then try integrating the mean directions out
  (`MarginalVonMises`). Tighten the prior only as a last resort, and say so in
  the report.
  Gaussian group effects on `kappa` take half-Normal scales, and in
  Python they usually need `noncentered=True`.
- Run a prior predictive simulation of whole experiments and summarise
  mean resultant length within each simulated experiment (see the
  "Simulate before fitting" section of the priors page). Show the user
  the implied range.

### 4. Fit and check

- Fix and record the seed. Start with the example's sampler settings.
- Hard gates before interpreting anything: **zero divergences**, R-hat
  below 1.01 and bulk and tail ESS of at least 400 on every parameter
  you report. Use **circular** R-hat and summaries for angular
  parameters (`circular_summary(..., circ_var_names=..., circ_diag="circular")`
  in Python, `diagnose_fit` with `circular_parameters` or `Rhat_unwrap`
  in R).
- If a gate fails, stop and report the parameter and the numbers. Then
  diagnose: reparameterise (non-centred group effects), tighten a
  badly scaled prior, initialise chains in the same 2*pi class, or
  simplify the model. Change one thing at a time and re-check. Do not
  raise `target_accept`/`adapt_delta` or the number of draws as the
  first response, and never retry silently in a loop.
- Posterior predictive checks on circular statistics: compare the
  observed circular mean and mean resultant length per condition (and
  per animal for a multilevel model) with replicated datasets. Plot them.
- For model comparison use PSIS-LOO and report Pareto-k values above 0.7.

**Checkpoint:** report diagnostics and predictive checks, and say
plainly whether the model is fit for interpretation.

### 5. Answer the question

- Report quantities on the biological scale: predicted mean direction in
  degrees with its convention, predicted `kappa` or mean resultant
  length per condition, and contrasts as **wrapped circular
  differences** computed per draw, with credible intervals (circular
  HDIs for angles).
- Keep apart the precision of the estimated mean direction (posterior
  uncertainty), the consistency of headings (`kappa`), and agreement
  between animals (`kappa_mu`). They answer different questions.
- In a mixture, call `w` the mixture weight and say which component it
  belongs to (the von Mises component, or component 1). Use the standard
  names in definitions, tables and labels. In prose, "directed component",
  "precision", "consistency" or "preferred direction" are fine when it is
  clear what they refer to.
- Say what the design cannot support, and list limitations from the fit
  or the checks.

### Figures

Follow [references/plotting.md](references/plotting.md): ring plots for
distributions over direction, ordinary axes for the rest, and 90% HDIs named
in the caption. Plot the raw data first.

## Deliverable

A notebook or script that runs top to bottom from the raw data, with:
the environment (package versions, or `renv.lock`/`pyproject.toml`),
the seed, every data transformation, the model formula and priors with a
line on why each was chosen, diagnostics, predictive-check plots, result
figures saved as PDF or SVG plus PNG, and the answers to the question. End with the exact command to re-run it. State
which steps actually ran and which you could not run.

## Do not

- Average angles linearly, compute a linear SD of angles, or take a
  linear R-hat on raw angles.
- Use Bambi older than 0.22: its `predict(kind="response_params")`
  returns a wrapped angle for `kappa` in a von Mises model
  (bambinos/bambi#1084). With 0.22 or newer, read `mu` and `kappa` with
  `unwrap.posterior.graph_response_params` (or Bambi's own `predict`).
- Evaluate the PyMC graph (`pm.compute_deterministics`,
  `pm.compute_log_likelihood`) on a stored Bambi posterior: the stored
  intercepts are uncentred, the graph's predictors are centred. Use
  `graph_log_likelihood` for LOO.
- Interpret a concentration coefficient as a constant change in `kappa`.
- Drop observations to make a fit converge without telling the user.
- Present results from a fit that failed a gate.
- Invent data. If only a schema is available, generate a clearly
  labelled synthetic dataset to exercise the pipeline and say so.
