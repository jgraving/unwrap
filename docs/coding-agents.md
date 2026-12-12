# Use unwrap with a coding agent

A coding agent such as Claude Code, Codex, Cursor, or GitHub Copilot can
adapt one of unwrap's worked examples to your own data. It does this best
when it can read unwrap's documentation and examples, and when you tell it
exactly what you measured. This page shows how to give the agent
unwrap's context, and gives a prompt that sets out your study and the rules the
analysis has to follow.

## Give the agent unwrap's context

| What | Use it when | How |
| --- | --- | --- |
| **Agent Skill** | You analyse your own data with an agent that supports [Agent Skills](https://agentskills.io) (most do). | Install `skills/unwrap-circular-analysis` into your analysis project (below). The agent loads it when a task involves circular data. |
| **`llms.txt`** | The agent can fetch web pages. | Point it at <https://circularstats.org/unwrap/llms.txt>, a Markdown index of these docs, or <https://circularstats.org/unwrap/llms-full.txt>, the full text in one file. Every page is also available as Markdown at its URL followed by `index.md`. |
| **`AGENTS.md`** | The agent works inside a clone of the unwrap repository, for example to read the examples or to contribute. | Nothing to do. Agents read it automatically. It maps the code, lists the commands, and states the repository's rules. |

### Install the Skill

The Skill packages the workflow and guidelines from the prompt below, with
reference notes for Python (Bambi and PyMC) and R (brms) and a figure guide
with plotting templates in both languages. From your analysis
project:

```bash
npx skills add https://github.com/jgraving/unwrap/tree/main/skills/unwrap-circular-analysis
```

Or copy the folder by hand into your project's skills directory. That is
`.claude/skills/` for Claude Code and `.agents/skills/` for Codex, Cursor and
others that read the shared location.

```bash
git clone --depth 1 https://github.com/jgraving/unwrap /tmp/unwrap
mkdir -p .claude/skills
cp -r /tmp/unwrap/skills/unwrap-circular-analysis .claude/skills/
```

With the Skill installed, a short request is enough. Describe the question
and the data (the fields in the prompt below), and ask for the analysis. The
agent should name the worked example it follows and stop at checkpoints to
confirm the angle convention, the model, and the diagnostics.

## Prepare your study details

The agent cannot infer these from a spreadsheet, so write them down first.

- The question you want to answer, in one sentence.
- What a single row is, such as a trial, a step of a track or a video frame.
- The angle column, whether it is in degrees or radians, where zero points
  and which way is positive. Compass bearings usually run clockwise from
  north, and mathematical angles run counterclockwise from east. Say whether
  the angle is relative to a cue or goal, and whether it is a direction or
  an unoriented axis.
- The predictor columns, their units or levels, and the comparisons you
  care about.
- The grouping columns (animal, group, trial, session, time or step). If an
  animal appears in several rows, the model needs to know.
- Where the data are. A local path works, or a synthetic sample with the
  same columns if the data cannot be shared.

## Copyable prompt

Use this when the agent does not support Skills, or paste it alongside the
Skill to set the details of your study. Replace the bracketed fields.

```text
You are helping me analyse circular (angular) data with unwrap,
https://github.com/jgraving/unwrap, a toolkit for Bayesian von Mises
regression: Bambi/PyMC in Python, brms/CmdStan in R.

## My study
Scientific question: [What do I want to estimate or compare?]
Data: [Local path, or a representative synthetic sample]
One row is: [A trial, a step, a frame ...]
Angle column: [Name, degrees or radians, where zero points, clockwise or
  counterclockwise, relative to a cue or goal?, direction or axis?]
Predictors: [Columns, units or levels, and the comparisons I care about]
Grouping and design: [Animal / group IDs, repeated trials, sessions,
  time or step order, how conditions were assigned]
Language and environment: [Python (Bambi/PyMC) or R (brms), OS, existing
  environment or project]
Deliverable: [Notebook or script, the figures and tables I need]

## Read first
Do not rely on memory of unwrap's API. Read:
- https://circularstats.org/unwrap/llms.txt and the pages it lists for
  models, links, priors, and the API (or llms-full.txt for all of them).
- The closest worked example: notebooks/ (Python) or notebooks_r/ (R) in
  the repository. Clone it if you can (git clone --depth 1
  https://github.com/jgraving/unwrap) and read AGENTS.md for the map.
  Examples: circular_regression (one continuous predictor), beetle_light_pollution
  (treatment within animals, multilevel), locust_density_order
  (continuous predictors, multilevel, LOO comparison), zebra_group_escape
  (a treatment, a circular group direction as an offset, a continuous
  group alignment, an interaction, LOO comparison of three models), bat_sensory_homing and
  locust_decision_making (mixtures, in notebooks/locust_decision_making/
  with its models, fit, post-hoc and plot scripts), periodic_not_circular
  (periodic predictor, non-circular outcome).

## Work in phases and stop at each checkpoint
1. Data. Load without modifying the original. Report rows, missing values,
   and counts per condition and per group. Confirm the angle convention
   and convert to radians in [-pi, pi). Decide whether the outcome is a
   direction (von Mises), an axis (double the angles, then halve the
   estimates), or not an angle at all (periodic predictor). Plot raw
   angles on the circle per condition and per group.
   CHECKPOINT: summarise the design, the convention, anything odd.
2. Model. Name the example you are adapting and how my design differs.
   Decide whether each predictor acts on mean direction (mu),
   concentration (kappa), or both. These are different claims. Add group
   effects that match the repeated-measures structure. Consider a mixture
   only if the question or the plots call for one.
   CHECKPOINT: give the mu and kappa formulas and the group structure.
3. Priors. State each prior and what it implies for headings. Use a
   circular-uniform prior for the baseline direction unless there is real
   prior information. Use von Mises priors for angular shifts, Normal
   priors scaled to the predictor range for angular rates, and
   concentration priors on the pre-softplus scale (inverse_softplus). Simulate whole
   experiments from the priors and report the implied mean resultant
   length.
4. Fit and check. Fix and record the seed. Hard gates before
   interpretation: zero divergences, R-hat < 1.01 and bulk and tail
   ESS >= 400 for every reported parameter, using circular summaries
   and diagnostics for angular parameters (unwrap.circular.circular_summary
   with circ_diag="circular" in Python, diagnose_fit / Rhat_unwrap in R).
   If a gate fails, stop and report the numbers. Change one thing at a
   time (reparameterise, rescale a prior, align chain initial values,
   simplify) and re-check. Do not raise target_accept/adapt_delta or the
   number of draws as the first fix, and do not retry silently. Run
   posterior predictive checks of the circular mean and mean resultant
   length per condition (and per animal for a multilevel model). Compare models with
   PSIS-LOO and report Pareto-k > 0.7.
   CHECKPOINT: report diagnostics and checks, and say whether the fit
   is usable.
5. Answer. Report predicted mean directions in degrees with their
   convention, predicted kappa or mean resultant length per condition,
   and contrasts as wrapped circular differences computed per posterior
   draw, with circular credible intervals. Keep apart the precision of
   the mean (posterior uncertainty), the consistency of headings (kappa),
   and agreement between animals. List limitations of the design, the
   fit, and the checks.

## Figures
- Plot the raw data first, then estimates, then predictive checks.
- Use polar plots for distributions over direction (headings, the
  posterior of a mean direction, predictive distributions): zero at the
  top and clockwise unless my convention differs, density drawn outward
  from a ring at radius 1, data as dots on an outer rim. Use ordinary axes
  for everything else, including effects of continuous predictors. For a
  direction on a linear axis, use unwrap.circular.circular_band and
  unwrap.plots.plot_wrapped_band (or the same idea in R) so the line and
  its interval cross the +-180 degree seam without jumping.
- Show 90% HDIs. Show priors and posteriors over the parameters, not as
  densities multiplied on the circle.
- Arial, thin axes, outward ticks and no grid. Grey for the reference and
  priors, amber for the treatment, blue for estimates. Save PDF or SVG
  plus PNG.

## Rules
- Never average angles linearly or take a linear R-hat on raw angles.
- Use Bambi 0.22 or newer. Older versions apply the mean link to kappa in
  model.predict(kind="response_params") for a von Mises model
  (bambinos/bambi#1084). Read mu and kappa with
  unwrap.inference.graph_response_params and the log-likelihood with
  unwrap.inference.graph_log_likelihood, not by evaluating the PyMC graph
  on the stored posterior.
- A concentration coefficient is not a constant change in kappa. Compare
  predicted kappa at predictor values.
- Do not drop data, change priors, or change sampler settings without
  telling me why and showing the numbers before and after.
- Never present results from a fit that failed a gate.
- If I only gave a schema, generate a clearly labelled synthetic dataset
  to exercise the pipeline, and say so.
- Ask me only about details that change the model or the answer.

## Deliverable
A notebook or script that runs top to bottom from the raw data and
records the environment (package versions or lockfile), the seed, every
transformation, the formulas and priors with a reason for each, the
diagnostics, the predictive-check and result figures, and the answers. End with the
exact command to re-run it, and list which steps actually ran.
```

## Review what comes back

Before relying on the results, check that the agent did the following.

- It stated the angle convention, in a way that would catch a rotated or
  mirrored dataset.
- It named the example it adapted and justified the group structure.
- It reported divergences, R-hat and ESS for the parameters you care about,
  and showed the predictive checks instead of describing them.
- It reported mean direction and concentration separately, on the
  biological scale.
- It plotted the raw data, with polar plots for distributions over
  direction, ordinary axes where they read better, and 90% HDIs.
- It said which steps ran and which it skipped.

The [model chooser](choose-a-model.md), the [visual regression guide](regression-basics.md), and
[Choosing priors](priors.md) explain the decisions behind each phase.
