# Reporting your analysis

A reader of your paper should be able to tell what model you fitted, whether
the sampler converged, whether the model describes the data, and how large
each effect is. This page gives a checklist, a methods paragraph to adapt,
and example results sentences.

## Checklist

**Data**

- How headings were measured, their units, the zero direction and the
  sense of rotation (for example, degrees clockwise from north).
- How tracks became headings, if headings come from positions: the step
  length or time interval, and why ([Rediscretizing trajectories](rediscretization.md)).
- The number of animals, the number of headings per animal, and any
  exclusions.

**Model**

- The likelihood (von Mises, or a named mixture) and the link functions:
  identity for mean direction, softplus or log for concentration, and logit
  for a mixture weight.
- The formula for mean direction and the formula for concentration,
  including the animal-specific or group-specific effects.
- Every prior, as a table in the supplement if the list is long
  ([Choosing priors](priors.md)).
- Software and versions: `unwrap`, Bambi and PyMC, or brms and CmdStan.

**Sampling and convergence**

- Number of chains, warmup and retained draws, target acceptance rate
  and seed.
- R-hat and bulk and tail effective sample size, with the circular
  versions for every angular parameter
  ([Circular diagnostics](math/diagnostics.md)).
- The number of divergent transitions. A divergent transition is a step
  where the sampler's numerical approximation broke down, which warns that
  part of the posterior may not have been explored.

**Model checking and comparison**

- Posterior predictive checks on the summaries you interpret, such as
  mean direction and mean resultant length, at the population level and for
  individual animals.
- If you compare models: the criterion (for example leave-one-out
  cross-validation estimated by Pareto-smoothed importance sampling,
  PSIS-LOO, or leave-one-individual-out for repeated measures), the difference in
  expected log predictive density and its standard error.

**Results**

- Posterior means or medians with intervals, and the interval type and
  probability (the examples here use 90% highest-density intervals).
- Directions wrapped and summarised on the circle, in degrees or
  radians with the convention stated.
- Concentration as mean resultant length (0 to 1), which is easier to
  read than `kappa`. Give `kappa` as well if readers will reuse the value.
- Effects as differences between conditions or predictions at chosen
  predictor values. A concentration coefficient acts on the predictor
  before the softplus link is applied, so it is not a change in `kappa`.

## Getting the numbers

In Python, `check_convergence` reports the divergences, R-hat and effective
sample sizes of all parameters, and `circular_summary` gives a table of means
and intervals. Name every angular parameter in both:

```python
from unwrap.diagnostics import check_convergence, circular_summary
from unwrap.intervals import circ_hdi_centered
from unwrap.vonmises import resultant_length_from_concentration

print(check_convergence(idata, angles=["Intercept", "treatment"]))
summary = circular_summary(
    idata,
    var_names=["Intercept", "treatment", "kappa_Intercept", "kappa_treatment"],
    circ_var_names=["Intercept", "treatment"],
    hdi_prob=0.9,
)

# An angular effect, wrapped and summarised on the circle
mean, lo, hi = circ_hdi_centered(effect_draws, prob=0.9)
```

`resultant_length_from_concentration(kappa)` converts one concentration or an
array of draws to mean resultant lengths. Convert each draw first and summarise afterwards.

In R, `diagnose_fit` reports the number of divergent transitions and, for
each parameter, R-hat and bulk effective sample size, with circular versions
for the parameters you name. `diagnose_fit` does not report tail effective
sample size, so compute tail ESS separately. For an angle, centre the draws
on their circular mean and wrap them first, as `diagnose_fit` does:

```r
diagnose_fit(fit, circular_parameters = c("b_Intercept", "b_treatment"))

draws <- posterior::as_draws_array(fit)

# An ordinary parameter: iteration by chain matrix of draws
x <- posterior::extract_variable_matrix(draws, "b_kappa_treatment")
posterior::ess_tail(x)

# An angle: deviations from the circular mean of all chains pooled
a <- posterior::extract_variable_matrix(draws, "b_treatment")
posterior::ess_tail(wrap_pi(a - circular_mean(a)))
```

`resultant_length_from_concentration(kappa)` converts concentration draws to mean resultant length. The
[Python API guide](api.md#convergence-checks-and-summaries-unwrapdiagnostics) and
the [R API guide](api-r.md#convergence-checks) describe these functions.

## A methods paragraph to adapt

Replace the bracketed parts. Delete sentences that do not apply.

> We modelled headings with a multilevel von Mises generalized linear model
> fitted with the `unwrap` package [version] (Graving et al.) in
> [Bambi and PyMC / brms and CmdStan] [versions]. Mean direction and
> concentration were each given a linear predictor containing [treatment /
> covariates], with [animal]-specific intercepts [and treatment effects] to
> account for repeated measurements. Mean direction used an identity link,
> and concentration used a [softplus / log] link. Priors were [describe, or "listed
> in Table S1"]. We ran [4] chains of [1,000] warmup and [1,000] retained
> draws each (target acceptance rate [0.9]). All parameters had
> R-hat ≤ [1.01] and bulk and tail effective sample sizes ≥ [400], using
> circular versions of both diagnostics for angular parameters, and there
> were [no] divergent transitions. We checked the model with posterior
> predictive checks of [mean direction and mean resultant length] at the
> population and individual levels. [Models were compared by
> leave-one-individual-out cross-validation.] We report posterior means
> with 90% highest-density intervals (HDI). Directions are in degrees
> [clockwise from north], and concentration is reported as mean resultant
> length.

## Example results sentences

These sentences use the [beetle example](examples.md#artificial-light-reorients-nocturnal-dung-beetles).

A change in mean direction:

> With the floodlight on, the population mean direction shifted by 72°
> clockwise (90% HDI: 49° to 96°), toward the floodlight.

A change in concentration at two levels:

> Individual beetles held consistent bearings in both conditions (mean
> resultant length within beetles: 0.89 [0.87, 0.91] with the light off and
> 0.92 [0.90, 0.94] with the light on). Agreement between beetles rose from
> 0.28 [0.22, 0.35] to 0.89 [0.86, 0.93].

A prediction on the scale of the behavior:

> For a beetle at the population mean direction and concentration
> (individual offsets set to zero), the predicted probability of an exit
> within 45° of the nominal floodlight bearing (202.5°) rose from 0.23
> [0.00, 0.57] to 0.78 [0.46, 0.97].

State what a prediction is conditional on. The probabilities above are for
the population-level direction and concentration, not an average over the
ten beetles, and they depend on the assumed floodlight bearing.

Write what changed and by how much, with the interval. Avoid reporting only
that an interval excludes zero: that sentence turns an estimate back into a
significance test. If you are used to reporting test statistics and
*p*-values, [Coming from classical circular tests](classical-tests.md)
maps each test to the model term that answers the same question.

## Citing

Cite the paper for the method and the packages that fitted the model
([Citation](index.md#citation)), together with Bambi and PyMC, or brms and
Stan.
