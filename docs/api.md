# Python reference

This page lists every function of the Python package by task. Each name links to its
entry, with the parameters, the returned values, examples and the source code.

Models are written with [Bambi](https://bambinos.github.io/bambi/), which uses formulas, or
[PyMC](https://www.pymc.io/projects/docs/en/stable/). `unwrap` adds what circular data need
around them: links, priors, families for mixtures, convergence checks and summaries of angles.
Import each function from its module, as in `from unwrap.circular import circular_mean`.

Angles are in **radians**, unless the name or the entry of a function says degrees.

## Model formulas with Bambi

A von Mises GLM has two regressions, one for the mean direction and one for the
concentration `kappa`. Both are fitted together to the same headings:

```python
import bambi as bmb

from unwrap.diagnostics import check_convergence
from unwrap.link.bambi import LINKS
from unwrap.prior import CircularUniformPrior

model = bmb.Model(
    bmb.Formula("heading ~ cue", "kappa ~ cue"),
    data,
    family="vonmises",
    link={"mu": "identity", "kappa": LINKS["softplus"]},
    priors={"Intercept": CircularUniformPrior()},
)
idata = model.fit()
print(check_convergence(idata, angles=["Intercept", "cue"]))
```

`heading` is a column of angles in radians and `cue` a treatment. `heading ~ cue` estimates the
effect of the cue on the mean direction, and `kappa ~ cue` its effect on the concentration
(directional consistency). The [regression tutorial](notebooks/circular_regression.ipynb) goes
through a complete analysis.

If each individual is measured several times, add effects of the individual:

```python
formula = bmb.Formula(
    "heading ~ cue + (1 + cue | individual)",
    "kappa ~ cue + (1 | individual)",
)
```

`(1 + cue | individual)` lets the direction without the cue and the response to it vary between
individuals, and `(1 | individual)` the concentration. The response of an individual can only be
estimated if it was tested with and without the cue. [Multilevel circular
GLMs](math/multilevel-circular-glms.md#circular-offsets-between-animal-concentration) explains how
these effects differ from circular offsets.

### Explicit models with PyMC

In PyMC, apply the inverse links to the linear predictors yourself:

```python
import pymc as pm

from unwrap.distributions import CircularUniform
from unwrap.link.pymc import softplus

with pm.Model():
    intercept = CircularUniform("intercept")
    slope = pm.Normal("slope", 0, 1)
    kappa_intercept = pm.Normal("kappa_intercept", 2, 1)
    kappa_slope = pm.Normal("kappa_slope", 0, 1)
    pm.VonMises("heading", mu=intercept + slope * x,
                kappa=softplus(kappa_intercept + kappa_slope * x), observed=y)
    idata = pm.sample()
```

## Angles and distributions

<!-- functions: circular vonmises intervals bootstrap -->

## Prepare the data

<!-- functions: trajectory autocorrelation targets neighbors datasets simulate -->

## Write the model

<!-- functions: link prior distributions families hmm -->

## Check and compare models

<!-- functions: diagnostics predictive loo -->

## Summarize a fit

<!-- functions: posterior population mixture segmentation mediation -->

## Figures and saved fits

<!-- functions: plots cache -->
