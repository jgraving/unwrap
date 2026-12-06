<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/unwrap-logo-dark.svg">
    <img src="docs/assets/unwrap-logo.svg" alt="unwrap — Bayesian circular regression" width="560" height="193">
  </picture>
</p>

`unwrap` helps you explain which direction animals tend to move in, how consistent their
directions are, and how these patterns change with experimental conditions.
It brings circular data into **Bayesian generalized linear models (GLMs)**:
regression models that relate an outcome, such as heading, to predictors such
as treatment, neighbour density, or a directional cue.

For repeated observations of animals or groups, **multilevel GLMs** (also
called hierarchical models) add individual or group differences to those
relationships. They separate variation within animals from variation
between animals while estimating population-level responses.

The Python package targets **PyMC** for flexible model construction and Bayesian
inference, and **Bambi**, a high-level, formula-based interface built on PyMC
for GLMs and multilevel GLMs. `unwrap` supplies the softplus link for concentration, circular priors, a function that wraps angles for reporting, and circular summaries and convergence checks for these existing
APIs. The repository also includes examples in **R** and **MATLAB**.

[Choose a model](docs/choose-a-model.md) ·
[Try a worked example](notebooks/circular_regression.ipynb) ·
[Use a coding agent](docs/coding-agents.md#copyable-prompt) ·
[Explore the biological analyses](notebooks/README.md)

## What can you learn from a circular model?

A change in average direction and a change in directional consistency are
different biological responses. The models here estimate both:

- **Mean direction:** the direction around which observations tend to cluster.
- **Directional concentration:** how tightly observations cluster around that
  direction. Higher concentration means more consistent directions.
- **Individual differences:** repeated observations can be grouped by animal,
  separating differences between animals from variation within an animal.

The framework uses the **von Mises distribution**, a circular counterpart of
the normal distribution that treats 359° and 1° as neighbouring directions.
Predictors can influence mean direction, concentration, or both. For example,
animals might turn toward a cue without becoming more consistent, or become
more consistent without changing their mean direction. Modelling both
parameters is called **distributional regression**. It extends the usual GLM
approach beyond modelling only the mean.

The [visual regression guide](docs/regression-basics.md) shows what GLMs and
multilevel GLMs estimate, and the [Python API guide](docs/api.md#model-formulas-with-bambi)
writes them as Bambi formulas. The
[mathematical guide](docs/math/von-mises.md)
builds from the von Mises likelihood through GLMs, multilevel GLMs, and mixture
extensions, with equations and biological interpretations at each level.

## Python installation

Install from GitHub in a virtual environment:

```bash
python -m venv .venv
# macOS / Linux
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1

python -m pip install --upgrade pip
python -m pip install git+https://github.com/jgraving/unwrap.git
```

Python 3.12 or newer is required. Install using the GitHub URL shown above.
See the [setup guide](docs/getting-started.md) to run a notebook in this environment.

### Install with uv

With [uv installed](https://docs.astral.sh/uv/getting-started/installation/):

```bash
uv venv --python 3.12
uv pip install git+https://github.com/jgraving/unwrap.git
uv run --no-project python -c "import unwrap"
```

To add `unwrap` to an existing uv project instead:

```bash
uv add git+https://github.com/jgraving/unwrap.git
```

For local development, clone the repository and install in editable mode:

```bash
git clone https://github.com/jgraving/unwrap.git
cd unwrap
python -m pip install -e .
```

## Quick start: circular regression in Python

This example generates synthetic angles and fits a circular GLM in which both
mean direction (`mu`) and concentration (`kappa`) depend on a predictor `x`.
In a biological study, `x` might be a standardised measure of neighbour density
and `y` the animal's heading. Bambi's formulas `y ~ x` and `kappa ~ x` specify
the two relationships, and `unwrap` supplies their links and a circular prior.

```python
import numpy as np
import bambi as bmb

from unwrap.circular import circular_summary

from unwrap.data import generate_circular_regression_data
from unwrap.link.bambi import LINKS
from unwrap.prior import CircularUniformPrior

data = generate_circular_regression_data(
    num_samples=720,
    x_range=(-1, 1),
    mean_intercept=1.5,
    mean_slope=2,
    conc_intercept=2,
    conc_slope=2,
    mean_link="identity",
    conc_link="softplus",
    seed=42,
)

model = bmb.Model(
    bmb.Formula("y ~ x", "kappa ~ x"),
    data,
    family="vonmises",
    link={"mu": "identity", "kappa": LINKS["softplus"]},
    priors={
        "Intercept": CircularUniformPrior(),
        "x": bmb.Prior("Normal", mu=0, sigma=0.5 * np.pi),
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=2, sigma=0.5),
            "x": bmb.Prior("Normal", mu=0, sigma=1),
        },
    },
    center_predictors=False,
)

idata = model.fit(draws=1000, tune=1000, chains=4, random_seed=42)

print(
    circular_summary(
        idata,
        var_names=["Intercept", "x", "kappa_Intercept", "kappa_x"],
        circ_var_names=["Intercept"],  # angles: circular R-hat and ESS
    )
)
```

Angles are in **radians**. The mean direction uses the `identity` link: the
von Mises likelihood depends on `mu` only through `cos(theta - mu)`, so the
mean predictor can stay unwrapped on the real line, and the likelihood wraps it
onto the circle. Wrap posterior draws and predictions of `mu` to `[-pi, pi)`
with `circular_modulo` (or `unwrap.circular.circ_mod`) when you report them.
The `softplus` link maps the concentration predictor to positive
values. Larger `kappa` means a more concentrated distribution of angles.
These **inverse links** turn the intercept-plus-slope predictions into valid
directions and concentrations. The mean slope describes angular change in
radians per unit of `x`. The concentration slope is on the
pre-softplus scale, so interpret its size through predicted `kappa` values.
`CircularUniformPrior()` approximates a uniform distribution on the circle
using a von Mises distribution with near-zero concentration.

Priors express plausible parameter values before fitting. Those above are
illustrative and should be adapted to the scale of your predictors. Inspect
sampling diagnostics and use posterior predictive checks, comparing observations
simulated from the fitted model with your data, before interpreting results.
Use circular summaries for angular parameters, as shown for the intercept.
This includes the convergence checks: because the von Mises likelihood repeats
every full turn, chains can agree on a direction while sitting `2*pi` apart,
and the ordinary R-hat then reports values of 1.5 or more for a model that has
converged. Standard tools compute R-hat and ESS this way for every parameter.
`circular_summary` instead uses versions that ignore full turns for the angles
named in `circ_var_names` (in R, `diagnose_fit` with `circular_parameters`). See [convergence checks for
angles](https://jgraving.github.io/unwrap/math/diagnostics/).

In this simulation the preferred heading crosses the ±180° seam and concentration
rises from 0.69 to 4.02 across the predictor range. The [circular regression
notebook](notebooks/circular_regression.ipynb) repeats trials at nine cue levels
and plots fitted curves and predictive checks against that known pattern.

## Examples and documentation

Start with [circular regression](notebooks/circular_regression.ipynb), which
generates a small dataset and walks through fitting, interpreting, and checking
a model. The [notebook guide](notebooks/README.md) describes the biological
analyses and their data requirements.

The [documentation](https://jgraving.github.io/unwrap/) includes installation,
[a visual guide to circular GLMs and multilevel GLMs](docs/regression-basics.md), biological interpretation, circular
links, and API guides for Python, R and MATLAB. Readers familiar with GLMs can go directly
to the [link conventions](docs/links.md) and
[API guide](docs/api.md).

## R and MATLAB

The R and MATLAB implementations have separate one-time setup requirements.
installing the Python package does not install the R or MATLAB dependencies.
The R study notebooks analyze the same biological datasets as their Python
counterparts. The two simulated regression tutorials draw independent samples
from the same model (see the [examples](docs/examples.md)).

### R

The full R study notebooks live under
[`notebooks_r/`](notebooks_r/). They run end to end with a pinned, one-time
package environment, described on the [R setup](docs/getting-started-r.md)
page, and `renv.lock` pins the exact recorded versions. Each example can be
run in RStudio/Quarto (the `.qmd` file, plain R) or in Jupyter (the
`.ipynb` file, R kernel).

The standalone example [`R/brms_example.R`](R/brms_example.R) uses
[`R/unwrap_family.R`](R/unwrap_family.R) to define the custom von Mises family
for brms, the same machinery the R notebooks build on. It loads `brms` and
`circular` and uses [`R/vonmises_data.csv`](R/vonmises_data.csv). Its relative
paths assume that the working directory is `R/`. Additional functions and
analysis are in [`R/unwrap_functions.R`](R/unwrap_functions.R),
[`R/unwrap_helpers.R`](R/unwrap_helpers.R) and
[the R Markdown analysis](docs/Circular%20Dataset%20Structures.Rmd). The
[R guide](docs/api-r.md) documents every helper.

### MATLAB

Start with [the MATLAB setup notes](Matlab/ReadmeMATLAB.txt) and
[`Matlab/UnwrapStan.m`](Matlab/UnwrapStan.m). The Stan example requires
MatlabStan, MatlabProcessManager, and CmdStan, with paths and version settings
adjusted for your installation.

For native MATLAB sampling, run
[`Matlab/MatlabOnly.m`](Matlab/MatlabOnly.m) for a small circular regression,
or [`Matlab/CircularDatasetStructures.m`](Matlab/CircularDatasetStructures.m)
for examples of treatment effects and individual differences using the bundled
CSV datasets. These use `hmcSampler` from the Statistics and Machine Learning
Toolbox and do not require Stan. The dataset analysis loads its helpers from
[`Matlab/unwrap_functions/`](Matlab/unwrap_functions/). The
[MATLAB guide](docs/api-matlab.md) documents both routes and every helper.

## Citation

> Graving, J. M., Sayin, S., Costelloe, B. R., Goldshtein, A., and Foster, J. J.
> *Unwrapping Circular Statistics with Bayesian Multilevel Models.*

## Contributing

See the [development guide](docs/development.md) for tests, documentation builds,
and the scope of automated checks.

## License

[Apache License 2.0](LICENSE.md).
