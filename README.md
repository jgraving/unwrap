<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/unwrap-logo-dark.svg">
    <img src="docs/assets/unwrap-logo.svg" alt="unwrap — Bayesian circular regression" width="340" height="117">
  </picture>
</p>

<p align="center">
  <a href="https://circularstats.org/unwrap/"><img alt="Docs" src="https://img.shields.io/badge/docs-circularstats.org-087f7c?style=flat-square"></a>
  <a href="https://circularstats.org/unwrap/getting-started/"><img alt="Python setup" src="https://img.shields.io/badge/Python-setup-087f7c?style=flat-square"></a>
  <a href="https://circularstats.org/unwrap/getting-started-r/"><img alt="R setup" src="https://img.shields.io/badge/R-setup-087f7c?style=flat-square"></a>
  <a href="https://circularstats.org/unwrap/api/"><img alt="Python API" src="https://img.shields.io/badge/Python-API-087f7c?style=flat-square"></a>
  <a href="https://circularstats.org/unwrap/api-r/"><img alt="R API" src="https://img.shields.io/badge/R-API-087f7c?style=flat-square"></a>
  <a href="https://circularstats.org/unwrap/examples/"><img alt="Examples" src="https://img.shields.io/badge/examples-notebooks-087f7c?style=flat-square"></a>
</p>
<p align="center">
  <a href="https://github.com/jgraving/unwrap/actions/workflows/tests.yml"><img alt="Tests" src="https://img.shields.io/github/actions/workflow/status/jgraving/unwrap/tests.yml?branch=main&amp;label=tests&amp;style=flat-square"></a>
  <a href="https://github.com/jgraving/unwrap/actions/workflows/docs.yml"><img alt="Documentation build" src="https://img.shields.io/github/actions/workflow/status/jgraving/unwrap/docs.yml?branch=main&amp;label=docs%20build&amp;style=flat-square"></a>
  <a href="LICENSE.md"><img alt="License: Apache 2.0" src="https://img.shields.io/badge/license-Apache%202.0-blue?style=flat-square"></a>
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

`unwrap` works with Python and R:

- **Python:** install the `unwrap` Python package and write models in
  **PyMC** or **Bambi**, a formula-based interface built on PyMC. See the
  [Python API guide](docs/api.md).
- **R:** install the `unwrap` R package and write models as **brms**
  formulas with its `unwrap_von_mises` family, fitted with Stan through
  CmdStan. See the [R API guide](docs/api-r.md).

`unwrap` adds tools for angles:

- **Models:** circular priors, a softplus link for concentration, and von
  Mises mixtures.
- **Post-processing:** wrapping, circular summaries, and converting
  concentration to mean resultant length.
- **Plotting:** figures of directions and their uncertainty.
- **Diagnostics:** circular R-hat and effective sample size. The same
  diagnostics are now merged into ArviZ
  ([arviz-stats#610](https://github.com/arviz-devs/arviz-stats/pull/610))
  and will ship in its next release after 1.3.3.
- **Model comparison:** leave-one-animal-out cross-validation.
- **Data:** loaders for the example datasets.

Both packages provide these tools. The [Python API guide](docs/api.md) and
[R API guide](docs/api-r.md) list the functions in each language.

The repository also includes a limited set of [MATLAB examples](#matlab).

<p align="center">
  <a href="https://circularstats.org/unwrap/choose-a-model/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="docs/assets/unwrap-model-map-dark.svg">
      <img src="docs/assets/unwrap-model-map.svg" alt="Getting started with unwrap: learn the foundations, set up Python or R, or use a coding agent, then match your data and question to a multilevel GLM or a multilevel mixture GLM and its worked examples. The same links are in the table below." width="600">
    </picture>
  </a>
</p>

The map links to each page in the [interactive version](https://circularstats.org/unwrap/choose-a-model/).
The same links are here:

| Start here | Links |
| --- | --- |
| Learn the foundations | [Biological questions](docs/choose-a-model.md#start-from-your-data-and-question) · [Angles](docs/angle-basics.md) · [GLMs](docs/regression-basics.md) · [Bayesian basics](docs/bayes-basics.md) |
| Set up to run a notebook | [Python setup](docs/getting-started.md) · [R setup](docs/getting-started-r.md) · simulated regression in [Python](notebooks/circular_regression.ipynb) or [R](notebooks_r/circular_regression.ipynb) |
| Use a coding agent | [Prompt](docs/coding-agents.md#copyable-prompt) |
| Match your data and question | [Choose a model](docs/choose-a-model.md) · [Multilevel GLM](docs/math/glmms.md) · [Multilevel mixture GLM](docs/math/mixtures.md) |
| Treatment groups | Beetle light pollution ([Python](notebooks/beetle_light_pollution/beetle_light_pollution.ipynb) · [R](notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb)) |
| Treatment + continuous predictors | Zebra group escape ([Python](notebooks/zebra_group_escape/zebra_group_escape.ipynb) · [R](notebooks_r/zebra_group_escape/zebra_group_escape.ipynb)) |
| Continuous predictors | Locust marching ([Python](notebooks/locust_marching/locust_marching.ipynb) · [R](notebooks_r/locust_marching/locust_marching.ipynb)) |
| Mixtures | Bat homing ([Python](notebooks/bat_homing/bat_homing.ipynb) · [R](notebooks_r/bat_homing/bat_homing.ipynb)) · Locust decision ([Python](notebooks/locust_decision/locust_decision.ipynb) · [R](notebooks_r/locust_decision/locust_decision.ipynb)) |

The [notebook guide](notebooks/README.md) describes every biological analysis.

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
animals might orient toward a cue without becoming more consistent, or become
more consistent without changing their mean direction. Modelling both
parameters is called **distributional regression**. It extends the usual GLM
approach beyond modelling only the mean.

The [visual regression guide](docs/regression-basics.md) shows what GLMs and
multilevel GLMs estimate. The [Python API guide](docs/api.md#model-formulas-with-bambi)
writes them as Bambi formulas and the [R API guide](docs/api-r.md) as brms
formulas. The
[mathematical guide](docs/math/von-mises.md)
builds from the von Mises likelihood through GLMs, multilevel GLMs, and mixture
extensions, with equations and biological interpretations at each level.

## Getting started in Python

The Python package is published on PyPI as `unwrap-circular` (the name
`unwrap` was taken) and is imported as `unwrap`. We recommend installing
with [uv](https://docs.astral.sh/uv/getting-started/installation/). To add
it to a uv project:

```bash
uv add unwrap-circular
```

Or install it into a standalone virtual environment:

```bash
uv venv --python 3.12
uv pip install unwrap-circular
uv run --no-project python -c "import unwrap"
```

Python 3.12 or newer is required, and `uv venv --python 3.12` downloads it
if needed. See the [setup guide](docs/getting-started.md) to run a notebook
in this environment. To install the latest development version from GitHub
instead, use `uv pip install git+https://github.com/jgraving/unwrap.git`.

For local development, clone the repository and install in editable mode:

```bash
git clone https://github.com/jgraving/unwrap.git
cd unwrap
uv venv --python 3.12
uv pip install -e .
```

#### Install with pip

Without uv, install from PyPI in a virtual environment:

```bash
python -m venv .venv
# macOS / Linux
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1

python -m pip install --upgrade pip
python -m pip install unwrap-circular
```

### Quick start: circular regression in Python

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

The [Python circular regression notebook](notebooks/circular_regression.ipynb)
continues from this fit to plot the fitted curves and predictive checks.

## Getting started in R

Install the R package from GitHub. It needs
[brms](https://paulbuerkner.com/brms/) and CmdStan through
[cmdstanr](https://mc-stan.org/cmdstanr/):

```r
install.packages("remotes")
remotes::install_github("jgraving/unwrap")

# CmdStan, once per machine
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                       getOption("repos")))
cmdstanr::install_cmdstan()

library(unwrap)  # also attaches brms
```

The package is not on CRAN. On Windows, install
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) first so CmdStan can
compile models.

### Running the R notebooks with the pinned environment

The example notebooks in [`notebooks_r/`](notebooks_r/) run from a clone of
this repository with a pinned package environment:

```bash
git clone https://github.com/jgraving/unwrap.git
cd unwrap
```

Then, in R 4.5.3 started from the repository root, restore the pinned packages
and install CmdStan once:

```r
ru <- "https://stan-dev.r-universe.dev"
cran <- "https://packagemanager.posit.co/cran/2026-11-03"
repos <- c(CRAN = cran, setNames(ru, ru))

install.packages("renv", repos = repos)
renv::activate()
renv::load()
renv::restore(repos = repos)

cmdstanr::install_cmdstan(version = "2.40.0")
```

A few packages need system libraries first, and a first install can take 20 to
60 minutes. The [R setup guide](docs/getting-started-r.md) lists the commands
for Linux, macOS and Windows, and how to run the examples in RStudio/Quarto or
Jupyter. `renv.lock` pins the exact recorded versions.

On Linux, WSL2 or Apple silicon Macs you can instead get R with every pinned
package, CmdStan, Python 3.12 with uv, and Quarto in one step with
[Nix](https://nixos.org), by running `nix-shell` from the repository root. See
the [Nix section of the setup guide](docs/getting-started-r.md#alternative-a-nix-shell).

### Quick start: circular regression in R

This example simulates headings at nine levels of a predictor `x` and fits a
circular GLM in which both mean direction (`mu`) and concentration (`kappa`)
depend on `x`. In a biological study, `x` might be a standardised cue strength
and `y` the animal's heading. The brms formulas `y ~ x` and `kappa ~ x` specify
the two relationships, and the `unwrap_von_mises` family supplies their links.

```r
library(unwrap)

set.seed(42)
levels_x <- seq(-1, 1, length.out = 9)
x <- rep(levels_x, each = 80)
y <- unlist(lapply(levels_x, function(z) mod_circular(as.numeric(
    circular::rvonmises(80, vmu(mod_circular(1.5 + 2 * z)),
                        softplus(2 + 2 * z))))))
data <- data.frame(x = x, y = y)

form <- bf(y ~ x, kappa ~ x, family = unwrap_von_mises)
priors <- (
  # effectively uniform around the circle
  prior("unwrap_von_mises(0, 2.220446049250313e-16)", class = "Intercept", dpar = "mu") +
  prior("normal(0, pi()/2)", class = "b", dpar = "mu") +
  prior("normal(2.0, 0.5)", class = "Intercept", dpar = "kappa") +
  prior("normal(0.0, 1.0)", class = "b", dpar = "kappa")
)

fit <- brm(
  form, data = data, prior = priors,
  stanvars = stan_unwrap_fun + modulo_circular_fun,
  chains = 4, iter = 1000, warmup = 500, cores = 4, seed = 42,
  control = list(adapt_delta = 0.9), backend = "cmdstanr"
)

# angles: circular mean, SD, R-hat and ESS
diagnose_fit(fit, circular_parameters = c("b_Intercept"))
```

The [R circular regression notebook](notebooks_r/circular_regression.ipynb)
continues from this fit to plot the fitted curves and predictive checks.

## Reading the results

Angles are in **radians**.

- **Mean direction (`mu`)** uses the `identity` link, meaning the model uses
  the intercept-plus-slope value as it is. The von Mises distribution already
  treats `mu` and `mu + 2*pi` as the same direction, so `mu` needs no limits
  while fitting. When you report `mu`, wrap it into `[-pi, pi)` with
  `unwrap.circular.circ_mod` in Python or `mod_circular` in R. The mean slope
  is the change in direction, in radians, per unit of `x`.
- **Concentration (`kappa`)** uses the `softplus` link, a smooth function that
  maps any number to a positive one. Larger `kappa` means directions cluster
  more tightly. The concentration slope is on the scale before softplus, so
  judge its size by comparing predicted `kappa` at different values of `x`.
- The mean-intercept prior, a von Mises prior with near-zero concentration
  (`CircularUniformPrior()` in Python, `unwrap_von_mises(0, 2.220446049250313e-16)`
  in R), gives every direction nearly equal weight.

The priors above are examples. Adapt them to the scale of your predictors.
Before you interpret results, check that the sampler worked and compare data
simulated from the fitted model with your observations (a posterior predictive
check).

To check the sampler, list your angle parameters in `circular_parameters` of
`diagnose_fit` in R, or in `circ_var_names` of `circular_summary` in Python,
as the examples do for the intercept. Two numbers tell you whether the chains
(independent runs of the sampler) agree: **R-hat** should be close to 1, and the
**effective sample size (ESS)** says how many independent draws the chains are
worth. For angles, these functions measure how far apart chains are around
the circle, so chains that land on the same direction count as agreeing even if
their raw values differ by `2*pi`. Without this, a model that has worked can
look as if it failed. See
[diagnostics for angles](https://circularstats.org/unwrap/math/diagnostics/).

In the simulated data the preferred heading passes through ±180° and
concentration rises from 0.69 to 4.02 across the predictor range. The circular
regression notebooks in [R](notebooks_r/circular_regression.ipynb) and
[Python](notebooks/circular_regression.ipynb) plot fitted curves and predictive
checks against that known pattern.

## Comparing models

To choose between models, ask how well each one predicts data it has not
seen. For repeated observations of animals, the useful question is usually
how well a model predicts a **new animal**, so each animal's data should be
left out as a whole. Refitting the model once per animal is slow.
`loo_group_marginal` estimates the same result from a single fit (using Pareto
smoothed importance sampling, PSIS), and `compare_group_loo` ranks the models.
It also lists any animals where the shortcut is unreliable, so you can refit
the model without just those animals. The functions are in
`unwrap.inference` in Python and in the R package. See leave-one-individual-out
in the [Python API guide](docs/api.md#leave-one-individual-out) and the
[R API guide](docs/api-r.md#leave-one-individual-out) for how to use them.

## Examples and documentation

Start with circular regression in [Python](notebooks/circular_regression.ipynb)
or [R](notebooks_r/circular_regression.ipynb), which generates a small
dataset and walks through fitting, interpreting, and checking a model. The
biological analyses are in [`notebooks/`](notebooks/) (Python) and
[`notebooks_r/`](notebooks_r/) (R). The [notebook guide](notebooks/README.md)
describes each analysis and its data requirements, and the
[examples page](docs/examples.md) lists them all.

The [documentation](https://circularstats.org/unwrap/) includes installation,
[a visual guide to circular GLMs and multilevel GLMs](docs/regression-basics.md), biological interpretation, circular
links, and API guides for [Python](docs/api.md), [R](docs/api-r.md) and
[MATLAB](docs/api-matlab.md). Readers familiar with GLMs can go directly to the
[link conventions](docs/links.md).

### Running the R examples

Each R notebook can be run in RStudio/Quarto (the `.qmd` file, plain R) or in
Jupyter (the `.ipynb` file, R kernel), after the one-time
[R setup](docs/getting-started-r.md). The notebooks load the package code
from the clone with `source()`, so edits to [`R/`](R/) take effect without
reinstalling.

The standalone example
[`inst/examples/brms_example.R`](inst/examples/brms_example.R) fits a
one-predictor model to
[`inst/examples/vonmises_data.csv`](inst/examples/vonmises_data.csv). With the
package installed, run it from anywhere with
`source(system.file("examples", "brms_example.R", package = "unwrap"))`.
Further analysis is in
[the R Markdown analysis](docs/Circular%20Dataset%20Structures.Rmd). The
[R API guide](docs/api-r.md) documents every function, and
`help(package = "unwrap")` lists them in R.

### Reproducing the paper's figures

One command rebuilds the paper's figures and the numbers quoted with them
from the saved model fits, without refitting anything. That covers the main
figures and the supplementary and example figures the notebooks draw (the
driver calls the notebooks' plot functions on the stored fits):

```bash
uv venv --python 3.12
uv pip install -e ".[figure]"
uv run --no-project python tools/reproduce_paper.py \
    --font-dir /path/to/arial --paper-repo /path/to/circstats
```

Each figure script reads its data from
[`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data) at a
pinned commit, and its fits from
[`jgraving/unwrap-fits`](https://github.com/jgraving/unwrap-fits) (or from
unwrap-data's history at that commit), and checks every file against a
SHA-256 checksum. A missing
file, a checksum mismatch, a failing script, or a non-Arial font in a PDF
fails that figure and the run exits with an error; nothing is ever refit,
and posterior-predictive draws use fixed seeds. A second run writes
byte-identical files. The figures are written
to `build/paper/figures/` under the file names the paper uses, the numbers to
`build/paper/numbers/`, and `build/paper/manifest.json` records the commands,
checksums, and which figures differ from the copies in `--paper-repo` (whose
`figures/` folder they are copied into).

Not every figure in the paper comes from this command:

- Static artwork with no code, kept as is in the paper repository:
  `locust_vr_schematic.pdf`.
- The getting-started map `unwrap-model-map.pdf` and its link overlay
  `unwrap-model-map.tex`, drawn by `python tools/draw_starting_model_map.py
  --paper unwrap-model-map.svg --paper-tex unwrap-model-map.tex` and converted
  to PDF with Arial installed (for example with CairoSVG).
- Not reproduced yet: the simulation-appendix figure
  `kappa_reference_points`, redrawn as vectors without committed drawing
  code. All four correlated-steps figures are reproduced
  (`heading-autocorrelation`, `heading-autocorrelation-step-length`).

With `--paper-repo`, the run fails if the manuscript includes a figure that
is none of these, so a new figure cannot drop out of the reproduction.

Requirements: Python 3.12 with the `figure` extra, git, network access to
GitHub for the first run (about 3 GB: a 1.4 GB sparse checkout of
`unwrap-data` at the pinned commit, which the locust decision and zebra
figures read, the 1.4 GB of fits the scripts pin, downloaded from
`unwrap-fits` into it, and about 180 MB of other fits and data, cached under
`.cache/paper/` and `.cache/*-figure/`; `--offline` then reuses them), and
Arial (see [AGENTS.md](AGENTS.md#figure-fonts-arial-only)). `--list` shows the
figures and `--only NAME ...` runs some of them.

The zebra figure computes its leave-one-zebra-out comparison and density
grids from the fits (no sampling) and keeps them in
`.cache/zebra-figure/summaries/`. Install JAX to run that on a GPU
(`uv pip install "jax[cuda12]"`); with NumPy alone it takes hours. On a
20-core workstation with a GTX 1080 Ti a full run with the fits and the
zebra summaries already cached takes about 10 minutes, with or without
`--offline`. The first run also downloads the fits and computes the zebra
summaries, which adds about 7 minutes.

## MATLAB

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

<p align="center">
  <img src="assets/circstats-graphical-abstract/circstats_graphical_abstract.png" alt="Graphical abstract: circular regression with unwrap" width="800">
</p>

## Contributing

See the [development guide](docs/development.md) for tests, documentation builds,
and the scope of automated checks.

## License

[Apache License 2.0](LICENSE.md).
