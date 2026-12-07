# Python setup

Use Python 3.12 or newer and install from GitHub in a virtual environment.
This keeps the notebook's dependencies together. If your machine's
`python` is older, the [uv option below](#optional-use-uv) installs the
right version for you.

## Install and open the tutorial

From a terminal:

```bash
git clone https://github.com/jgraving/unwrap.git
cd unwrap
python -m venv .venv
```

Activate the environment on macOS or Linux:

```bash
source .venv/bin/activate
```

On Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Then install the package and open the tutorial:

```bash
python -m pip install -e ".[notebook]"
python -m jupyterlab notebooks/circular_regression.ipynb
```

Select the kernel for this environment and run the cells in order. The tutorial
creates its own data, so no download is needed. It fits a circular generalized
linear model (GLM) using Bambi's formula interface, with `unwrap` links and
priors and PyMC performing Bayesian inference. Both mean direction and
directional concentration depend on a predictor. The tutorial shows how to
display uncertainty and compare model predictions with observations.

The [Python API guide](api.md#model-formulas-with-bambi) shows the Bambi formulas
for GLMs and their extension to multilevel GLMs for repeated observations of
animals or groups.

For an existing analysis environment, install just the package with:

```bash
python -m pip install git+https://github.com/jgraving/unwrap.git
```

## Optional: use uv

If you already use [uv](https://docs.astral.sh/uv/), you can install and run the
same tutorial from the repository root with:

```bash
uv venv --python 3.12
uv pip install -e ".[notebook]"
uv run --no-project jupyter lab notebooks/circular_regression.ipynb
```

If you do not have Python 3.12, `uv venv --python 3.12` downloads a
managed CPython 3.12 (into your user profile, no administrator or root
rights needed) before creating the environment.

## Prepare your angles

Python model inputs use **radians**. Convert degrees with `np.deg2rad` and keep
the reference direction and clockwise or anticlockwise convention consistent.
For the von Mises examples here, the mean direction uses the identity link,
and `circular_modulo` wraps reported angles to `[-pi, pi)`.

Summarize angles on the circle: the average of 179° and −179° is near 180°, not
0°. The tutorial demonstrates circular summaries and plots. The
[link guide](links.md) explains the mathematical conventions.

## Run a biological example

The [example guide](examples.md) lists each example and what its validated
run covers. The animal-behavior notebooks load their observations through
the `unwrap.datasets` accessors, which fetch the raw data from the
`jgraving/unwrap-data` repository on first use (cloned to
`~/.cache/unwrap-data`) and then resolve to the cache without network
access. The animal-behavior notebooks additionally need `seaborn`
(zebra and bat figures) and `pyarrow` (the parquet data files), installed
in the same environment:

```bash
python -m pip install seaborn pyarrow
```

The docs build displays saved notebook outputs. The [development guide](development.md#notebook-execution-local-only)
gives the command for a local end-to-end run. To make your own
analysis reproducible, record the repository commit and installed package
versions with your results.
