# Python setup

## Install the package

We recommend [uv](https://docs.astral.sh/uv/getting-started/installation/)
for managing the Python environment. To use `unwrap` in your own analysis,
create a virtual environment with Python 3.12 or newer and install the
package from PyPI, where it is published as `unwrap-circular` (the import
name is still `unwrap`):

```bash
uv venv --python 3.12
uv pip install unwrap-circular
```

```python
import unwrap
```

If you do not have Python 3.12, `uv venv --python 3.12` downloads a
managed CPython 3.12 (into your user profile, no administrator or root
rights needed) before creating the environment. To add `unwrap` to an
existing uv project instead, run `uv add unwrap-circular`. For the latest
development version, install from GitHub with
`uv pip install git+https://github.com/jgraving/unwrap.git`. The
[Python reference](api.md) documents every function.

## Install and open the tutorial

From a terminal:

```bash
git clone https://github.com/jgraving/unwrap.git
cd unwrap
uv venv --python 3.12
uv pip install -e ".[notebook]"
uv run --no-project jupyter lab notebooks/circular_regression/circular_regression.ipynb
```

Select the kernel for this environment and run the cells in order. The tutorial
creates its own data, so no download is needed. It fits a circular generalized
linear model (GLM) using Bambi's formula interface, with `unwrap` links and
priors and PyMC performing Bayesian inference. Both mean direction and
directional concentration depend on a predictor. The tutorial shows how to
display uncertainty and compare model predictions with observations.

The [Python reference](api.md#model-formulas-with-bambi) shows the Bambi formulas
for GLMs and their extension to multilevel GLMs for repeated observations of
animals or groups.

## Alternative: use pip and venv

Without uv, use the standard library's `venv` and `pip` with a Python 3.12
or newer interpreter. From the repository root:

```bash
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
python -m jupyterlab notebooks/circular_regression/circular_regression.ipynb
```

To install only the package in your own environment, use
`python -m pip install unwrap-circular`.

## Prepare your angles

Python model inputs use **radians**. Convert degrees with `np.deg2rad` and keep
the reference direction and clockwise or anticlockwise convention consistent.
The models estimate the mean direction directly in radians, with no
transformation, so a fitted direction can fall outside `[-pi, pi)`, for
example at $3\pi/2$ instead of $-\pi/2$. Both describe the same direction.
`circular_modulo` wraps angles into `[-pi, pi)` for reporting.

Summarize angles on the circle: the average of 179° and −179° is near 180°, not
0°. The tutorial demonstrates circular summaries and plots. The
[link guide](links.md) explains the mathematical conventions.

## Run a biological example

The [example guide](examples.md) lists each example and what its validated
run covers. The animal-behavior notebooks download their observations from
the [unwrap-data](https://github.com/jgraving/unwrap-data) repository the first time they run (through
`unwrap.datasets`) into `~/.cache/unwrap-data`, and reuse that copy after
that without network access. They also need `seaborn`
(zebra and bat figures) and `pyarrow` (the parquet data files), installed
in the same environment:

```bash
uv pip install seaborn pyarrow
```

(With pip: `python -m pip install seaborn pyarrow`.)

The docs build displays saved notebook outputs. The [development guide](development.md#notebook-execution-local-only)
gives the command for a local end-to-end run. To make your own
analysis reproducible, record the repository commit and installed package
versions with your results.
