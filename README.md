<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://github.com/jgraving/unwrap/raw/main/docs/assets/unwrap-logo-dark.svg">
    <img src="https://github.com/jgraving/unwrap/raw/main/docs/assets/unwrap-logo.svg" alt="unwrap — Bayesian circular regression" width="340" height="117">
  </picture>
</p>

<p align="center">
  <a href="https://circularstats.org/unwrap/"><img alt="Docs" src="https://img.shields.io/badge/docs-circularstats.org-087f7c?style=flat-square"></a>
  <a href="https://github.com/jgraving/unwrap/actions/workflows/tests.yml"><img alt="Tests" src="https://img.shields.io/github/actions/workflow/status/jgraving/unwrap/tests.yml?branch=main&amp;label=tests&amp;style=flat-square"></a>
  <a href="https://github.com/jgraving/unwrap/blob/main/LICENSE.md"><img alt="License: Apache 2.0" src="https://img.shields.io/badge/license-Apache%202.0-blue?style=flat-square"></a>
</p>

`unwrap` is a Python package and an R package for Bayesian regression of
circular data, such as animal headings. It fits von Mises GLMs, multilevel
GLMs and mixtures in which predictors can change both the mean direction
and how concentrated directions are around it. Models are written in
**Bambi** or **PyMC** in Python, and in **brms** with CmdStan in R.

**Documentation: <https://circularstats.org/unwrap/>**

## Install

Python 3.12 or newer, from PyPI (the import name is `unwrap`):

```bash
pip install unwrap-circular
```

R, from GitHub (needs [brms](https://paulbuerkner.com/brms/) and CmdStan
through [cmdstanr](https://mc-stan.org/cmdstanr/)):

```r
remotes::install_github("jgraving/unwrap")
```

The [Python setup](https://circularstats.org/unwrap/getting-started/) and
[R setup](https://circularstats.org/unwrap/getting-started-r/) guides cover
environments, CmdStan and running the example notebooks.

## Where to go next

- [Choose a model](https://circularstats.org/unwrap/choose-a-model/) for your data and question.
- Worked [examples](https://circularstats.org/unwrap/examples/) in Python and R, starting with circular regression on simulated data.
- API reference for [Python](https://circularstats.org/unwrap/api/), [R](https://circularstats.org/unwrap/api-r/) and [MATLAB](https://circularstats.org/unwrap/api-matlab/).
- [Development](https://circularstats.org/unwrap/development/): tests, docs builds and reproducing the paper's figures.

## Citation

> Graving, J. M., Sayin, S., Costelloe, B. R., Goldshtein, A., and Foster, J. J.
> *Unwrapping Circular Statistics with Bayesian Multilevel Models.*

Citation metadata for the software are in [`CITATION.cff`](CITATION.cff)
(GitHub's "Cite this repository" button reads it). Releases from v1.0.0
on are archived on Zenodo, each with its own DOI.

## License

[Apache License 2.0](https://github.com/jgraving/unwrap/blob/main/LICENSE.md).
