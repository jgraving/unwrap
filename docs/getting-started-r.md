# R setup

## Install the package

To use `unwrap` in your own analysis, install the R package from GitHub (it is not on CRAN) and CmdStan once:

```r
install.packages("remotes")
remotes::install_github("jgraving/unwrap")

install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev",
                                       getOption("repos")))
cmdstanr::install_cmdstan()

library(unwrap)  # also attaches brms
```

On Windows, install [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
first. The [R reference](api-r.md) documents every function.

## The pinned environment for the examples

There are two ways to run the R examples, and both share the same
one-time environment:

- **RStudio + Quarto (recommended)**: open the `.qmd` file and press
  *Run All*. It runs with plain R and needs no Jupyter.
- **Jupyter**: the same example as an `.ipynb` with the **R** kernel.

The environment is pinned in `renv.lock`: it records the exact version
of every package this project uses, and the short R script in step 3
installs precisely those versions into a project-local library,
separate from your system packages. Re-running it is a fast no-op once
everything is in place. Use R **4.5.3**, the version recorded in
`renv.lock`.

On Linux, WSL or an Apple silicon Mac you can instead skip steps 2 to 4
and get R, the packages, CmdStan, Python and Quarto from one
[Nix shell](#alternative-a-nix-shell).

## Install and open the tutorial

### 1. Get the repository

```bash
git clone https://github.com/jgraving/unwrap.git
cd unwrap
```

Every step below runs from this directory.

### 2. System packages (the only OS-specific step)

A few pinned packages link against native libraries, and on some
operating systems a few are built from source. Install those
prerequisites first. The C++ toolchain is also used to build CmdStan
in step 4.

**Linux (tested on Ubuntu 24.04):**

```bash
sudo apt-get update
sudo apt-get install -y build-essential gfortran \
  libgdal-dev libproj-dev libgeos-dev libudunits2-dev \
  libfreetype-dev libfontconfig1-dev libpng-dev libicu-dev \
  libuv1-dev libzmq3-dev
```

**macOS:** install [R 4.5.3](https://cran.r-project.org/bin/macosx/big-sur-arm64/base/R-4.5.3-arm64.pkg)
(Apple silicon, and the [Intel build](https://cran.r-project.org/bin/macosx/big-sur-x86_64/base/R-4.5.3-x86_64.pkg)
follows the same steps), then:

```bash
xcode-select --install
brew install gdal proj geos udunits freetype icu4c fontconfig \
  libpng libuv
```

**Windows:** install [R 4.5.3](https://cran.r-project.org/bin/windows/base/old/4.5.3/)
and [Rtools 4.5](https://cran.r-project.org/bin/windows/Rtools/). On
Windows the pinned CRAN packages install as prebuilt binaries. Rtools
serves the CmdStan build in step 4 and any source-build fallback.

### 3. The pinned R packages

In any R session (RStudio's console or `R` in a terminal), from the
repository root:

```r
# Stan's r-universe supplies cmdstanr and loo.
ru <- "https://stan-dev.r-universe.dev"
# The dated CRAN snapshot serves prebuilt binaries on Linux and Windows:
cran <- "https://packagemanager.posit.co/cran/2026-11-03"
repos <- c(CRAN = cran, setNames(ru, ru))

install.packages("renv", repos = repos)
renv::activate()      # record the project library in a local .Rprofile
renv::load()
renv::restore(repos = repos)
```

The final line restores the pinned packages into a project-local `renv/`
library. The lockfile installs `posterior` 1.7.1 and `bayesplot`
1.16.0.9000 from their recorded GitHub commits, so those versions remain
available when Stan’s r-universe publishes a new build. CRAN packages usually
arrive as prebuilt binaries on Linux and Windows. Some packages build from source, so a first install
can take 20–60 minutes. Re-running the script is fast.

`renv::activate()` writes a machine-local `.Rprofile` (gitignored), so
any R session started in the repository (RStudio, scripts, or the
Jupyter R kernel) uses that project library.

### 4. CmdStan

```r
cmdstanr::install_cmdstan(version = "2.40.0")
```

Fetches the Stan compiler into your home folder (~50 MB) and builds it
with the C++ toolchain from step 2.

### Optional: stanli instead of CmdStan

[stanli](https://github.com/seantalts/stanli) runs Stan models without
compiling them to C++ first. The
[circular regression](notebooks_r/circular_regression.ipynb) and
[dung beetle](notebooks_r/beetle_light_pollution.ipynb) examples can use
it in place of CmdStan. We fitted three of their models with both on one
computer, and the results agreed within the random error of the sampling:

| Model | CmdStan | stanli |
| --- | --- | --- |
| Circular regression, constant concentration | 12 s | 0.6 s |
| Circular regression, two groups | 17 s | 6 s |
| Dung beetles, pooled light-on only | 27 s | 9 s |

These are median times of a whole `brm()` call over three seeds, with
stanli 0.46.0 and CmdStan 2.40.0. For the short models, most of the saved
time is the compilation. stanli is new, so CmdStan stays the default, and all
outputs on this website come from CmdStan.

stanli needs `brms` 2.24 or newer, and `renv.lock` pins 2.23.0. Install both
in a library of their own, so that the pinned packages stay as they are:

```r
stanli_library <- path.expand("~/R/unwrap-stanli")
dir.create(stanli_library, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(MAKEFLAGS = "-j8")  # compile on 8 cores
install.packages(c("stanli", "brms"), lib = stanli_library,
                 repos = c("https://seantalts.r-universe.dev",
                           "https://cloud.r-project.org"))
```

If there is no prebuilt package for your system, as on Linux with R 4.5,
R builds stanli from source with the C++ toolchain from step 2. This took
about 4 minutes with 8 parallel jobs, and 25 minutes without the `MAKEFLAGS`
line. You can ignore the warnings that the compiler prints. Do not also set `Ncpus` in
`install.packages()`, because R then ignores `MAKEFLAGS`.

Then run these lines in a new R
session, before the first cell of the example:

```r
.libPaths(c("~/R/unwrap-stanli", .libPaths()))
Sys.setenv(UNWRAP_R_BACKEND = "stanli")
```

Leave the [cache of saved fits](#skip-the-refit-with-the-saved-fits) off,
because a stanli fit would be saved under the same name as the CmdStan fit.
In your own analysis, use `backend = "stanli"` in the call to `brm()`.
With either one, check R-hat, the effective sample size and the divergences
of every fit.

### 5. The Jupyter R kernel (only if you use Jupyter)

```r
IRkernel::installspec()
```

Skip this if you only use RStudio/Quarto. Registers the **R** kernel
so `jupyter lab`, VS Code, or Positron can run the `.ipynb` examples.

### Open the tutorial

- **RStudio/Quarto:** open `notebooks_r/circular_regression/circular_regression.qmd` and
  run all cells.
- **Jupyter:** from the repository root run `jupyter lab`, open
  `notebooks_r/circular_regression/circular_regression.ipynb`, select the **R** kernel,
  and run the cells in order.

The first code cell checks the environment and stops, with a pointer
back to this page, if the one-time setup has not been run, so a failed
setup fails fast instead of slowly at the first fit.

The tutorial creates its own data, so no download is needed. It fits
a circular generalized linear model (GLM) with `brms`' formula
interface and the repository's custom von Mises family
(`unwrap_von_mises` from the `unwrap` package). The family estimates the
mean direction directly in radians, with no transformation, because the von
Mises likelihood gives the same value for directions a full turn apart. It
keeps the concentration positive with a softplus link,
$\kappa=\log(1+\exp(\eta))$. Both the direction and the concentration
depend on a predictor.
The [visual regression guide](regression-basics.md) shows what GLMs and
multilevel GLMs for repeated observations of animals or groups estimate,
and the [R reference](api-r.md#model-formulas-with-brms) shows how to write them with brms.

On a machine that is already set up, a fresh clone plus step 3
re-checks the pinned versions. Steps 4 and 5 run once per machine.

## Alternative: a Nix shell

The repository also carries an optional [Nix](https://nixos.org)
environment, [`nix/default.nix`](https://github.com/jgraving/unwrap/blob/main/nix/default.nix), that provides the operating-system
libraries, R with every package in `renv.lock`, a prebuilt CmdStan,
Python 3.12 with `uv`, Quarto and pandoc in one step, with nothing
installed system-wide. It is generated by
[rix](https://docs.ropensci.org/rix/) from `renv.lock`
([`nix/gen-env.R`](https://github.com/jgraving/unwrap/blob/main/nix/gen-env.R)) and pins everything to one dated
[rstats-on-nix](https://github.com/rstats-on-nix/nixpkgs) snapshot
(2026-11-16), so the same versions come back on every machine. It works
on Linux, WSL2 and Apple silicon Macs. It does not replace the steps
above, which remain the tested route on every OS, including Windows and
Intel Macs.

The snapshot is the closest one to the `renv.lock` set, but it is not
identical: it has R 4.6.2 instead of 4.5.3, CRAN `posterior` 1.7.0,
`loo` 2.10.1 and `bayesplot` 1.16.0 instead of the GitHub and
r-universe builds in `renv.lock`, `arrow` 24.0.0 (matched to the
snapshot's Arrow C++ library), and a few patch releases (ggplot2
4.0.4, StanHeaders 2.39.1.1). `brms` 2.23.0, `rstan` 2.32.7,
`cmdstanr` 0.9.0 and CmdStan 2.40.0 are the same.

1. Install Nix once, for example with the
   [Determinate Systems installer](https://github.com/DeterminateSystems/nix-installer)
   or the [official installer](https://nixos.org/download/).
2. Add the rstats-on-nix binary cache, so R packages download
   prebuilt instead of compiling. As root, add to `/etc/nix/nix.conf`
   (or `/etc/nix/nix.custom.conf` with the Determinate installer) and
   restart the Nix daemon:

    ```
    extra-substituters = https://rstats-on-nix.cachix.org
    extra-trusted-public-keys = rstats-on-nix.cachix.org-1:vdiiVgocg6WeJrODIqdprZRUrhi1JzhBnXv7aWI6+F0=
    ```

    or, with [cachix](https://www.cachix.org) installed, run
    `cachix use rstats-on-nix`.

3. From the repository root, enter the shell (the first run downloads
   about 1.5 GB, later runs start in seconds):

    ```bash
    nix-shell nix/default.nix
    ```

Inside the shell:

- R and `Rscript` already have the packages, and `cmdstanr` finds
  CmdStan through `CMDSTAN`, so skip `renv::restore()` and
  `install_cmdstan()`. The shell sets `RENV_ACTIVATE_PROJECT=FALSE`,
  so a `.Rprofile` left by `renv::activate()` does not switch R back to
  the renv library.
- `quarto render notebooks_r/circular_regression/circular_regression.qmd` runs a Quarto
  example, or open the folder in an editor started from the shell
  (for example `code .` or `positron .`).
- For Python, make the usual uv environment on the Nix Python:
  `uv venv --python 3.12`, then `uv pip install -e ".[notebook]"`.
  Python packages stay pinned by `pyproject.toml`, not
  by Nix.
- For the Jupyter R kernel, run `IRkernel::installspec()` once from
  R inside the shell, and start `jupyter lab` from the shell too.

If `nix-shell` on macOS stops with "Detected Bash version that isn't
supported by Nixpkgs (3.2...)", your Nix has no `nixpkgs` entry on its
search path, so `nix-shell` fell back to the macOS bash. Point it at the
pinned snapshot and try again:

```bash
export NIX_PATH=nixpkgs=https://github.com/rstats-on-nix/nixpkgs/archive/2026-11-16.tar.gz
nix-shell nix/default.nix
```

To leave the shell, type `exit`. Maintainers: see
[Maintaining the Nix environment](development.md#maintaining-the-nix-environment).

## Prepare your angles

The models take angles in **radians** (the example data's angle
columns already are). If you work in degrees, convert with
`degrees * pi / 180` and keep one reference direction and one
clockwise or counterclockwise convention throughout the analysis.

Remember that the angles wrap: the average of 179° and −179° is near
180°, not 0°. The tutorial shows the circular summaries and plots
that handle this. The [link guide](links.md) explains the
mathematical conventions.

## Run a biological example

The [example guide](examples.md) organizes the notebooks into the
circular regression tutorial (simulated toy data, not a biological
study), five biological studies, and two method examples (periodic
predictors, and the von Mises navigation policy). After the
tutorial, try the [dung beetles](notebooks_r/beetle_light_pollution.ipynb), the
[marching locusts](notebooks_r/locust_marching.ipynb), or the [zebras](notebooks_r/zebra_group_escape.ipynb),
in RStudio or Jupyter.

The animal-behavior notebooks download their observations from the
[unwrap-data](https://github.com/jgraving/unwrap-data) repository the first time they run (this needs
Git) into a folder inside your copy of the unwrap repository, and reuse that
copy after that. Set `UNWRAP_DATA_ROOT` to an existing copy to reuse it.

The [marching locust notebook](notebooks_r/locust_marching.ipynb) downloads roughly 950 MB of tracking parts and
fits five hierarchical candidate models to every
heading. Allow substantial time and memory. The notebooks follow a
shorter draw budget when `UNWRAP_R_QUICK=1` is set. Unset, they run
the full budgets. Review R-hat, bulk ESS, the divergence report, and
the predictive checks before interpreting results.

The docs display saved outputs. The [development guide](development.md#notebook-execution-local-only)
gives the commands to rerun a notebook locally.

## Skip the refit with the saved fits

The fit cells are seeded, and the fits they produce are published in
the [unwrap-fits](https://github.com/jgraving/unwrap-fits) repository (one RDS
file per model and draw budget). Clone only the snapshots you need,
for example the locust ones:

    git clone --depth 1 --filter=blob:none --sparse \
        https://github.com/jgraving/unwrap-fits.git <fits-root>
    git -C <fits-root> sparse-checkout set --no-cone 'fit_cache/locust_*'

(leave out the `sparse-checkout` line to get all of them, about
2.2 GB). Then start RStudio or Jupyter with

    UNWRAP_R_FIT_CACHE=1
    UNWRAP_R_FIT_CACHE_DIR=<fits-root>/fit_cache

A snapshot is reused only when its
model name, seed, draw budget, and warmup all match the fit cell,
and the number of population-level effects is unchanged. Otherwise the cell says the
cache entry is stale and refits as usual. Leave the cache unset for
`UNWRAP_R_QUICK` runs: a quick-budget fit saves under the same name
and would replace the full-budget snapshot. The stored notebook
outputs always come from runs with the cache off, when the helpers do
nothing, so the committed runs exercise the full sampling path.
