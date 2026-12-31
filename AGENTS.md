# Agent instructions

Rules for AI agents and contributors working in this repository.

Start with the repository map below. It tells you which file to open for
a given question, so you do not have to read the tree. The rules after it
are hard requirements.

## What unwrap is

`unwrap` is a small Python package and a small R package, plus a set of
worked analyses, for Bayesian circular regression (von Mises GLMs,
multilevel GLMs, and von Mises mixtures) of animal headings. Neither
package wraps the modeling API. In Python, models are written in **Bambi**
(formulas) or **PyMC** (explicit). In R, they are written in **brms** on
**CmdStan** with the package's `unwrap_von_mises` custom family. Both
packages supply the softplus concentration link, the identity mean link, a
wrap function for reporting, circular priors, circular summaries, and
inference helpers. Most of the repository by volume is the example
notebooks, their helper scripts, and publication figures.

Human-facing docs: <https://circularstats.org/unwrap/> (built from
`docs/`). Agent-facing docs index: <https://circularstats.org/unwrap/llms.txt>,
full text in one file: <https://circularstats.org/unwrap/llms-full.txt>.

## Repository map

| Path | What it holds |
| --- | --- |
| `unwrap/link/` | Inverse links. `numpy.py` and `pymc.py` are parallel NumPy and PyTensor implementations, and `bambi.py` combines them into `LINKS` for `bmb.Model(link=...)`. The registry names and aliases are in the `unwrap/link/__init__.py` docstring. |
| `unwrap/prior.py` | Bambi prior: `CircularUniformPrior()` (von Mises with machine-epsilon concentration). |
| `unwrap/distributions.py` | PyMC helpers: `CircularUniform`, `VonMisesMixture`, `VonMisesUniformMixture`, `MarginalVonMises`. |
| `unwrap/families.py` | Bambi families: `VonMisesUniform` (vMU), with formulas for the mean direction, `kappa` and the mixture weight `w` of the von Mises component, `VonMisesMixture` (two directions), with formulas for `mu1`, `mu2`, `kappa1`, `kappa2` and `w`, and `MarginalVonMises` (one row per group of headings, with its mean direction integrated out), with formulas for `mu`, `kappa` and `kappa_mu`. |
| `unwrap/mixture.py` | Mixture densities, `sort_components` and, for a `VonMisesMixture` fit, `sort_vonmises_mixture` (label switching), the density and alignment at the directions that hypotheses predict (`compare_directions`) and, for the vMU, the posterior component probability of each heading (`directed_probability`, `summarize_directed`). |
| `unwrap/segmentation.py` | Runs of consecutive steps that a model supports: `find_segments` for a table, `first_segment` and `summarize_first_segment` for posterior draws, `smooth_scores` along a trajectory. |
| `unwrap/hmm.py` | Experimental, needs JAX: a hidden Markov model whose steps keep the directed or undirected component of the previous step (`log_likelihood` for a NumPyro model, `predict_directed`, `smooth_directed`, `simulate_switching`, with the order of the steps from `pack_sequences`). It has no R version. The bat check `notebooks/bat_homing/checks/hmm/` uses it. |
| `unwrap/targets.py` | Direction and distance to a point (`direction_to_point`) or to an area with an edge such as a lake (`direction_field`, with four definitions, and `direction_to_area`). |
| `unwrap/circular.py` | Angles: wrapping (`wrap_pi`, `wrap_0_2pi`), `circ_dist`, circular mean, mean resultant length, and `resultant_vectors`, one row per group of angles with its count and resultant vector (the table for `MarginalVonMises`). |
| `unwrap/vonmises.py` | The von Mises distribution: densities, `sector_probability`, kernel density, `log_i0`, and concentration to mean resultant length and back (`resultant_length_from_concentration`, `concentration_from_resultant_length`). |
| `unwrap/intervals.py` | HDIs of numbers and angles (computed by ArviZ) and `circular_band` along a predictor. |
| `unwrap/diagnostics.py` | `check_convergence`, the convergence check of every fit (R-hat, ESS and divergences, angles on the circle). `circular_summary`, an `az.summary` with circular mean, SD, HDI, MCSE and circular R-hat/ESS (`circular_rhat`, `circular_ess`) for angular parameters. |
| `unwrap/posterior.py` | Posterior draws as arrays (`stack_draws`, `stack_posterior_1d`). `graph_response_params` / `graph_log_likelihood` wrap Bambi's response parameters and log-likelihood, and `graph_free_rvs` prepares a fit for direct graph evaluation (see "Known pitfalls"). |
| `unwrap/cells.py` | `label_cells`: labels (treatment, individual, bin) into cells of rows, for every `by=` argument. |
| `unwrap/predictive.py` | `predictive_check`: a summary of the observed headings against headings simulated from the model, per cell (condition, individual, bin). `group=` compares the mean directions of the groups instead (the variation between individuals). `simulate_headings` and `quantile_bins`. |
| `unwrap/population.py` | `SimulatedGroups`: headings, densities and mean resultant lengths of groups simulated from the population of any fitted Bambi model with `mu` and `kappa` (and a mixture's `w`). |
| `unwrap/mediation.py` | `split_effect`: a treatment's effect split into a direct part and one per mediator (causal Shapley values), for any model whose response can be predicted for a table of predictors. |
| `unwrap/bootstrap.py` | Bootstraps of one sample (`bootstrap_statistic`, `bootstrap_mean`, `bootstrap_mean_vector`) and of groups and the headings within them (`hierarchical_bootstrap`, `resample_groups`), and of histograms and kernel densities of either (`bootstrap_histogram`, `bootstrap_kde`). |
| `unwrap/loo.py` | Model comparison: `loo_pointwise`, `elpd_diff_from_pointwise`, `pareto_k_report`, `elpd_by_group`, `compare_elpd` (any models, overall or within treatments or individuals), and leave-one-individual-out: `loo_group_marginal` (PSIS with each group's direction and concentration offsets integrated out, with k̂ and the groups above 0.7), `group_marginal_log_likelihood`, `psis_group_loo` (the PSIS step for a table of log-likelihoods per draw and group). The R versions (with `compare_group_loo` for the comparison) are in `R/loo.R`. General group effects (`GroupEffect`: mixture weights, slopes, correlated effects) go to `unwrap/integrals/`, which has no R version. |
| `unwrap/integrals/` | The integrals computed by `unwrap.loo.group_marginal_log_likelihood`. One von Mises component: `vonmises.py` (the headings by group, the chunks of draws, the fixed grid) and `adaptive/` (the integrand, its modes and the rules around them), with the JAX version in `adaptive/jax.py` and a Normal direction offset in `direction.py`. General group effects (`effects=...`): `effects.py` (`GroupEffect`), `general.py` (the public arguments as one list of effects), `likelihood.py` (the group's log integrand), `rules.py` (mode search, nested sinh/Gauss–Hermite rule, quasi-Monte Carlo importance sampling), `engine.py` (rule choice and batching), `backend.py` (one implementation for JAX and NumPy). |
| `unwrap/simulate.py` | `generate_circular_regression_data` for synthetic von Mises regressions. |
| `unwrap/datasets.py` | Loaders for the study data, fetched from the separate `jgraving/unwrap-data` repository into `~/.cache/unwrap-data` on first use (`load_beetle_light_pollution`, `load_zebra_group_escape`, `load_bat_homing_tracks`, `load_locust_decision`, `load_locust_marching`, ...). |
| `unwrap/autocorrelation.py` | Dependence between successive steps: `Steps` (which steps follow each other), residual, heading and turning-angle correlation with their nulls, `design_effect`. |
| `unwrap/trajectory.py` | Trajectories resampled into steps of equal length: `rediscretize_trajectories` for a table, `rediscretize_latlon` for GPS positions in degrees, `rediscretize_trajectory` for one (`return_index=True` ties steps to their frames). |
| `unwrap/neighbors.py` | `neighbor_measures`: direction, alignment, distance and speed of the nearest neighbors of an individual in a moving group, for any time windows. |
| `unwrap/plots/export.py` | What the scripts that write the paper figures share: PDFs without dates or random IDs (`save_pdf`, `stabilize_pdf`), font checks, and original JPEGs put back into a PDF (`restore_jpeg_images`). |
| `unwrap/plots/__init__.py`, `unwrap/colab.py` | Figure helpers for the notebooks (style, saving, `Page` for a figure laid out in points, `plot_wrapped_band` / `wrap_into` for directions on linear axes, `ring_axes`, `ring_density`, `ring_points` and `ring_interval` for ring plots, `plot_interval` for an estimate with its interval) and the Colab bootstrap. |
| `notebooks/` | Python example notebooks (source of truth). Every example has its own folder with the notebook and a package of its scripts (`data.py`, `models.py`, `fit.py`, `posthoc.py`, `plots.py`, and `figures.py` for its paper figures, with `FIGURE.md`): `circular_regression/`, `beetle_light_pollution/`, `locust_marching/`, `zebra_group_escape/`, `bat_homing/`, `locust_decision/`, `periwinkle_rotation/`, `correlated_steps/`, `bear_activity/`, `normative_mechanistic/` and `classical_tests/` (the common circular tests with simulated headings, whose `headings.csv` the R and MATLAB versions read too). Its `assets/` folder holds the pictures, drawings and saved numbers that its figures read. Docs page URLs stay flat. Extra fits and sensitivity checks go in the study's `checks/` folder, one script per question (`link.py`, `direction_prior.py`), with small result tables in `checks/results/` and the fits in unwrap-fits. They are Python only. List each one in `website/hooks/checks.yml`. `notebooks/README.md` lists every notebook, its data, and what its validated run covers. |
| `paper_figures/` | Scripts for paper figures that belong to no notebook: `graphical_abstract/` (the workflow figure), `sandhopper/` (a reanalysis with its models and figure), `kappa_reference.py`, `example_figures.py` (von Mises against Normal densities, link functions). A figure of one example goes in that example's folder instead. See `paper_figures/README.md`. |
| `simulations/` | The simulation studies of the paper: headings simulated with known parameters, to check what the models recover. `fit.py` runs the simulation recovery check and `figures.py` draws its figure, `scenarios.py`, `scenario_summary.py` and `scenario_figures.py` do the same for six studies of harder conditions (individual directions, few individuals, mixtures, correlated steps, the locust order-density design), and `locust_steps.py` compares the steps of simulated and real locusts. Results and figures are in `assets/simulations/`. See `simulations/README.md`. |
| `notebooks_r/` | An R version of every notebook (`.ipynb` is the source of truth) with its scripts beside it: `data.R` (the table a model is fitted to), `models.R` (formulas, priors, Stan code, saved fits), `posthoc.R` (calculations on a fit) and `plots.R` in the example's folder, such as `notebooks_r/beetle_light_pollution/`. `notebooks_r/paper_style.R` is the figure style that several examples share. The `.qmd` files are **generated** by `tools/ipynb_to_qmd.py`, so never edit them by hand. |
| `R/`, `DESCRIPTION`, `NAMESPACE`, `man/`, `tests/testthat/`, `inst/examples/` | The R package (`remotes::install_github("jgraving/unwrap")`). `R/` holds only package code, one file per topic with the names of the Python modules: `families.R` (the `unwrap_von_mises` and `marginal_von_mises` brms families and their Stan functions), `circular.R`, `vonmises.R`, `link.R`, `intervals.R`, `prior.R`, `diagnostics.R` (`diagnose_fit`), `loo.R`, `trajectory.R`, `segmentation.R`, `targets.R`, `cache.R`, `plots.R` and `datasets.R`, and `base_plots.R` (circular plots in base R). The notebooks `source()` all files in `R/`. Docs are roxygen comments in `R/`, so run `roxygen2::roxygenise()` after changing them and commit `man/` and `NAMESPACE`. `.Rbuildignore` keeps everything else out of the package build. `inst/examples/brms_example.R` is a standalone fit. |
| `docs/` | MkDocs Material site, with navigation in `mkdocs.yml`. `docs/stylesheets/expressive.css` is the visual design, `docs/javascripts/motion.js` and `docs/javascripts/lab/circle-lab.js` are the motion and the interactive figures, `docs/javascripts/figure-zoom.js` is the full-screen zoom and pan viewer for notebook figures, and `docs/sections/` holds the overview page of each top-bar section. `docs/math/` is the mathematical guide. `docs/reference/python/` holds one short page per public module, filled from the docstrings by mkdocstrings (`website/docstrings.py` turns their reStructuredText into Markdown), and `website/hooks/api_reference.py` makes the R pages from `man/` and the lists of functions in `docs/api.md` and `docs/api-r.md`. `docs/notebooks*/` are gitignored copies made by `website/sync_notebooks.py`. Diagram SVGs under `docs/assets/` are drawn by `website/diagrams/draw_*.py`, including the logo wordmark (`website/diagrams/draw_logo_wordmark.py`). |
| `website/` | Everything the docs site needs besides `docs/` and `mkdocs.yml`: `requirements.txt` (docs dependencies), `sync_notebooks.py`, `make_font.py` (makes the small font file of the pages from the full one), `overrides/` (the Material footer and repository link partials), `site_root/` (the root redirect pages) and `hooks/`, the MkDocs hooks for notebook pages (`notebook_figures.py` writes each figure to a file that loads on scroll, shows it at its print size, capped at the column width, and marks it for the zoom viewer), `notebook_css.py` (one stylesheet shared by all notebook pages), `math_pages.py` (draws the equations with MathJax during the build, through `website/math/render.js`, so no page loads MathJax), `notebook_tables.py` (removes the backslash of `\|` from the code in a table), `nav_icons.py` (the icon beside every sidebar entry, set per page there), `site_visuals.py` (the HTML getting-started map, example cards, section overview tiles, hashed stylesheet and script links), `phone_diagrams.py` (on narrow screens, stacks the panels of the wide foundations figures; the layouts are in `website/diagrams/phone_layouts.py`), `llmstxt_math.py`, which keeps LaTeX readable in `llms.txt` / `llms-full.txt`, `diagrams/`, the scripts that draw the docs diagrams, social cards, logo and MCMC tile (run by hand, output committed; see `website/diagrams/README.md`), `check_images.py`, which fails the build when a page or stylesheet shows an image that is not in the site, `outside_requests.py`, which fails the build when a page loads anything from another site (readers' privacy; the star counter of the theme is off for the same reason, in `overrides/partials/source.html`) and points the theme's ResizeObserver replacement for old browsers to our copy, `docs/javascripts/resize-observer.js`, `social_cards.py`, which adds the link preview (Open Graph and Twitter card) tags from `docs/assets/social/cards.json`, drawn with its images by `website/diagrams/draw_social_cards.py`, `helper_source.py`, which makes the name of every function of ours in a notebook code cell (from `unwrap/`, `R/`, `notebooks/<study>/*.py` or a sourced `notebooks_r/**/*.R`, and the file name of a study's Stan program) a button that opens the function's source in a popover (`docs/javascripts/helper-source.js`, `docs/stylesheets/helper-source.css`), `docs_source.py`, which does the same for function names in the code blocks and text of the Markdown pages, `notebook_opening.py`, which puts the "What we found" box (text and picture boxes in `findings.yml`, pictures cut from the paper figures by `website/diagrams/crop_findings.py`) at the top of each study page and folds the setup cells into one block, `checks.py`, which shows the extra scripts of each example (`checks.yml`) as cards at the end of its Python and R pages, `reference_index.py`, the documented functions of both packages, which `api_reference.py` lists and the pop-ups link to, `search_index.py`, which keeps the code of the notebooks out of the search box and loads its index when the box is used, `search_languages.py`, which removes the theme's unused search languages from the site, `drawings.py`, the icons and small drawings that the card hooks share, and `dataset_citations.py`, which renders `datasets.yml` (the citation, data deposit and licence of every example dataset) into `docs/datasets.md`, the home page and a "Using these data? Cite them" button, linking to the citations, under the title of each example notebook page. Edit dataset citations in `datasets.yml` only. When a refit changes a study's figure or conclusion, rerun `crop_findings.py` and check its entry in `findings.yml`. |
| `tools/` | `notebook_cells.py` (safe one-cell-at-a-time notebook editing, described in `tools/README.md`, which you should read before editing any notebook), `ipynb_to_qmd.py`, `reproduce_paper.py` (every paper figure from the pinned fits) and two scripts that write zebra files of unwrap-data: the map data (`prepare_zebra_map_data.py`) and the before/after labels (`label_zebra_approach.py`). The locust figure-asset scripts are `notebooks/locust_marching/figure_*.py`. |
| `skills/unwrap-circular-analysis/` | Agent Skill for analysing a user's own circular data with unwrap (Python or R). |
| `Matlab/` | MATLAB code, which needs no toolbox and also runs in GNU Octave, except for `UnwrapStan.m` (MatlabStan). `AnalyzeYourData.m` is the starter script for a table of headings, `PeriwinkleRegression.m`, `BeetleLightPollution.m`, `BearActivity.m`, `BatHoming.m` and `LocustDecision.m` fit models of five examples, and `MatlabOnly.m` and `CircularDatasetStructures.m` build models with `makeModel`. The functions are in `unwrap_functions/`, with our own sampler (`sampleNUTS.m`). `tests/runTests.m` runs in Octave in CI (`.github/workflows/octave.yml`). |
| `assets/` | Rendered publication figures and their provenance, in one folder per example with the example's name (`assets/bat_homing/`), and pictures of its notebook figures for pull requests in `notebook_panels/` there. Figures that belong to no notebook are in `assets/paper_figures/`, the figure of the MATLAB starter script is in `assets/matlab/`, and the results and figures of the simulations in `assets/simulations/`. |
| `THIRD_PARTY_NOTICES.md`, `docs/licenses.md` | Files by others in the repository, and fonts, scripts, icons and photographs by others on the website (texts in `docs/assets/licenses/`). Add an entry when you add such a file. |
| `tests/` | pytest suite. `test_notebooks.py` runs notebooks end to end (local opt-in only). |

## Commands

```bash
# Python environment and unit tests (fast, and what CI runs)
uv venv --python 3.12
uv pip install -e ".[test]"
uv run --no-project python -m pytest -q

# One notebook end to end (slow and local only, never in CI)
uv pip install -e ".[notebook]"
UNWRAP_TEST_NOTEBOOKS=1 UNWRAP_NOTEBOOKS=circular_regression \
    uv run --no-project python -m pytest tests/test_notebooks.py -v

# Docs (strict build is what CI checks)
uv venv .venv-docs --python 3.12
uv pip install --python .venv-docs -r website/requirements.txt
npm ci --prefix website/math  # MathJax, needs Node.js
uv run --no-project --python .venv-docs python website/sync_notebooks.py
uv run --no-project --python .venv-docs mkdocs build --strict

# After any R notebook change
python tools/ipynb_to_qmd.py

# R package: regenerate docs, run its tests, and check the build
Rscript -e 'roxygen2::roxygenise()'
Rscript -e 'devtools::test()'
R CMD build . && R CMD check --no-manual unwrap_*.tar.gz
```

Python 3.12 or newer. Python dependencies and extras are in `pyproject.toml`.
R versions are pinned in `renv.lock` (see
`docs/development.md` and `docs/getting-started-r.md`). `nix/default.nix` is
an optional Nix shell (R, packages, CmdStan, Python, uv, Quarto)
generated by rix from `renv.lock` with `nix/gen-env.R`, so never edit it
by hand.

## Conventions

- Angles are in **radians** in every model and helper. The mean direction
  uses the `identity` link (the von Mises likelihood is periodic in `mu`, so
  no wrapping link is needed). Wrap reported mean-direction draws,
  predictions and contrasts to `[-pi, pi)` with `circular_modulo`.
  Concentration uses the `softplus` inverse link by default, so its
  coefficients are on the pre-softplus scale. The zebra models use a log
  link instead. Mixture weights use the logit link.
- Summarise angular parameters and draws on the circle (`circular_mean`,
  `circular_summary(..., circ_var_names=[...])`, `Rhat_unwrap` in R),
  never with a linear mean or a linear R-hat on raw angles.
- In the package, `group` is the sampling unit (an individual, a recording),
  `condition` or `by` is what is compared, and `trajectory` is a path. Do not
  use a word of one study ("track", "beetle", "light") in the name, argument
  or default of a package function. Pass a study's own column names in.
- The R functions have the names of their Python versions. Name code after
  what it does, and use `group` for the sampling unit in
  the examples' code too: leave-one-group-out is `group_loo` (never `loio`,
  except in the paths of files that are already pinned). Text about a study
  says what its groups are, as in "leave one individual out".
- Start a name with an underscore only when it is internal and that matters, as
  for a private helper of a public package module. Nothing outside its file may
  use it. Functions of the examples have plain names.
- Every model component and parameter has one standard name for definitions,
  tables, figure labels and docstrings: "mixture weight" (of a named
  component), "von Mises component", "uniform component", "posterior component
  probability" (of one heading, also called the responsibility),
  "within-individual concentration", "between-individual concentration" and
  "individual-level effect" (not "random effect"). Prose can use natural
  alternatives when it is clear what they refer to. The table is in
  `notebooks/PRESENTATION.md`, "Names of model components".
- A comment or docstring says what the code does or what a value is. Do not
  write "the table behind the figure" or "the code behind X": name the function,
  module, example or file you refer to.
- Give a submodule a one-word name without underscores. If one word is not
  enough, nest it: `decomposition/jax.py`, not `decomposition_jax.py`.
  Existing two-word modules of the examples (`hypothesis_tests.py`) can stay.
- Code that runs before the fit goes in `data` (preparing the table) or
  `models` (formulas, priors, initial values). `posthoc` holds only
  calculations on a fitted model.
- In the examples, call the animals `individuals`, not by their species, in
  the names of variables, functions and arguments. Keep a species name where it
  tells studies apart (`load_zebra_group_escape`, the `zebra_` prefix of the R
  functions, which share one namespace) or where a saved fit, data column or
  file depends on it.
- Every public function has a complete docstring in numpydoc format (a roxygen
  comment in R): what it computes, every argument with its unit, what it
  returns, and an example with its output. These are the pages of the
  reference, so do not describe a function a second time in `docs/`. A new
  public function goes into `__all__`, and a new module also into
  `docs/reference/python/`, the navigation of `mkdocs.yml` and the lists of
  `docs/api.md`. `tests/test_api_reference.py` checks this and runs the examples.
- Import package functions under their own names
  (`from unwrap.link.numpy import softplus`), not as `_softplus`. Use an
  alias only where two names clash, or for a standard short name (`np`, `az`).
  `tests/test_plain_names.py` checks this, and that no function of the package
  or the examples has "track" in its name.
- Notebooks are the source of truth, and their committed outputs are what
  the site renders: the docs build never executes a notebook. A notebook
  change is rerun end to end locally before merge, and the stored outputs
  come from that run.
- On the website and in the paper, do not name a folder or file of a repository
  without a link. Link it, or leave the name out. Paths that readers type or
  open in their own copy, and `docs/development.md`, are exceptions.
- Do not print the source of a function or Stan program in a notebook
  (`inspect.getsource`, `cat(readLines(...))`). Its name in the code opens
  the source on the website (`website/hooks/helper_source.py`, checked by
  `tests/test_helper_source.py`). The Markdown pages work the same way
  (`website/hooks/docs_source.py`), so their text needs no markup for it.
- `notebooks/PRESENTATION.md` holds the rules for the text, tables, figures
  and code of every example notebook, Python and R. Read it before changing
  what a notebook says or shows.
- Edit notebooks with `tools/notebook_cells.py`. Never rebuild a notebook
  from displayed tool output, which may be truncated.
- The Python and R versions of a notebook analyse the same data with the same model. Change
  both, or say in the PR why only one changed.
- Keep PRs focused (docs, numerics, reorganisation, analysis updates
  separately), and say how the change was checked.

## Known pitfalls

- **Bambi older than 0.22 returns a wrong `kappa`** from
  `predict(kind="response_params")` for the `vonmises` family: it applied
  the mean link to every response component (bambinos/bambi#1084, fixed
  in #1085). The package requires `bambi>=0.22`. Read `mu`/`kappa` and
  log-likelihoods with Bambi's `predict(kind="response_params")` and
  `compute_log_likelihood`, or their wrappers
  `unwrap.posterior.graph_response_params` and `graph_log_likelihood`.
- **Do not evaluate the PyMC graph on a stored Bambi posterior directly**
  (`pm.compute_deterministics`, `pm.compute_log_likelihood`). Bambi stores
  intercepts uncentred while the graph uses centred predictors (the
  default `center_predictors=True`), and it drops non-centred `*_offset`
  factors. `unwrap.posterior.graph_free_rvs` fixes both, and its result is
  for graph evaluation only. For the same reason, predict from a stored
  posterior with the raw (uncentred) predictors.
- ArviZ 1.x dropped `circ_var_names` from `az.summary`. Use
  `unwrap.diagnostics.circular_summary` instead.
- Wrapping a predicted direction or its interval into (−180°, 180°] and
  plotting it on a linear axis makes lines jump across the plot at the
  seam. Use `circular_band` + `plot_wrapped_band` (see "Figure style").
- `inv_softplus` is an alias of `inverse_softplus`, the mathematical
  inverse of softplus, in Python and R alike. Use it to map a positive
  value (a prior `kappa`) to the predictor scale. The former
  `reciprocal_softplus` link (`1 / softplus`, registry alias
  `inv_softplus`) was removed.
- A concentration slope is not a constant change in `kappa`. Compare
  predicted `kappa` (or mean resultant length) at predictor values.
- The study datasets are not in this repository. They come from
  `jgraving/unwrap-data` through `unwrap.datasets` (Python) or
  `ensure_data` and `UNWRAP_DATA_ROOT` (R).
- Saved model fits (`fit_cache/`) live in `jgraving/unwrap-fits` (the fits
  the notebooks pin), not in unwrap-data. Earlier, superseded and
  sensitivity fits are in the read-only `jgraving/unwrap-fits-archive`,
  which was named unwrap-fits until 2026-12-22, so unwrap-fits commits
  recorded before then are in its history. Push a new pinned snapshot to
  unwrap-fits, under the same `fit_cache/` paths, and move `FITS_REVISION`
  to that commit. `unwrap.pinned.fetch` tries unwrap-fits at
  `FITS_REVISION`, then the archive, then the repository and revision the
  pin names, and the SHA-256 decides. Do not rewrite the history of
  unwrap-data, unwrap-fits or unwrap-fits-archive: the pins depend on them.

## Model priors and sampling specifications

Adjustments to a model's priors or to its sampling configuration (draws,
warmup, target acceptance rate / adapt delta, chains, cores, initial
values, seed) must be systematically tested and justified with documentation
before they land in a notebook or a PR:

- Test the full fit at the proposed specification and check the notebook's
  own hard gates (R-hat, effective sample size, divergences) on identifiable
  quantities. An untested specification change does not go in.
- In a mixture with exchangeable components, name every sorted quantity
  `*_sorted` and every label-dependent one `*_unsorted`, and check only the
  sorted ones for convergence (`locust_decision/models.py`,
  `gated_parameters`; `tests/test_locust_mixture_sorted.py` enforces it).
- Isolate changes: do not mix a prior change with a sampling-configuration
  change in one untested step. Change one thing, test it, then layer the
  next.
- Document the evidence for every change that lands: the specification
  tested, the seed, the observed R-hat / ESS / divergence numbers, and the
  verdict. Put it in the PR description, and where a value is load-bearing,
  a short factual note next to the constant in the affected notebook cell.
- Do not raise or drop sampling settings (acceptance target, draw budget)
  as a first response to a failing gate, and do not relax them by default.
  Change them only with the failing/passing numbers quoted and a stated
  reason.
- If a gate fails, stop and report the numbers (parameter, R-hat, ESS,
  divergences) before retrying under a different specification. One bake
  per tested change, and no silent retry loops.

## Figure style

Result figures follow the beetle figure (`notebooks/beetle_light_pollution/plots.py`).
The full guide is `skills/unwrap-circular-analysis/references/plotting.md`.
Choose the plot that reads best:

- Polar plots for distributions over direction, drawn as ring plots: zero
  at the top and clockwise unless the study defines another convention,
  density outward from a ring at radius 1 (not from the centre, which
  distorts the shape), data as dots on an outer rim. New figures use
  `ring_axes`, `ring_density`, `ring_points` and `ring_interval` from
  `unwrap.plots`.
- Ordinary axes for the rest, including effects of continuous predictors,
  `kappa`, mean resultant length and ELPD. Draw directions on a linear
  axis with `unwrap.intervals.circular_band` and
  `unwrap.plots.plot_wrapped_band` so lines and bands cross the ±180°
  seam without jumping. Do not wrap the values yourself.
- 90% HDIs: capped arcs on polar plots, error bars or bands elsewhere.
- Priors and posteriors over the parameters (`mu`, `kappa`), not as
  densities multiplied on the circle.
- 0.6 pt axes, outward ticks, no grid, no top or right spines. Colours by
  role are grey `#9e9e9e` for the reference, prior and population, amber
  `#f4a300` for treatment and likelihood, blue `#2f64ad` for posteriors and
  estimates, and dark grey `#3a3a3a` for observations.

## Figure fonts: Arial only

Every figure (PNG, PDF, SVG, HTML previews, and anything copied into the
paper repository) must be set in Arial. This is a hard requirement.
The only exception is the code window in the workflow figure
(`paper_figures/graphical_abstract/figure.py`), which uses DejaVu Sans Mono.

- Never fall back to another typeface (Liberation Sans, DejaVu Sans,
  Helvetica, Nimbus, "sans-serif", etc.), even if it is metrically similar,
  and never pass `--font-family` with anything other than Arial for a
  figure that will be committed.
- If Arial is not available in the environment, install it before
  rendering. On Debian/Ubuntu, `ttf-mscorefonts-installer` (contrib) works.
  Otherwise fetch the Microsoft core fonts `arial32.exe`
  (https://downloads.sourceforge.net/corefonts/arial32.exe), extract it with
  `cabextract`, copy the `.TTF` files to `~/.local/share/fonts/` (or pass
  them with `--font-dir`), run `fc-cache -f`, and clear matplotlib's font
  cache (`rm -rf "$(python -c 'import matplotlib; print(matplotlib.get_cachedir())')"/fontlist-*.json`)
  or register the files with `matplotlib.font_manager.fontManager.addfont`.
- Confirm matplotlib resolves Arial without fallback
  (`font_manager.findfont(FontProperties(family="Arial"), fallback_to_default=False)`)
  before rendering.
- After rendering, check the outputs: `pdffonts` on every PDF must list
  only Arial faces (e.g. `ArialMT`, `Arial-BoldMT`). For figures whose text
  is outlined to paths, the provenance JSON must record `font_family:
  "Arial"` with Arial font files. If any other font shows up, fix it and
  re-render before committing.

## Pull requests that update figures

A PR that adds or changes a figure must show the figure directly in the PR
description, as an embedded image. A link or a file in the diff is not enough.

- Embed a PNG of each new or changed figure with Markdown image syntax,
  e.g. `![Beetle figure](https://github.com/jgraving/unwrap/blob/<commit-sha>/assets/beetle_light_pollution/beetles_publication.png?raw=true)`.
  Point the URL at a commit on the PR branch (pin the SHA so the preview
  matches the commit under review) and update it when the figure is
  re-rendered.
- Do not use GitHub Actions storage for previews: no workflow artifacts and
  no uploads. Link the figure files already committed on the PR branch.
- Do not commit preview-only files, unless the figure exists only as a PDF
  or SVG. In that case commit a PNG render of it next to the original so it can be
  embedded.
- When a PR replaces an existing figure, show the new version (and, where
  it helps review, the old one beside it).
