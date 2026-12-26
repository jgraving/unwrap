# Circular models: examples and biological analyses

Start with **[circular regression](circular_regression.ipynb)**. It generates
independent headings at nine cue levels. Compare fitted mean direction and
concentration with the known generating curves, then check the circular mean
and mean resultant length in predictive replicates at each level.

The research notebooks apply these ideas to animal behaviour. The table
describes their inputs and the checks used in their saved runs.

| Notebook | Biological question or purpose | Inputs and readiness |
| --- | --- | --- |
| [Circular regression](circular_regression.ipynb) | Does a predictor change the mean direction, the concentration, or both, and does a treatment change its effect? | Three models, built up on the page (constant concentration, changing concentration, two treatments). Simulated data generated locally in [Python](circular_regression.ipynb) or [R](../notebooks_r/circular_regression.ipynb) |
| [Artificial light reorients nocturnal dung beetles](beetle_light_pollution/beetle_light_pollution.ipynb) | How do manipulated orientation cues affect heading? | Security-light trials pulled from `unwrap-data` (`load_beetle_light_pollution`). Fully rerun and validated from this checkout. A seeded 2000+2000 von Mises Bambi fit models heading with the light on and off: each beetle has its own direction with the light off (no shared mean) and pooled offsets around a light-on population direction, with non-centered per-individual concentration random effects and zero divergences (pinned in `unwrap-fits`). The notebook reports circular summaries, the between-beetle agreement of the fitted beetles in each condition and for a new beetle, and the floodlight sector probability. The per-observation log-likelihood used by the predictive check is cross-checked against the PyMC graph to work around the Bambi kappa link bug (bambinos/bambi#1084). A seeded 2000+2000 baseline fit without the light terms (zero divergences) is compared with the light model, and with the earlier additive-offsets model, by PSIS leave-one-beetle-out, with each held-out beetle's direction and concentration terms integrated out. The R twin (`../notebooks_r/beetle_light_pollution/`) fits the same treatment model in brms (seed 42, 4 x 2000 + 2000; zero divergences, max R-hat 1.0018, min bulk ESS 2,042, pinned in `unwrap-fits` as `beetles_light_fit_r`) and gives the same leave-one-beetle-out ELPDs within 0.1 (treatment −157.7, baseline −271.7). |
| [How density and order drive locust marching](locust_marching/locust_marching.ipynb) | How do the order and density of virtual neighbours shape a marching locust's heading? | Raw tracking parts pulled from `unwrap-data` (`load_locust_marching`). Fully rerun and validated from this checkout, and MCMC diagnostics pass. Four models of increasing complexity separate the concentration of headings within locusts from the concentration of mean directions between locusts. The first three are written in Bambi and the full model in PyMC. Models are compared by leave-one-individual-out PSIS, and the full model is checked against the data within and between locusts, per condition and per locust. |
| [Grevy's zebra: moving with the group during an escape response](zebra_group_escape/zebra_group_escape.ipynb) | Do zebras move the way the rest of the group faces, and does that change after an approach? | Raw positions and per-frame bearings pulled from `unwrap-data` (`load_zebra_postures`, `load_zebra_bearings_raw`), with tracking glitches masked (`zebra_preprocess.mask_glitches`) and rediscretized into 5 m steps; the neighbor direction and alignment are the circular mean and resultant length of the body orientations of the step's 3 nearest neighbors over its frames, and neighbor distance and speed come from the same 3 (`zebra_preprocess.build_step_table`; leave-one-zebra-out preferred 3 nearest over all neighbors by about 1,000 ELPD, `zebra_group_escape/checks/neighbors.py`). Four flights pooled, with no flight term. Every model takes the neighbor direction as an offset in the mean direction; the concentration has the approach and, each with its approach interaction and a per-zebra slope, own speed (a straight line on the log scale), then neighbors' speed and neighbor distance, then neighbor alignment: three models compared with PSIS leave-one-individual-out. **Validated end to end:** all five fits passed (zero divergences, max R-hat 1.0058, min bulk ESS 1,327; log-scale speed and distance, own speed linear, shifted geometric-mean neighbor speed). The R twin (`notebooks_r/zebra_escape.ipynb`) fits the same five models in brms (all five: zero divergences, max R-hat 1.0034, min bulk ESS 962; leave-one-zebra-out ELPDs within about 2 points of the Python twin's). |
| [Decomposing homing in sensory-deprived bats](bat_homing/bat_homing.ipynb) | Do kilometer-scale bat flights align with the destination (goal-homing), and how strongly? | Tracks, metadata and the Agamon–Hula lake outline pulled from `unwrap-data` (`load_bats_tracks`, `load_bats_info`, `load_bats_lake_outline`). Fully rerun and validated from this checkout. Tracks are re-discretized at a fixed 20 m with gap segmentation, and each flight is assigned to the roost or the lake from the harmonic lake field and the radial-to-roost bearing. A von Mises–uniform mixture (vMU) is compared with the von Mises baseline on the goal-relative bearings by PSIS-LOO in total, by treatment and per animal, and the mixture is the best model. The notebook summarises the mixture weight, goal-directed concentration, directed-component density at the goal and the ±45° mass around it, at the population and tag level. It also runs a hierarchical-bootstrap predictive check by treatment, a per-animal bootstrap-vs-posterior grid, and per-step goal-component responsibility with kernel-smoothed approach curves. The von Mises per-observation log-likelihood is taken from the PyMC graph to work around the Bambi kappa link bug (bambinos/bambi#1084). |
| [Testing mechanistic hypotheses for locust marching](locust_decision/locust_decision.ipynb) | Does a marching locust keep going forward with the optic flow, or turn to join one of two virtual swarms? | Raw trajectories pulled from `unwrap-data` (`load_locust_decision` + `data.decision_steps`). Fully rerun and validated from this checkout, and MCMC diagnostics pass. Animal ids are renumbered densely because the file-derived ids are sparse. A model with one preferred direction per locust is compared with one with two by PSIS-LOO, followed by population and individual predictive checks and the tests of optic flow against vectorial encoding. |
| [Periwinkles: a periodic likelihood does not depend on where the angles start](periwinkle_rotation/periwinkle_rotation.ipynb) | Does a circular regression give the same answer when every heading is rotated by an arbitrary angle? | 31 blue periwinkle headings and distances in cm (Fisher 1993, B.20) pinned in `unwrap-data`. Three Bambi regressions of heading on log1p(distance), built up on the page (Normal, von Mises with the bounded 2arctan link, von Mises with the identity mean link), each fitted to the recorded headings and to the headings rotated by pi/2; the six fits (seed 42, 4 x 1000 + 1000) are pinned in `unwrap-data`. **Validated:** five fits pass the gate (zero divergences, max R-hat 1.003, min bulk ESS 1,551); the rotated 2arctan fit does not converge (R-hat 1.05, bulk ESS 69, one divergence), as expected, and the figure marks it so. Draws the paper's `periwinkles_multipanel.pdf`. The R version (`../notebooks_r/periwinkle_rotation/`) fits the same six models in brms with the same priors: the same five pass (max R-hat 1.003, min bulk ESS 1,641) and the rotated 2arctan fit fails again (R-hat 1.71); ELPD differences agree with Python within 0.25 except for that non-converged fit. |
| [Correlated steps](correlated_steps/correlated_steps.ipynb) | Do the trajectory studies' conclusions depend on treating an animal's successive steps as independent? | The step tables and pinned full fits of the locust alignment, locust decision, bat, zebra and beetle studies, plus ten refits on thinned steps pinned in `unwrap-data` (`fit_cache/hac_*`): the density–order final fit on each half of the steps, the five density–order candidates on every third step, and the locust mixture, bat vMU and zebra "+ neighbor alignment" models on every second step, each with its study's specification and seed, except that the locust mixture uses 3,000 draws per chain instead of 1,000, which missed the gates on one locust with 35 steps (all ten: zero divergences, R-hat ≤ 1.01, bulk ESS ≥ 400). Residual autocorrelation against a within-animal permutation null, heading autocorrelation with a bootstrap over animals, estimates on all and thinned steps, the density–order ranking by leave-one-locust-out on every third step, and step-level PSIS-LOO standard errors with the animal as the unit. Also compares the heading correlation, the heading autocorrelation centred per animal and the turning-angle correlation with within-animal shuffled nulls (density–order locusts at 64 per m², by order treatment), and sweeps the turning-angle correlation over step lengths against the turns-shuffled and headings-shuffled nulls (no model). The Python twin also has the zebra worked example, with the pinned 2 m refit. Draws the paper's `supp_autocorrelation.pdf` and `supp_thinning_robustness.pdf`. The R twin (`../notebooks_r/correlated_steps/`) uses the same step tables (bats: 13,573 steps, the same number as the Python twin) with each study's pinned R fit and ten R refits pinned in `unwrap-data` (`fit_cache/hac_r_*`); two density–order refits start every chain at zero after one chain stayed in a poorer mode at the default inits, and all ten pass (zero divergences, R-hat ≤ 1.01, bulk ESS ≥ 775). Lag-1 residual autocorrelations, standard-deviation ratios, the leave-one-locust-out ranking and the animal-level standard errors agree with the Python twin to within about 0.01, 0.02, 5 ELPD and 0.2 respectively. |
| [Periodic predictors](bear_activity/bear_activity.ipynb) | At what time of day are black bears active, and why does time of day need sine and cosine terms? | The camera-trap detections of Iannarilli et al. (2025), 100 sites and 24 hours in spring and fall, from `unwrap-data`. Three binomial models with an effect of each site: the hour as an ordinary number, one daily cycle, and a 24-hour plus a 12-hour cycle. The page compares them with PSIS-LOO (standard errors across sites), estimates the times of the peaks on the circle, and compares simulated with observed detections. All fits pass (no divergences, R-hat below 1.01, bulk and tail ESS above 400). The [R version](../notebooks_r/bear_activity/bear_activity.ipynb) has the same models, tables and figures. |
| [Normative and mechanistic interpretations](normative_mechanistic.ipynb) | Read a von Mises model of headings as a navigation policy and as the output of heading circuits | Simulations only (seeded; no model fits). Exact von Mises densities alongside seeded Monte Carlo trajectories of the steering policy for concentrations of 0, 0.5, 2 and 5; a circular Kalman filter (von Mises belief) and a 64-neuron ring attractor tracking a simulated heading through light and dark periods; the Sridhar et al. (2021) spin model with two targets for kernel exponents 0.5 and 1 (20 paths each); and the heading distribution with two possible goals against its single-von-Mises fit. |
## Publication figure

The beetle figure can be regenerated as SVG and PDF from the saved posterior,
without running the notebook or sampling again. See the
[reproduction instructions](beetle_light_pollution/FIGURE.md) and the
[rendered preview](../assets/beetles-publication/beetles_publication.png).

The Goldshtein bat publication composite can be regenerated as PDF, PNG
and a provenance JSON from the notebook's own code path, the pinned data
and the pinned model fits (`python notebooks/bat_homing/figures.py
--data-root …`). The flight maps use the bundled vector basemap from OpenStreetMap.
See the [render instructions and caption](../assets/goldshtein-bats-layout-review/README.md)
and the
[rendered preview](../assets/goldshtein-bats-layout-review/bat_composite.png).

## Locust composite figure

`locust_decision/figures.py` (`composite`, the default) rebuilds the locust circular-statistics composite
from the pinned fits and data in `unwrap-data` and adds a third row. The panels
are relaid so the letters follow the flow of information. Panel a is the
experimental design, b the model selection and c the predictive check. Panels
d to f test the hypotheses at three levels, with the predictive density at the
hypothesized directions (d), the population level (e) and the individual level
(f).

The composite is matched against an earlier version of the figure, called the
reference figure here. That page had four panels, a to d, and its panels c and d
are d and e here. Their measured geometry is kept, although the axes of the two
columns are drawn narrower than measured, at the measured centres. Panel a
replays the reference artwork geometry kept in `assets/locust_circ_stats/`,
scaled to 0.85 to fit its title. Panel b is the house `plot_loo_elpd` panel and
panel e the house `plot_hypothesis_density` panel. Panel d draws the hypothesis
test in polar form, with the two hypothesis densities at their directions
against the uniform reference.

Each new panel has a standalone twin that `locust_decision/locust_decision.ipynb`
also calls. `plot_hypothesis_density_polar` is panel d on its own.
`plot_predictive_models_polar` draws a pair of polar plots, one per model, each
against the observed KDE drawn solid. `plot_hypothesis_density_swarm` shows one
dot per animal, at that animal's geometric-mean predictive density on a linear
axis. So every panel of the composite also appears in the notebook.

The reference page is 900 x 600 pt and this one is 900 x 844, with the new row
starting 44 pt under the reference page's second row. Rendered preview:
[PDF](../assets/locust-circ-stats/locust_circ_stats_figure.pdf) ·
[PNG](../assets/locust-circ-stats/locust_circ_stats_figure.png) ·
[SVG](../assets/locust-circ-stats/locust_circ_stats_figure.svg) ·
[provenance](../assets/locust-circ-stats/locust_circ_stats_figure.json),
and side-by-side against the reference page
[whole page](../assets/locust-circ-stats/comparison_vs_reference.png) and
[panel by panel](../assets/locust-circ-stats/panel_comparison.png). The two
comparisons show the figure as it was with steps of 6 body lengths, before the
steps became 9.

## Setup

Follow the [Python setup guide](../docs/getting-started.md). The animal-behaviour
notebooks also need the optional notebook stack in the same environment:

```bash
uv pip install seaborn pyarrow  # or: python -m pip install seaborn pyarrow
```

The animal-behaviour notebooks load their observations through the
`unwrap.datasets` accessors, which fetch raw data from the
[`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data) repository on
first use (cloned to `~/.cache/unwrap-data`) or from a local checkout passed as
`data_root=`. After the initial clone, the loaders resolve to cached files with
no network access.

The research notebooks still contain setup and path assumptions from the
original analyses (including package version checks). Read those cells before
running a notebook in an existing analysis environment.

The locust decision study has its own folder, `locust_decision/`: the
notebook and a package of its scripts (`models.py` builds the two PyMC models,
`fit.py` fits them or loads the fits pinned in `unwrap-data`, `posthoc.py` and
`plots.py` re-export the post-fit computation and figures, which are in one
file per topic, and `figures.py` draws the publication composite and the
supplement figures). Its R version is in `../notebooks_r/locust_decision/`. The notebook loads the pinned fits by
default; `python locust_decision/fit.py` refits them into the development fit
cache (`--dry-run` builds the models and prints the sampler settings only).

The locust marching study has the same layout in
`locust_marching/`: `data.py` (the rediscretization), `models.py` (the
five hierarchical candidates), `fit.py` (the pinned
fits, or refits with `python locust_marching/fit.py`), `posthoc.py` and
`plots.py` (which re-export the functions of one file per topic), and
`figures.py` (the publication composite and the supplementary figures, with
`FIGURE.md`).

The periwinkle rotation example has the same layout in
`periwinkle_rotation/`: `data.py` (the pinned data in both angular frames),
`models.py` (the three regressions and the 2arctan link), `fit.py` (the six
fits pinned in `unwrap-data`, or refits with
`python periwinkle_rotation/fit.py`), `posthoc.py`, `plots.py`, and
`figures.py` (the supplement figure `periwinkles_multipanel.pdf`). Its R
version is in `../notebooks_r/periwinkle_rotation/`.

The correlated-steps analysis has the same layout in
`correlated_steps/`: `data.py` (every study's step table with its
uninterrupted runs, the pairs of steps *k* apart and the thinning),
`models.py` (the refits, built with each study's own model code), `fit.py`
(the studies' pinned full fits and the ten refits pinned in `unwrap-data`,
or refits with `python correlated_steps/fit.py`), `posthoc.py`,
`plots.py`, and `figures.py` (the supplement figures
`supp_autocorrelation.pdf` and `supp_thinning_robustness.pdf`). Its R twin
is in `../notebooks_r/correlated_steps/` (`data.R`, `models.R`,
`fit.R`, which fits any refit missing from the fit cache with
`Rscript correlated_steps/fit.R <name>`,
`posthoc.R` and `plots.R`).

The Grevy's zebra group-escape study has the same layout in
`zebra_group_escape/`: `data.py` (the step table), `models.py` (the five
step-level models), `fit.py` (the fits pinned in `unwrap-data`, or refits
with `python zebra_group_escape/fit.py`), `posthoc.py`, `plots.py`,
`summary_cache.py`, and `figures.py` (the publication composite and the
supplementary figures, with `FIGURE.md`). Its R version is in
`../notebooks_r/zebra_group_escape/`.

The bat homing study is in `bat_homing/`: `data.py` (the
rediscretized tracks and the target bearings), `posthoc.py`, `plots.py`,
and the paper figure's code: `figure_core.py` and `layout_data.py` (pinned
inputs, fits and the numbers drawn), `figures.py` (the composite) and
`goalward_sweep.py` (its supplement). `checks/treatment_loio/` holds the scripts
that fit the pooled and no-treatment codings and compute the leave-one-bat-out
(LOIO) comparison the figure draws. Its R version is in `../notebooks_r/bat_homing/`.

The locust decision notebook runs its own trajectory rediscretization
(`load_locust_decision` then `data.decision_steps`). The density notebook does
the same preprocessing and adds a model sweep, which generates its comparison
table. The zebra notebook rediscretizes the raw tracks the same way
(`rediscretize_trajectory` with
`return_index=True`, so each step keeps the frames it spans) and summarizes
the other group members over exactly those frames.

Extra fits and sensitivity checks are in a study's `checks/` folder
(`beetle_light_pollution/checks/`, `bat_homing/checks/`), one script per
question, with small result tables in `checks/results/`. The end of each
example's docs page lists them with what they found.

## Interpretation

A change in **mean direction** describes reorientation. A change in
**concentration** describes greater or lower directional consistency. In a
hierarchical model, consistency within animals and alignment between animals
are distinct quantities. Read the notebook's figure descriptions to see which
level is being summarised.

For the statistical framework and biological context, see the
[visual regression guide](../docs/regression-basics.md) and
[mathematical guide](../docs/math/von-mises.md).
The locust density–order publication figure has a saved-fit
renderer with original source images: [reproduction instructions](locust_marching/FIGURE.md).

The zebra group-escape paper figure is rebuilt from the pinned data and
the five pinned group fits, without sampling:
[reproduction instructions](zebra_group_escape/FIGURE.md).

The paper's workflow figure (graphical abstract) is drawn from one
simulated experiment that the script samples itself.
See the [reproduction instructions](GRAPHICAL_ABSTRACT.md).

The paper's simulation recovery check (known parameters, simulated headings) is in
`simulation_recovery/`: `fit.py` runs it and `figures.py` draws the figure from the saved
results. See its [design and results](../assets/simulation-recovery/README.md).
