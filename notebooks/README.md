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
| [Artificial light reorients nocturnal dung beetles](beetle_light_pollution/beetle_light_pollution.ipynb) | How do manipulated orientation cues affect heading? | Security-light trials from `unwrap-data` (`load_beetle_light_pollution`): ten beetles, ten trials each with the light off and on. Four von Mises models of increasing complexity, each 4 x 2,000 draws after 2,000 tuning steps: no treatment, pooled contrast, pooled per treatment, and pooled light-on only. All converged with zero divergences. They are compared by PSIS leave-one-individual-out, with the directions and concentrations of the held-out beetle integrated out, and the best model (pooled light-on only) is used for the results. The fits are pinned in `unwrap-fits`. The R version (`../notebooks_r/beetle_light_pollution/`) fits the same four models in brms, and its ELPD differences agree within 0.5. |
| [How density and order drive locust marching](locust_marching/locust_marching.ipynb) | How do the order and density of virtual neighbours shape a marching locust's heading? | Raw tracking parts pulled from `unwrap-data` (`load_locust_marching`). Fully rerun and validated from this checkout, and MCMC diagnostics pass. Four models of increasing complexity separate the concentration of headings within locusts from the concentration of mean directions between locusts. The first three are written in Bambi and the full model in PyMC. Models are compared by leave-one-individual-out PSIS, and the full model is checked against the data within and between locusts, per condition and per locust. |
| [Grevy's zebra: moving with the group during an escape response](zebra_group_escape/zebra_group_escape.ipynb) | Do zebras move the way the rest of the group faces, and does that change after an approach? | Raw positions and per-frame bearings pulled from `unwrap-data` (`load_zebra_postures`, `load_zebra_bearings_raw`), with tracking glitches masked (`zebra_preprocess.mask_glitches`) and rediscretized into 5 m steps; the neighbor direction and alignment are the circular mean and resultant length of the body orientations of the step's 3 nearest neighbors over its frames, and neighbor distance and speed come from the same 3 (`zebra_preprocess.build_step_table`; leave-one-zebra-out preferred 3 nearest over all neighbors by about 1,000 ELPD, `zebra_group_escape/checks/neighbors.py`). Four flights pooled, with no flight term. Every model takes the neighbor direction as an offset in the mean direction; the concentration has the approach and, each with its approach interaction and a per-zebra slope, own speed (a straight line on the log scale), then neighbors' speed and neighbor distance, then neighbor alignment: three models compared with PSIS leave-one-individual-out. **Validated end to end:** all five fits passed (zero divergences, max R-hat 1.0058, min bulk ESS 1,327; log-scale speed and distance, own speed linear, shifted geometric-mean neighbor speed). The R twin (`notebooks_r/zebra_escape.ipynb`) fits the same five models in brms (all five: zero divergences, max R-hat 1.0034, min bulk ESS 962; leave-one-zebra-out ELPDs within about 2 points of the Python twin's). |
| [Decomposing homing in sensory-deprived bats](bat_homing/bat_homing.ipynb) | Do bats fly less directly or less precisely toward their goal when their senses are disturbed? | Tracks, metadata and the Agamon–Hula lake outline from `unwrap-data`. The tracks are rediscretized into 20 m steps, and each step's bearing is measured relative to the direction to the goal (the roost, or the lake along a harmonic field). The notebook builds up four models: a single von Mises model, and von Mises–uniform mixtures with an effect of each treatment, one shared effect of covered eyes, and no effect. The first two are compared by leaving out single bearings (PSIS-LOO), and the mixtures by leaving out whole bats, from saved scores. The mixture with all treatments then gives the mixture weight of the von Mises component, the concentration of the directed bearings, the goalward probabilities and the density at the goal, for a typical bat and for each bat, a predictive check by treatment and by bat, and the directedness of each step along the flights. |
| [Testing mechanistic hypotheses for locust marching](locust_decision/locust_decision.ipynb) | Does a marching locust keep going forward with the optic flow, or turn to join one of two virtual swarms? | Raw trajectories pulled from `unwrap-data` (`load_locust_decision` + `data.decision_steps`). Fully rerun and validated from this checkout, and MCMC diagnostics pass. Animal ids are renumbered densely because the file-derived ids are sparse. A model with one preferred direction per locust is compared with one with two by PSIS-LOO, followed by population and individual predictive checks and the tests of optic flow against vectorial encoding. |
| [Periwinkles: a periodic likelihood does not depend on where the angles start](periwinkle_rotation/periwinkle_rotation.ipynb) | Does a circular regression give the same answer when every heading is rotated by an arbitrary angle? | 31 blue periwinkle headings and distances in cm (Fisher 1993, B.20) pinned in `unwrap-data`. Three Bambi regressions of heading on log1p(distance), built up on the page (Normal, von Mises with the bounded 2arctan link, von Mises with the identity mean link), each fitted to the recorded headings and to the headings rotated by pi/2; the six fits (seed 42, 4 x 1000 + 1000) are pinned in `unwrap-data`. **Validated:** five fits pass the gate (zero divergences, max R-hat 1.003, min bulk ESS 1,551); the rotated 2arctan fit does not converge (R-hat 1.05, bulk ESS 69, one divergence), as expected, and the figure marks it so. Draws the paper's `periwinkles_multipanel.pdf`. The R version (`../notebooks_r/periwinkle_rotation/`) fits the same six models in brms with the same priors: the same five pass (max R-hat 1.003, min bulk ESS 1,641) and the rotated 2arctan fit fails again (R-hat 1.71); ELPD differences agree with Python within 0.25 except for that non-converged fit. |
| [Correlated steps](correlated_steps/correlated_steps.ipynb) | Do the conclusions of the locust, bat and zebra studies depend on treating the successive steps of an animal as independent? | The step tables and saved fits of the studies, and refits to every second or third step (`fit_cache/hac_*` and, for R, `fit_cache/hac_r_*`), each with the model, priors and seed of its study. The locust mixture has 3,000 draws per chain instead of 1,000, because one locust with 35 steps missed the convergence checks. All refits pass (no divergences, R-hat ≤ 1.01, bulk ESS ≥ 400). The page compares three measures of the correlation between steps, checks the step lengths, calculates the residual autocorrelation of each model, compares the estimates and the model ranking with those from fewer steps, and calculates the standard errors of the comparisons across animals. `correlated_steps/figures.py` draws the supplementary figures of the paper. The [R version](../notebooks_r/correlated_steps/correlated_steps.ipynb) has the same sections, except for the zebra example with 2 m steps. |
| [Periodic predictors](bear_activity/bear_activity.ipynb) | At what time of day are black bears active, and why does time of day need sine and cosine terms? | The camera-trap detections of Iannarilli et al. (2025), 100 sites and 24 hours in spring and fall, from `unwrap-data`. Three binomial models with an effect of each site: the hour as an ordinary number, one daily cycle, and a 24-hour plus a 12-hour cycle. The page compares them with PSIS-LOO (standard errors across sites), estimates the times of the peaks on the circle, and compares simulated with observed detections. All fits pass (no divergences, R-hat below 1.01, bulk and tail ESS above 400). The [R version](../notebooks_r/bear_activity/bear_activity.ipynb) has the same models, tables and figures. |
| [Normative and mechanistic interpretations](normative_mechanistic.ipynb) | What a mean direction and a concentration can mean for an animal, in five small models | Simulations only (seeded, no model fits), in `normative_mechanistic_models.py`: a policy that steers toward a goal with concentrations of 0, 0.5, 2 and 5; a belief about its own heading from self-motion and a landmark (circular Kalman filter, 1,000 animals); a ring attractor with 64 neurons that carries the same belief; a spin model with two goals (20 paths for each of two exponents); and headings toward one of two goals, compared with the single von Mises distribution fitted to them. |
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
`goalward_sweep.py` and `onset_examples.py` (its supplements). `checks/treatment_loio/` holds the scripts
that fit the mixtures with one shared effect and with none, and compute the
leave-one-bat-out comparison that the notebook and the figure show. Its scores
per bat are in `checks/results/treatment_loio.csv`, which the R notebook reads. Its R version is in `../notebooks_r/bat_homing/`.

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
multilevel model, the within-animal concentration and the between-animal
concentration are distinct quantities. Read the notebook's figure descriptions to see which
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
results. `scenarios.py` simulates harder conditions: individuals with their own mean
directions, few individuals, two directions, headings that are only partly directed,
correlated steps, and effects of density and order in the design of the locust study. `scenario_summary.py` writes its tables and `scenario_figures.py` its
figures. See the [design and results](../assets/simulation-recovery/README.md) of both.
