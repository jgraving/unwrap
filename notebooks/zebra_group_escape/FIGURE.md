# Reproduce the zebra group-escape figure

`notebooks/zebra_group_escape/figures.py` rebuilds the paper's
zebra figure from stored data and stored fits only: no fitting, sampling or
notebook execution. The page geometry (1060 points wide) and panel a's
layout were measured from the author-supplied composite, a reduced copy of
which is committed as `notebooks/zebra_group_escape/assets/reference.pdf`.

- a: the map of the steps (`plots.draw_step_map`): the 5 m steps of the
  step table (`data.build_step_table`) for `observation088` on the aerial
  mosaic. The steps of the focal zebra `observation088-5` are thick lines
  (orange before the approach, purple after it), and the steps of the other 17 zebras are thin white lines. The two circular
  callouts show the real drone frames 13,100 and 76,470 (`G_INSET_FRAMES`,
  `zebra_group_escape/callouts/` in unwrap-data) with the postures drawn on them as in c
  (`pose_outline`, `G_INSET_POSE`): every zebra's current pose filled
  white with a dark edge (the focal zebra's in the colour of before or after the approach), and the
  focal zebra's (after the approach also its moving neighbors') poses two
  steps either way every 24 frames (`G_GHOST_N`, `G_GHOST_STEP`) as
  fading outlines (the focal zebra's filled with a pale tint of the period
  colour, the neighbors' unfilled); the cone
  tangents connect the focal animal's position in those frames to the
  callout rings.
- a, top right: the species photograph (photo: Blair R. Costelloe, used with permission), as an inset
  in the map (`G_PHOTO_INSET`), cropped to the animal (`G_PHOTO_CROP`).
- b: the step headings before and after the approach in each flight
  (`before_after.py`, drawn by `before_after_plots.draw_composite_row`), in
  compass directions. Outside each ring, the population distribution of the
  zebras' mean directions (von Mises with κ_μ, averaged over the posterior of
  κ_μ; height is the square root of the density); inside, each zebra's mean
  direction. Right, the predictive density at the mean direction between
  zebras (from κ_μ, log axis) and within a typical zebra (from κ, linear axis).
- c: how one step's predictors come from the pose data (`load_step_panel`,
  `draw_step_panel`). No photograph: every tracked zebra at the upper
  callout frame of a (frame 13,100, `G_STEP_FRAME`) is drawn as an outline
  from its keypoints (a polygon through the snout, the sides of the head
  and neck, the shoulders, hips and tail base, plus the tail). The left view shows the focal
  zebra's 5 m step through that frame (frames 13,073 to 13,159 of
  `observation088-5`; blue arrow, with the smoothed track) and its 3 nearest
  neighbors in dark grey (`G_STEP_NEIGHBOR_COLOR`; orange means pre-approach), ranked by mean log distance over the step as in
  `data.neighbor_features`. Under the callout frame's poses, the focal
  zebra's and its neighbors' poses at `G_STEP_GHOSTS` evenly spaced frames
  from the step's first frame to its last are drawn faint.
  Six tiles show only these four animals, in grey, one for each predictor and one for the heading
  (directions in degrees clockwise from north):
  - speed: the 5 m step in blue and each neighbor's net displacement over
    the same frames in dark grey, with the focal and neighbor speeds;
  - distance: the lines to the 3 nearest, with the geometric mean;
  - alignment: each neighbor's mean body orientation over the step as an
    arrow on its body, and R;
  - neighbor direction: the circular mean of these orientations (dark grey);
  - previous heading: the focal zebra's step just before (light blue) and the step itself
    (thin), in a wider view centered where the two meet;
  - heading: the step (blue), with the neighbor direction (dark grey) and the previous
    heading (light blue) from the same point.

  Under every tile is a flat cartoon ground map of the frame: vegetation
  (excess green 2G − R − B above `G_STEP_GREEN`) and bare ground, one pale
  colour each, with small patches merged by a mode filter.

  The values are the step table's (`data.build_step_table`). The
  loader recomputes the neighbor direction, alignment, distance and speed, and
  stops if they differ. Marks sit on each body's midpoint (shoulders and
  hips) in the frame. The tracked centre that the values use is within
  0.3 m of it.
- d: the causal diagram (`plots.draw_dag`). The approach acts on the heading directly and
  through the mediators in the shaded box: speed (of the focal zebra and its neighbors),
  neighbor distance, the neighbors' headings, and the
  zebra's previous heading. An arrow to or from the box stands for every mediator. The
  mediators can also affect each other, and the decomposition assumes no order among them. The
  group mean direction is not a node, because it is estimated and not measured. All arrows are black. Each node carries a small vector
  icon (`design_plots.dag_icon`).
- e: four rows over flight 088, in minutes from the approach
  (`data.flight_time_series`, `plots.draw_time_series`). Every second,
  each individual gets a 5 m step centred on that moment
  (`data.centered_steps`: the frame window widens one frame each side at a
  time until its ends are 5 m apart; no step while the animal stands, up to
  the longest step of the 5 m table or 60 s, or across a tracking gap).
  Each step is measured with the step-table code: speed is 5 m over its
  duration, and the neighbor direction, alignment and distance come from
  its 3 nearest neighbors by mean log distance over the step
  (`data.neighbor_features`). Rows: speed, neighbor distance and neighbor
  alignment of each individual (thin; thick, the median) in 5 s bins,
  averaged on the model scale and converted back (geometric means of
  speed and distance; the plain mean of the alignment $R$), and in blue the mean cosine of
  the step's heading minus its neighbor direction (1 when steps follow the
  neighbors, 0 when unrelated, negative when they point away), over
  centred 30 s windows, per individual (thin) and pooled (thick).
- f: model comparison by PSIS leave-one-individual-out cross-validation
  (`consensus.group_loo_comparison`): ELPD difference from the full model
  ± 1 SE of the paired difference, for the seven models of `consensus.FIT_FILES`, from
  the full model at the top to the model of b at the bottom, fitted to the same steps as the others.
  The previous heading replaces the mean direction that each zebra has in b, and each row adds one feature to the row below it, first those of the zebra and then those of its neighbors (`plots.MODEL_LABELS`).
- g: contributions to the approach's effect on the predictive density at
  the neighbor direction at the population level: total, direct and indirect, with the
  indirect part attributed to the previous heading, speed, neighbor alignment and
  neighbor distance, from bottom to top as in f. The direct effect includes the change in the
  estimated group mean direction (causal Shapley values, Heskes et al. 2020; an
  attribution, not path-specific effects; `consensus_results.approach_decomposition`, drawn by
  `plots.draw_decomposition`). Blue bars raise the density and red
  ones lower it (seaborn's colorblind palette, as the orange and pink), each
  label has the colour of its bar, and the total effect sits under a rule.
- h, i, j: predictive density at the neighbor direction for a typical zebra
  (`consensus_results.density_curves`), in the order of e and g: against speed
  (own and neighbors' speed set together, from 0.03 m/s, log axis), neighbor distance (log
  axis) and neighbor alignment, before and after the approach each over its own 2nd–98th percentile range. The
  previous heading, the group mean direction and the other predictors stay as observed
  (posterior mean, 90% HDI band). Above the curves, polars of the predicted relative
  headings (`relative_densities`) at both ends and the (geometric) midpoint of each
  range, in two staggered rows (`G_MINI_ROWS`, `G_MINI_EDGE`), tied by light leader
  lines to their points on the curves. Under the curves, the steps' distribution over the
  predictor before and after the approach: a Gaussian KDE of logit alignment (mapped back with the
  Jacobian) or of log speed / log distance (per unit log value), cut at the curve's end points.
- Supplementary: `kappa_neighbor` and `kappa_previous` of a typical zebra and of every zebra
  (`plots.plot_kappas`, `zebra_concentrations.png`); each individual's curves against the
  three predictors (`plots.plot_density_curves_supplement`, `zebra_density_curves.png`); the
  density over each pair of predictors (`consensus_results.joint_density`,
  `plot_joint_maps`, `zebra_joint_density.png`); and the posterior predictive checks
  (`plots.plot_ppc`, `zebra_ppc.png`).

The map is lighter than the published artwork (`G_MAP`): the mosaic is
desaturated and darkened slightly so the steps read first, and the
neighbors' steps are thin.
The map key and the key at the bottom both read Pre-approach /
Post-approach, with no title. The data hold only the approach frame,
not where the approach came from, so the map does not mark it.

## Generate

From the repository root, with Python 3.12+:

```bash
python -m pip install -e '.[figure]'
python notebooks/zebra_group_escape/figures.py composite \
    --data-root /path/to/unwrap-data --group-fit-dir /path/to/unwrap-data/fit_cache \
    --font-dir /path/to/arial-fonts
```

The figure builds its step table from every zebra observation, so
`--data-root` is a full `jgraving/unwrap-data` checkout (the one
`tools/reproduce_paper.py` pins, `df425cc5feca1e05644c63e20e116f69f7268398`,
holds the data). The map's own inputs (the mosaic
manifest and eight crop tiles, the 18 position and 18 raw-bearing parquets
of `observation088`, the scare frames and the two callout frames) are
pinned by SHA-256 in `INPUT_HASHES` (revisions `DATA_REVISION` and
`PANEL_A_REVISION`) and verified before reading; `--download` fetches any
that are missing, and existing files are never overwritten.

Arial regular and bold must be installed or provided with `--font-dir`;
the script refuses a silent font substitution. An alternative family is
possible with `--font-family 'Liberation Sans'` (what CI renders); the
provenance JSON records it. Font files are not redistributed, and all
lettering is outlined to paths in the SVG/PDF. CairoSVG requires the
Cairo system library.

The fits are the `zebra_consensus_same_*` files of `consensus.FIT_FILES`, in
`jgraving/unwrap-fits` at `consensus.PIN_REVISION` (SHA-256 in `consensus.PIN_SHA256`).
Their group predictors come from each step's 3 nearest neighbors (`data.NEIGHBOR_K`). Each
fit must pass the notebook gates (0 divergences, R-hat ≤ 1.01 and ESS ≥ 400) before the
figure is drawn.

Panel b reads the pinned before/after fit (`before_after.PIN_FILE`, in
`jgraving/unwrap-fits`; `--before-after-fit` gives another file), which must
pass the same gates.

The summaries computed from the fits (the LOIO table, the density curves,
the approach summaries, the decomposition) are kept in
`.cache/zebra-figure/summaries` (`--cache-dir`; `summary_cache.py`).
Each is stored under the hashes of the fits, the step table and the source of
the modules that compute it, with its arguments and the library versions, so
it is computed again when any of those change and read back when only the
drawing code does (about 1.5 minutes instead of 6). `--no-cache` computes
everything. The LOIO table needs JAX, on a CPU or a GPU (`pip install "jax[cuda12]"`).

The outputs default to `assets/zebra_group_escape/`:

| Output | Content |
| --- | --- |
| `zebra_publication.svg` | Vector figure, lettering outlined |
| `zebra_publication.pdf` | 1060 pt wide composite with the same raster embeds, transforms and clips as the SVG |
| `zebra_publication.png` | 2120 px wide preview rendered from the PDF |
| `zebra_publication.html` | Self-contained page with the caption |
| `zebra_publication.json` | Provenance: data/code revisions, input and fit hashes, fonts, packages, the gates, the PSIS-LOIO table, the effects on the concentrations, the predictive-density curves, the density difference, the κ ratio and the observed density bins |

### Panels in the notebook

The notebook (`zebra_group_escape.ipynb`) draws every panel with this
script's own drawing code, each on a figure of its own that shows that
panel's window of the page (`page_window`): `plot_callouts` (a's two callouts,
from `load_frame_insets`, with the drone frame drawn under the poses),
`plot_before_after` (b, from the pinned before/after fit),
`plot_step_panel` (c, from `load_step_panel`, with its cartoon ground),
and `plot_density_sweeps` (h-j, `draw_density_sweeps`). The composite calls
the same functions, so the two cannot drift apart. The notebook also draws the
supplement on pairs of predictors (`plot_joint_maps`).

### Supplementary figures

The same script draws the paper's four zebra supplementary figures,
`zebra_ppc.png` (`plots.plot_ppc`), `zebra_concentrations.png` (`plots.plot_following`), `zebra_density_curves.png`
(`plots.plot_density_curves_supplement`) and `zebra_joint_density.png`
(`plot_joint_maps`: the density of h-j over each pair of predictors, before
and after the approach, one row per pair), from the pinned fit of the
full model (`consensus.FULL`):

```bash
python notebooks/zebra_group_escape/figures.py supplements \
    --data-root /path/to/unwrap-data --zebra-fit-dir /path/to/unwrap-data/fit_cache \
    --font-dir /path/to/arial-fonts --output-dir figures/zebra
```

The PDFs are rasterized at 150 dpi with poppler's `pdftoppm`. For
`zebra_ppc.png`, the paper export reduces gaps wider than 14 pt to 8 pt
by removing only completely white rows. The manuscript sets the caption
beside the plot. The notebook and its PDF keep the original spacing.

`zebra_group_escape_supplements.json` records the input hashes, seeds, code
revision and output hashes. `tools/reproduce_paper.py` runs both
subcommands, as the targets `zebra-group-escape` and
`zebra-group-escape-supplements`.

## Map

- Map window: UTM 37N `x ∈ [267525, 267680]`, `y ∈ [37300, 37770]`,
  mosaic read window `y ∈ [37290, 37770]` (the 10 m strip at the bottom
  is clipped by the panel), frames capped at 90,698; mosaic assembled at a maximum
  side of 2600 px, then reduced to 1940 px before the map window is
  clipped. The visible mosaic is 627 × 1900 px at about 129 ppi.
  The source mosaic resolution is 0.02707 m/px. The calibrated 20 m scale bar and
  the north arrow sit at their measured positions (45.1 pt = 20 m at the map's
  0.4430 m/pt).
- The steps are vector, one element per step (2,262 steps of 18 zebras).

The notebook draws the same map for each of the four flights
(`plots.plot_step_map`), all at one scale (`MAP_METERS_PER_INCH`). unwrap-data
has an aerial image of flight 088 only, so the other maps have a plain
background. The R version is `notebooks_r/zebra_group_escape/maps.R`.

## Tests

`tests/test_zebra_group_escape_figures.py` is hermetic (no data download,
no fits, no licensed fonts): the input pins, the `prepare_inputs`
tamper/refusal behavior, `build_context` reading only the pinned tracks,
the committed-asset manifest, a pixel-mismatch rejection test for the PDF
image restore, and the stable PDF trailer ID.

`tests/test_zebra_summary_cache.py` covers the summary cache (what makes it
compute again), and `tests/test_zebra_decomposition_jax.py` compares the JAX
and NumPy decompositions.

`tests/test_zebra_map.py` covers the maps of the steps and the map
loaders.

CI (`.github/workflows/zebra-figure.yml`) runs the hermetic figure and
map tests on relevant pull requests. Run the workflow manually to fetch
the pinned unwrap-data checkout, render twice with Liberation Sans, and
compare both output directories. The committed snapshots use Arial.
The PDF export removes the Cairo creation timestamp. The provenance JSON
records the SHA-256 of each graphical export.
