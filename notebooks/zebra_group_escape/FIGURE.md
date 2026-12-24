# Reproduce the zebra group-escape figure

`notebooks/zebra_group_escape/figures.py` rebuilds the paper's
zebra figure from stored data and stored fits only: no fitting, sampling or
notebook execution. The page geometry (1060 points wide) and panel a's
layout were measured from the author-supplied composite, a reduced copy of
which is committed as `notebooks/assets/zebra_publication/reference.pdf`.

- a: the escape map (`plots.draw_escape_map`): the aerial mosaic, the 18
  tracked trajectories of `observation088` (focal `observation088-5` in
  black, group in white) and the focal animal's body-orientation arrows
  (orange before the approach, purple after it, split at the flight's
  approach frame in `scare_frames.csv`, as the models do). The two circular
  callouts show the real drone frames 13,100 and 76,470 (`G_INSET_FRAMES`,
  `zebra_panel_a/` in unwrap-data) with the postures drawn on them as in c
  (`_pose_outline`, `G_INSET_POSE`): every zebra's current pose filled
  white with a dark edge (the focal zebra's in the period colour), and the
  focal zebra's (after the approach also its moving neighbors') poses two
  steps either way every 24 frames (`G_GHOST_N`, `G_GHOST_STEP`) as
  fading outlines (the focal zebra's filled with a pale tint of the period
  colour, the neighbors' unfilled); the cone
  tangents connect the focal animal's position in those frames to the
  callout rings.
- a, top right: the species photograph (author-provided asset), as an inset
  in the map (`G_PHOTO_INSET`), cropped to the animal (`G_PHOTO_CROP`).
- b: the step headings before and after the approach in each flight
  (`before_after.py`, drawn by `before_after_plots.draw_composite_row`), in
  compass directions. Outside each ring, the population distribution of the
  zebras' mean directions (von Mises with κ_μ, averaged over the posterior of
  κ_μ; height is the square root of the density); inside, each zebra's mean
  direction. Right, the predictive density at the mean direction between
  zebras (from κ_μ, log axis) and within a typical zebra (from κ, linear axis).
- c: how one step's predictors come from the pose data (`load_step_panel`,
  `_draw_step_panel`). No photograph: every tracked zebra at the upper
  callout frame of a (frame 13,100, `G_STEP_FRAME`) is drawn as an outline
  from its keypoints (a polygon through the snout, the sides of the head
  and neck, the shoulders, hips and tail base, plus the tail). The left view shows the focal
  zebra's 5 m step through that frame (frames 13,073 to 13,159 of
  `observation088-5`; blue arrow, with the smoothed track) and its 3 nearest
  neighbors in dark grey (`G_STEP_NEIGHBOR_COLOR`; orange means pre-approach), ranked by mean log distance over the step as in
  `nearest_neighbors.knn_features`. Under the callout frame's poses, the focal
  zebra's and its neighbors' poses at `G_STEP_GHOSTS` evenly spaced frames
  from the step's first frame to its last are drawn faint.
  Four tiles show only these four animals, in
  grey:
  - speed: the 5 m step in blue and each neighbor's net displacement over
    the same frames in dark grey, with the focal and neighbor speeds;
  - distance: the lines to the 3 nearest, with the geometric mean;
  - alignment: each neighbor's mean body orientation over the step as an
    arrow on its body, and R;
  - heading: the 3 neighbors' step-mean orientations on their bodies, and the step (blue) and the neighbor direction (dark grey) from one
    origin, with the wedge between them shaded, and θ.

  Under every tile is a flat cartoon ground map of the frame: vegetation
  (excess green 2G − R − B above `G_STEP_GREEN`) and bare ground, one pale
  colour each, with small patches merged by a mode filter.

  The values are the step table's (`data.build_zebra_step_table`). The
  loader recomputes the neighbor direction, alignment, distance and speed, and
  stops if they differ. Marks sit on each body's midpoint (shoulders and
  hips) in the frame. The tracked centre that the values use is within
  0.3 m of it.
- d: the causal diagram (`plots.draw_dag`). Speed and neighbor
  distance (the geometric-mean distance to the 3 nearest neighbors) are
  common causes of neighbor alignment and of how closely a zebra follows the
  group, so the models adjust for both. Focal speed and neighbor speed share a
  shaded box, which takes their common arrows, and are joined by a dashed
  double-headed edge (shared causes, not one driving the other): the data
  cannot separate them, so g moves them as one mediator. All arrows are
  black. Each node carries a small vector icon (`design_plots._dag_icon`), and the
  response, heading concentration, is blue as in e.
- e: four rows over flight 088, in minutes from the approach
  (`data.flight_time_series`, `plots.draw_time_series`). Every second,
  each individual gets a 5 m step centred on that moment
  (`data.centered_steps`: the frame window widens one frame each side at a
  time until its ends are 5 m apart; no step while the animal stands, up to
  the longest step of the 5 m table or 60 s, or across a tracking gap).
  Each step is measured with the step-table code: speed is 5 m over its
  duration, and the neighbor direction, alignment and distance come from
  its 3 nearest neighbors by mean log distance over the step
  (`nearest_neighbors.knn_features`). Rows: speed, neighbor distance and neighbor
  alignment of each individual (thin; thick, the median) in 5 s bins,
  averaged on the model scale and converted back (geometric means of
  speed and distance; the plain mean of the alignment score), and heading alignment in blue: the mean cosine of
  the step's heading minus its neighbor direction (1 when steps follow the
  neighbors, 0 when unrelated, negative when they point away), over
  centred 30 s windows, per individual (thin) and pooled (thick).
- f: model comparison by PSIS leave-one-individual-out cross-validation
  (`posthoc.group_loo_comparison`): ELPD difference from the best model
  ± 1 SE of the paired difference, for "Approach only", "+ Focal speed",
  "+ Neighbor speed", "+ Neighbor distance" and "+ Neighbor alignment", each adding one
  predictor (`plots.MODEL_LABELS`; the model keys and fit caches keep
  their names).
- g: contributions to the approach's effect on the predictive density at
  the neighbor direction for a new individual: total, direct and indirect
  (speed, neighbor distance and neighbor alignment together), with the indirect part attributed to
  speed, neighbor distance and neighbor alignment (causal Shapley values,
  Heskes et al. 2020: the mediators move as one block from the same observed
  post-approach steps, and within the block the unmoved mediators keep the
  values of the same randomly drawn pre-approach step, the default
  `within="interventional"`; an attribution, not path-specific effects;
  `posthoc.approach_decomposition`, drawn by
  `plots.draw_decomposition`). Blue bars raise the density and red
  ones lower it (seaborn's colorblind palette, as the orange and pink), each
  label has the colour of its bar, and the total effect sits under a rule,
  like the total of an invoice. The standardized log-κ coefficients
  moved to the supplement (`plots.plot_kappa_effects`,
  `assets/zebra-group/zebra_kappa_effects.png`).
- h, i, j: population predictive density at the neighbor direction (heading
  0, `posthoc._window_density`), in the order of e and g: against speed
  (own and neighbors' speed set together, from 0.03 m/s, log axis;
  `posthoc.speed_density_curves`), neighbor distance (log axis;
  `posthoc.predictor_density_curves`) and neighbor alignment
  (`posthoc.approach_effects`),
  each period over its own 2nd–98th percentile range, the other predictors
  as observed (posterior mean, 90% HDI band). Above the curves, polars of
  the predicted relative headings (`relative_heading_densities`) at both
  ends and the (geometric) midpoint of each period's range, in two staggered
  rows (`G_MINI_ROWS`, `G_MINI_EDGE`), tied by light leader lines to their
  points on the curves, as in the locust density × order summary. Under the
  curves, the steps' distribution over the predictor in each period: a
  Gaussian KDE of logit alignment (mapped back with the Jacobian) or of log
  speed / log distance (per unit log value), cut at the curve's end points.
- Supplementary: each individual's curves against the three predictors
  (`plots.plot_density_curves_supplement`,
  `assets/zebra-group/zebra_density_curves.png`); the density
  over each pair of predictors (`posthoc.joint_density_grid`,
  `plot_joint_maps`, `assets/zebra-group/zebra_joint_density.png`); the compass-bearing
  directions and per-zebra curves, the LOIO table, the posterior predictive
  checks and the same summary for every flight
  (`plots.plot_group_summary`, `plot_loo_comparison`, `plot_ppc`,
  `plot_group_summary_by_flight`).

The map is lighter than the published artwork (`G_MAP`): the mosaic is
desaturated and darkened slightly so the tracks read first, non-focal
tracks are fainter, and the focal arrows are finer and every 8 m.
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
holds the data and the five fits). The map's own inputs (the mosaic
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

The fits are the `zebra_masked5m_k3_log_lin_spread_M0..M4` caches of the notebook
(`fit.py`; SHA-256 pinned in `GROUP_FIT_HASHES`), whose group predictors
come from each step's 3 nearest neighbors (`data.NEIGHBOR_K`), with own
speed, neighbor speed (a shifted geometric mean) and neighbor distance on
the log scale and neighbor alignment as the angular spread of the
neighbors' headings, √(2(1 − R)), all five in `jgraving/unwrap-fits` (`GROUP_FIT_REPO`) at
`GROUP_FIT_REVISION`. The earlier
log1p fits (`zebra_masked5m_k3_M0..M4`) are in `jgraving/unwrap-data` at
10b10ab. With `UNWRAP_ZEBRA_NEIGHBOR_K=all` the script draws
the all-neighbor version instead, from the
`zebra_masked5m_log_lin_spread_M0..M4` fits (`GROUP_FIT_HASHES_ALL`); `checks/neighbors.py` compares the two by leave-one-zebra-out
ELPD (`checks/results/neighbors/`). Each fit must pass the notebook
gates (0 divergences, R-hat ≤ 1.01 and ESS ≥ 400 with circular diagnostics
on angular parameters) before the figure is drawn.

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
everything. With JAX installed (`pip install "unwrap-circular[jax]"`, or `jax[cuda12]`
for a GPU) the LOIO table and the decomposition run in JAX; the NumPy
versions give the same numbers to rounding error, more slowly.

The outputs default to `assets/zebra-group-publication/`:

| Output | Content |
| --- | --- |
| `zebra_publication.svg` | Vector figure, lettering outlined |
| `zebra_publication.pdf` | 1060 pt wide composite with the same raster embeds, transforms and clips as the SVG |
| `zebra_publication.png` | 2120 px wide preview rendered from the PDF |
| `zebra_publication.html` | Self-contained page with the caption |
| `zebra_publication.json` | Provenance: data/code revisions, input and fit hashes, fonts, packages, the gates, the PSIS-LOIO table, the relative mean directions, the log-κ effects, the predictive-density curves, the density difference, the κ ratio and the observed density bins |

### Panels in the notebook

The notebook (`zebra_group_escape.ipynb`) draws every panel with this
script's own drawing code, each on a figure of its own that shows that
panel's window of the page (`_page`): `plot_callouts` (a's two callouts,
from `load_frame_insets`, with the drone frame drawn under the poses),
`plot_before_after` (b, from the pinned before/after fit),
`plot_step_panel` (c, from `load_step_panel`, with its cartoon ground),
and `plot_density_sweeps` (h-j, `_draw_density_sweeps`). The composite calls
the same functions, so the two cannot drift apart. The notebook also draws the
supplement on pairs of predictors (`plot_joint_maps`).

### Supplementary figures

The same script draws the paper's three zebra supplementary figures,
`zebra_ppc.png` (`plots.plot_ppc`), `zebra_density_curves.png`
(`plots.plot_density_curves_supplement`) and `zebra_joint_density.png`
(`plot_joint_maps`: the density of h-j over each pair of predictors, before
and after the approach, one row per pair), from the pinned "+ neighbor
alignment" fit (`zebra_masked5m_k3_log_lin_spread_M2`):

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
- The trajectories are vector. In the exports their vertices are
  decimated at 1 m of straight-line travel (`MAP_VERTEX_SPACING_M`,
  passed as `plots.draw_escape_map`'s `decimate_m`; one meter is 2.26 pt at
  the panel's 0.4430 m/pt, and the published composite flattens its own
  trajectories into the ~640-px-wide raster, so no finer detail is
  carried). The 18 tracks cover ~48.4 km of travel, and 1 m of vertices
  keeps the map layers at ~48k vector segments -- the size at which the
  SVG backend (one element per collection segment) stays in the house
  artwork range. The heading arrows (every 8 m, `G_MAP`) are computed from
  the full-resolution trajectory as in the map section of `zebra_group_escape.ipynb`.

## Tests

`tests/test_zebra_group_escape_figures.py` is hermetic (no data download,
no fits, no licensed fonts): the input pins, the `prepare_inputs`
tamper/refusal behavior, `build_context` reading only the pinned tracks,
the committed-asset manifest, a pixel-mismatch rejection test for the PDF
image restore, and the stable PDF trailer ID.

`tests/test_zebra_summary_cache.py` covers the summary cache (what makes it
compute again), and `tests/test_zebra_decomposition_jax.py` compares the JAX
and NumPy decompositions.

`tests/test_zebra_map.py` covers `plots.draw_escape_map` and the map
loaders.

CI (`.github/workflows/zebra-figure.yml`) runs the hermetic figure and
map tests on relevant pull requests. Run the workflow manually to fetch
the pinned unwrap-data checkout, render twice with Liberation Sans, and
compare both output directories. The committed snapshots use Arial.
The PDF export removes the Cairo creation timestamp. The provenance JSON
records the SHA-256 of each graphical export.
