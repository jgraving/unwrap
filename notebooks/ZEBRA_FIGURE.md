# Reproduce the zebra escape-response figure

`notebooks/zebra_publication_figure.py` rebuilds the circstats paper's
zebra composite figure from stored data only. The committed
`notebooks/assets/zebra_publication/reference.pdf` (900 × 1080 points) is
a reduced copy of the author-supplied composite. The layout is
measured from it, and the exports redraw panels c–f from the cached
posterior while retaining the composite's page geometry, typography and
palette.

- **a** — the escape map from PR #154 (`draw_escape_map` in
  `notebooks/zebra_plots.py`): the aerial mosaic, the 18 tracked
  trajectories of `observation088` (focal in black, group in white) and
  the focal animal's body-orientation arrows every 5 m of straight-line
  travel (orange pre-approach, purple post). The two circular callout
  insets show the rotated photographs and arrows from the published artwork.
  The cone tangents connect the data-derived anchors to the inset rings.
- **b** — the species photograph (author-provided asset).
- **c** — group-level mean direction: posterior KDE of the equally
  weighted mean of the 18 fitted individual mean directions, radial scale
  0–1 (relative density).
- **d** — group-level alignment: resultant length of the 18 fitted
  individual mean directions, posterior mean with 90% HDI.
- **e** — individual-level mean directions: per-track posterior KDEs plus
  each animal's observed circular-mean heading.
- **f** — individual-level concentration: per-track posterior mean
  resultant length (A(kappa)) with 90% HDI, paired within animal
  (house jitter, seed 123, sd 0.15).

c–f come from `zebra_posthoc.summary_stats` — the same path the
`zebra_escape.ipynb` notebook uses, so the composite and the notebook
figure cannot disagree on the numbers.

## Generate

From the repository root, with Python 3.12+:

```bash
python -m pip install -e '.[figure]'
python notebooks/zebra_publication_figure.py --download --font-dir /path/to/arial-fonts
```

Arial regular and bold must be installed or provided with `--font-dir`;
the script refuses a silent font substitution. An alternative family is
possible with `--font-family 'Liberation Sans'` (what CI renders); the
provenance JSON records it. Font files are not redistributed, and all
lettering is outlined to paths in the SVG/PDF. CairoSVG requires the
Cairo system library.

The first run fetches 48 pinned files (about 488 MB) from
`jgraving/unwrap-data` revision
`86c41b5f43eb61191405b9bc85baf730a492a06f` (the zebra-map-data
merge; the zebra fit blobs in it are byte-identical to the beetle/locust
figures' pin `31eb4bdb…`): the fit cache (`zebra_escape_fit.nc` +
metadata), the block table, the mosaic manifest and eight crop tiles, the
18 position parquets and the 18 raw-bearing parquets of `observation088`.
SHA-256 checksums are verified before reading; existing files are never
overwritten. No fitting, sampling, or notebook execution happens.

To use an existing data checkout instead:

```bash
python notebooks/zebra_publication_figure.py --data-root /path/to/unwrap-data --font-dir /path/to/arial-fonts
```

The outputs default to `assets/zebra-publication/` (committed for review):

| Output | Content |
| --- | --- |
| `zebra_publication.svg` | Vector figure, lettering outlined, four raster embeds |
| `zebra_publication.pdf` | 900 × 1080 pt composite with the same four JPEGs, transforms and clips as the SVG |
| `zebra_publication.png` | 1800 × 2160 px preview rendered from the PDF |
| `zebra_publication.html` | Self-contained page with the caption |
| `zebra_publication.json` | Provenance: data/code revisions, hashes, fonts, packages, fit diagnostics, layout constants, and every summary number below |

### Companion styling

Use `--style companion` for the typography and lighter plotting guides
used across the locust and beetle figures:

```bash
python notebooks/zebra_publication_figure.py --style companion --font-dir /path/to/arial-fonts
```

The companion style uses smaller panel letters, bold row-aligned
headings, a frameless Pre/Post key, and a single-column map key.
The polar panels use lighter guides and show geographic compass bearings
with N, E, S, and W. The polar grid rings are unlabeled. The pairing lines
and map callouts use lighter strokes.
Both styles use the same layout geometry, artwork, data, and cached summaries.
The JSON records the style and, for the companion, the plotted compass
bearings. By default the companion files are written to
`assets/zebra-companion/`, and `--style published` remains the default
for reproducing the reference composite.

[Preview the companion style in Arial](../assets/zebra-companion/zebra_companion_preview.jpg).

### Group-model panels (`--style group`)

`--style group` keeps panel a (map, insets, scale bar, north arrow),
shrinks the photo (b) and replaces the old panels c–f with the step-level
group models of `zebra_escape.ipynb`, pooled over the four flights (5 m
spatial steps with tracking glitches masked by `zebra_preprocess.mask_glitches`,
time-aligned group features; every concentration predictor, focal speed (with
its square), neighbors' speed, neighbor distance and neighbor alignment, has
an approach interaction and a per-zebra slope):

- c: the causal diagram (`zebra_plots.draw_dag`). Speed and neighbor
  distance (the geometric-mean distance to the tracked group mates) are
  common causes of neighbor alignment and of how closely a zebra follows the
  group, so the models adjust for both. Focal speed and neighbor speed share a
  shaded box, which takes their common arrows, and are joined by a dashed
  double-headed edge (shared causes, not one driving the other): the data
  cannot separate them, so f moves them as one mediator. All arrows are black. In the group
  style each node carries a small vector icon (`zebra_plots._dag_icon`), and
  the response, heading concentration, is blue as in d.
- d: four rows over flight 088, in minutes from the approach
  (`zebra_preprocess.flight_time_series`, `zebra_plots.draw_time_series`):
  speed and neighbor distance of each individual, neighbor alignment of each
  individual's 5 nearest neighbors (`neighbor_k`; display only, the models
  use the leave-one-out alignment; thick, all tracked individuals),
  and heading alignment in blue: the mean cosine of relative headings
  (heading minus the neighbor direction; 1 when every step follows the
  neighbors, 0 when unrelated, negative when they point away) of 5 m steps started every second, weighted
  by steps per second (as the spatial steps weight them), over centred
  30 s windows, per individual (thin) and pooled (thick)
  (`zebra_preprocess.following_samples`). For illustration only: the
  models use the spatial step table.
- e: model comparison by PSIS leave-one-individual-out cross-validation
  (`zebra_posthoc.loio_comparison`): ELPD difference from the best model
  ± 1 SE of the paired difference, for "Approach only", "+ Focal speed",
  "+ Neighbor speed", "+ Neighbor distance" and "+ Neighbor alignment", each adding one
  predictor (`zebra_plots.MODEL_LABELS`; the model keys and fit caches keep
  their names).
- f: contributions to the approach's effect on the predictive density at
  the neighbor direction for a new individual: total, direct and indirect
  (speed, neighbor distance and neighbor alignment together), with the indirect part attributed to
  speed, neighbor distance and neighbor alignment (causal Shapley values,
  Heskes et al. 2020: the mediators move as one block from the same observed
  post-approach steps, and within the block the unmoved mediators come from
  matched pre-approach steps; an attribution, not path-specific effects;
  `zebra_posthoc.approach_decomposition`, drawn by
  `zebra_plots.draw_decomposition`). Blue bars raise the density and red
  ones lower it (seaborn's colorblind palette, as the orange and pink), each
  label has the colour of its bar, and the total effect sits under a rule,
  like the total of an invoice. The standardized log-κ coefficients
  moved to the supplement (`zebra_plots.plot_kappa_effects`,
  `assets/zebra-group/zebra_kappa_effects.png`).
- g, h, i: population predictive density at the neighbor direction, averaged
  over ±15° (`DENSITY_HALF_WIDTH`), in the order of d and f: against speed
  (own and neighbors' speed set together, from 0.03 m/s, log axis;
  `zebra_posthoc.speed_density_curves`), neighbor distance (log axis;
  `zebra_posthoc.predictor_density_curves`) and neighbor alignment
  (`zebra_posthoc.approach_effects`),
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
  (`zebra_plots.plot_density_curves_supplement`,
  `assets/zebra-group/zebra_density_curves.png`); two predictors together,
  one curve per level of the other (`zebra_posthoc.joint_density_curves`,
  `zebra_plots.plot_joint_density_curves`,
  `assets/zebra-group/zebra_joint_density.png`); the compass-bearing
  directions and per-zebra curves, the LOIO table, the posterior predictive
  checks and the same summary for every flight
  (`zebra_plots.plot_group_summary`, `plot_loo_comparison`, `plot_ppc`,
  `plot_group_summary_by_flight`).

The map is lighter than the published artwork (`G_MAP`): the mosaic is
desaturated and darkened slightly so the tracks read first, non-focal
tracks are fainter, and the focal arrows are finer and every 8 m.
The map key and the key at the bottom both read Pre-approach /
Post-approach, with no title. The data hold only the approach frame,
not where the approach came from, so the map does not mark it.

The fits are the `zebra_masked5m_M0..M4` caches (SHA-256 pinned in
`GROUP_FIT_HASHES`), in `jgraving/unwrap-data`: M0–M2 at `GROUP_FIT_REVISION`
(a83c354, jgraving/unwrap-data#26), and M3 ("+ neighbor speed", fitted later
with the same spec and seed) and M4 ("Approach only", the baseline, fitted
after it) at `GROUP_FIT_M3_REVISION`. Pass a local copy with `--group-fit-dir`.
Each fit must pass the notebook gates (0 divergences, R-hat ≤ 1.01 and
ESS ≥ 400 with circular diagnostics on angular parameters) before the
figure is drawn.

```bash
python notebooks/zebra_publication_figure.py --style group \
    --group-fit-dir /path/to/fit_cache --font-dir /path/to/arial-fonts
```

The summaries computed from the fits (the LOIO table, the density curves,
the approach summaries, the decomposition) are kept in
`.cache/zebra-figure/summaries` (`--cache-dir`; `notebooks/zebra_summary_cache.py`).
Each is stored under the hashes of the fits, the step table and the source of
the modules that compute it, with its arguments and the library versions, so
it is computed again when any of those change and read back when only the
drawing code does (about 1.5 minutes instead of 6). `--no-cache` computes
everything. With JAX installed (`pip install "unwrap-circular[jax]"`, or `jax[cuda12]`
for a GPU) the LOIO table and the decomposition run in JAX; the NumPy
versions give the same numbers to rounding error, more slowly.

Outputs go to `assets/zebra-group-publication/`. The JSON adds the gates,
the PSIS-LOIO table, the relative mean directions, the log-κ effects,
the MRL and predictive-density curves, the density difference, the κ
ratio and the observed density bins.

## Fit and data

- Fit: hierarchical von Mises GLM on the 5,417 block-averaged headings
  (3,222 pre / 2,195 post) of the 18 tracked `observation088` zebra;
  4 chains × 1,000 draws, tune 2,000, `target_accept` 0.8, seed 42
  (recorded in the fit metadata), **zero divergent transitions**.
- Pinned-cache diagnostics recomputed with ArviZ: maximum rank-
  normalized R-hat 1.004215, minimum bulk ESS 1351.49, minimum tail ESS
  1886.37 (ArviZ 1.3.0; recorded per variable in the provenance JSON).
  The notebook's `circular_summary` gate
  (`ess_bulk < 400 | r_hat > 1.01`) returns zero flagged rows; the
  generator rejects the fit otherwise.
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
  passed as `draw_escape_map`'s `decimate_m`; one meter is 2.26 pt at
  the panel's 0.4430 m/pt, and the published composite flattens its own
  trajectories into the ~640-px-wide raster, so no finer detail is
  carried). The 18 tracks cover ~48.4 km of travel, and 1 m of vertices
  keeps the map layers at ~48k vector segments -- the size at which the
  SVG backend (one element per collection segment) stays in the house
  artwork range. The heading arrows (every 5 m) are computed from the
  full-resolution trajectory exactly as in the map section of `zebra_escape.ipynb`.
  Their printed length is 21.01 pt, with a 9.11 pt-wide head and a 1.06 pt
  outline, as measured in the reference PDF. The legend triangles and
  the 57.72 pt north arrow also follow the reference dimensions.
- The pre/post arrow split on the map uses the per-frame `pre_scare`
  flag of `load_zebra_bearings_raw()`, exactly as the map section of `zebra_escape.ipynb`
  does: it flips at frame **53,902** for all 18 `observation088` tracks.
  `scare_frames.csv` lists `observation088` later (frame 72,703); the
  discrepancy is recorded in the provenance and left as published.

## Inset anchor frames

The published figure's callout cones are a presentation choice: their
apexes are not recoverable from the data by any sampling or turn-rate
rule. Comparing apexes fitted from the published composite against the
focal track (`observation088-5`, keypoint 0) gives:

| Callout | Anchor frame | Distance to fitted apex | 0.5 s window circular-mean bearing |
| --- | --- | --- | --- |
| pre (orange) | 17,623 | ~7.8 m | 93.2° (instantaneous 102.3°) |
| post (purple) | 80,780 | ~5 m (path bend) | 214.1° (instantaneous 215.3°) |

The paper's hand-drawn cone lines deviate 2.5-4° from the exact
tangents from the anchor positions to the inset disc; the generator
draws the exact tangents. The inset arrows follow the visible animals in
the rotated photographs.
The provenance records the measured compass bearings separately.

The 09.32.58 drone crop is the orange pre-stimulus inset. Its 208.78 pt
square rotates 90° counterclockwise about (115.04, 331.45) pt, behind a
65.25 pt radius mask. The 09.35.58 crop is the purple post-stimulus inset.
Its 214.90 pt square rotates 45° counterclockwise about (115.04, 743.02)
pt, behind a 67.16 pt radius mask. Both JPEGs retain the author's original
160 × 160 pixels. The rings, arrows and cone lines remain vector.

## Baseline numbers (from the pinned fit)

Directions are reported in degrees on the figure's polar-axis scale
(zero at the top, clockwise) -- the scale the panel c–e loops and
markers are drawn on. The house notebook's figure uses the same axis
(`set_theta_direction(-1)` over the model's angles) and the paper's
45°-step tick labels run clockwise from north, so the on-axis readings
below are what the published panels display. An on-axis reading is not
the geographic compass bearing of the fitted direction (that would be
(90° − model angle) mod 360°); the trajectory arrows in panel a use
true compass bearings from the per-frame data.

- Group mean direction (on-axis): **104.5° pre → 232.0° post**
  (posterior mean of the equally weighted per-track means).
- Neighbor alignment (resultant length): **0.934 [0.909, 0.955] pre**,
  **0.912 [0.876, 0.944] post**.
- Observed headings in the fitted table: **3,222 pre / 2,195 post** of
  5,417.
- Paired per-animal turn (circular mean, on-axis, of the per-track
  post-minus-pre observed-mean directions): **130.9°**.
- Inset anchor bearings (true compass, from the bearing data):
  **93.2° pre (frame 17,623), 214.1° post (frame 80,780)**.
- Per-track values (empirical mean directions, concentration means and
  HDIs for all 18 animals) are in the provenance JSON.

## Tests

`tests/test_zebra_publication_figure.py` is hermetic (no data download,
no licensed fonts): synthetic-fit statistics cross-checked against
direct circular computations and 2π-wrap invariance, a double-render
SHA-256 determinism + no-`<text>` check of the vector export with DejaVu
Sans, the `prepare_inputs` tamper/refusal behavior, the committed-asset
manifest, a pixel-mismatch rejection test, and an end-to-end comparison
of the final photo and inset JPEG streams, signed placement matrices and
rendered image patches against the author's reference.

`tests/test_zebra_summary_cache.py` covers the summary cache (what makes it
compute again), and `tests/test_zebra_decomposition_jax.py` compares the JAX
and NumPy decompositions.

`tests/test_zebra_map.py` covers the `draw_escape_map` extraction itself
(the refactor keeps `plot_escape_map` a thin wrapper and
`_finish_escape_map` gained `scale_bar`/`compass`/`legend_loc`/
`tight_layout`/`legend_anchor`/`fancybox`/`framealpha` switches with the
standalone defaults preserved; all 16 pre-existing tests pass).

CI (`.github/workflows/zebra-figure.yml`) runs the hermetic figure and
map tests on relevant pull requests. Run the workflow manually to
download the pinned data once, render twice with Liberation Sans, and
compare both output directories. The committed snapshots use Arial.
The PDF export removes the Cairo creation timestamp. The provenance JSON
records the SHA-256 of each graphical export.
