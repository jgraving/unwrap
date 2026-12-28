# Reproduce the beetle publication figure

The six-panel figure combines the original arena and floodlight illustrations with newly
rendered statistical panels. Panel a composes matched light-off and light-on
arenas from the original SVG artwork at the same scale, with the floodlight
beside the light-on arena. Dispersed grey exits contrast with gold exits
clustered toward the lamp. Four illustrative light-on bearings span offsets
of −40°, −12°, +13°, and +40° from its nominal bearing; they are not observed
bearings or fitted draws. Both treatments use thicker, round-ended paths
(3.4 source units, about 1.43 points in the exported figure).

The light-on paths are gentle cubic curves that connect to each beetle's
revised position. Each of the four original beetle views is used once.
The legs retain the original pose-specific silhouettes and their attachment
to the body, including the compact bends and occluded far-side limbs.
Small edits in each source pose turn reflected front feet toward the ground
and place hind-foot contacts on the ball shoulders.
The abdomens overlap the upper ball surfaces. Bodies are drawn over the
leg roots, while the hind feet contact the balls. The original grey fill
and dark green outlines keep the illustration consistent between treatments.
Uniform transforms preserve the ball and body shapes. Slight depth scaling
and back-to-front drawing order keep them visually grounded. The lamp and
exit positions share the same elliptical projection. Each vector copy
receives unique IDs. All placement, path construction, and recolouring are in
`figures.py`; no manually edited or generated illustration is needed.

The figure retains Arial and the existing grey/gold palette
(`#9e9e9e` / `#f4a300`), with concise panel headings centred over the plotting
areas. Panels c–g run horizontally: values on the x-axis with the
measurement label beneath, and the categories (Off/On, On − off, or
Treatment/No treatment) as rows on the y-axis, Off above On.
The polar plot has light crosshairs and N/E/S/W labels. A condition legend
sits above the plot, while a separate key beside it distinguishes the
population-level mean curves from the individual-level mean points.
White space separates the two rows. The bottom row needs less height
than the former vertical panels, so the figure is 7.2 × 4.3 inches; the top
row keeps its earlier placement (`_top` converts its 4.8-inch layout).
The statistical panels have ticked axes with only zero and uniform reference
lines. Explanatory details live in the caption. The statistical
estimands and 90% highest-density intervals match `plots.py`.

A rendered review snapshot (SVG, PDF, PNG, HTML, and provenance) is checked in
under [`assets/beetle_light_pollution/`](../../assets/beetle_light_pollution/). Regenerate
that snapshot with `--output-dir assets/beetle_light_pollution`.

## Generate

From the repository root, in a Python 3.12+ environment:

```bash
python -m pip install -e '.[figure]'
python notebooks/beetle_light_pollution/figures.py --download
```

The command downloads only the raw beetle table from `jgraving/unwrap-data`
revision `31eb4bdb4a0fe9a0c0bd20df7f101dbd884a8dcc`, and the treatment fit,
its metadata and the per-beetle LOIO tables from `jgraving/unwrap-fits` at
`figures.FITS_REVISION` (about 4 MB in all). It verifies every SHA-256
checksum before reading them. It does not sample or execute the notebook.
Subsequent runs work offline. Existing files are never replaced by a download.

To use an existing copy of that data revision:

```bash
python notebooks/beetle_light_pollution/figures.py --data-root /path/to/beetle-inputs
```

(a directory holding those files at their repository paths).

Arial regular and bold must be installed, or supplied locally:

```bash
python notebooks/beetle_light_pollution/figures.py --download --font-dir /path/to/arial-fonts
```

Fonts are not distributed with the repository. Missing Arial is an error,
so exports cannot silently change the paper's typeface. An intentional
alternative is possible with `--font-family 'Liberation Sans'`; that choice
is recorded in the provenance file. Text is converted to vector outlines
in SVG and PDF, preserving the chosen typeface on other computers.
CairoSVG also requires the Cairo system library (see its installation
instructions if your platform does not already provide it).

The same script draws the paper's supplementary posterior predictive
check, `beetle_ppc_OFF_ON.pdf`, with `plots.plot_ppc` on the pinned
treatment fit (`beetles_light_fit` in `jgraving/unwrap-fits` at
`fit.FITS_PIN_REVISION`; the model is built from
`models.treatment_model` and never fitted). `--data-root` holds the
observations and the fit at their repository paths:

```bash
python notebooks/beetle_light_pollution/figures.py supplements \
    --data-root /path/to/beetle-inputs --font-dir /path/to/arial-fonts \
    --output-dir figures/beetles
```

`tools/reproduce_paper.py` runs both, as the targets
`beetle-light-pollution` and `beetle-light-pollution-supplements`.

## Outputs

By default, outputs go to the gitignored `figures/beetles/` directory.
Choose another directory with `--output-dir`.

| File | Purpose |
| --- | --- |
| `beetles_publication.svg` | Complete vector figure, including arena artwork |
| `beetles_publication.pdf` | Vector manuscript export, same layout as SVG |
| `beetles_publication.png` | 1800-pixel review preview |
| `beetles_publication.html` | Self-contained figure and caption for browser review |
| `beetles_publication.json` | Input/source/font/output hashes, package versions, numerical summaries |
| `beetles_density_supplement.svg` / `.pdf` / `.png` | Supplementary figure: predictive density at the lamp bearing |

The SVG is deterministic for the same inputs, code, fonts, and rendering
environment. The PDF may contain renderer creation metadata, so scientific
and visual reproducibility does not imply identical PDF bytes. The JSON
records the git revision **and hashes of the actual source files**, including
uncommitted changes, plus the installed dependency versions. For exact
environment replication, preserve the JSON and pin those versions.

## What each panel means

- **a:** Matched light-off and light-on schematics show the two conditions
  experienced by the same ten beetles. The original arena and beetle artwork
  is reused, with light-on exits clustered toward the lamp. Exit paths and
  beetle positions are illustrative, not observed trajectories or fitted draws.
  Each beetle has ten trials per condition; four light-on bearings are missing.
- **b:** The population's predictive heading density in each condition:
  averaged over the variation between beetles, with direction and concentration
  offsets drawn from their fitted population distributions (`posthoc.new_individual_density`;
  posterior mean line and pointwise 90% band). The selected model has no
  light-off population direction, so the light-off density is uniform, a flat
  ring; panel f is the evidence for that. Dots are **observed circular mean
  bearings per beetle**, as in the notebook, not fitted individual means. The
  legend labels these "Population" and "Individual".
- **c:** Population-level within-individual concentration, expressed as
  `I1(kappa) / I0(kappa)` after applying the softplus link to the fixed
  effects (a typical beetle, offsets at zero). Small points are each beetle's
  own value.
- **d:** Population-level between-individual concentration, expressed as a mean
  resultant length: `A(kappa_mu)` of the light-on offsets, and zero with the
  light off (no shared direction). The mean resultant length of the ten fitted
  beetles' directions (0.21 off, 0.95 on) is reported in the notebook, not
  drawn.
- **e:** Von Mises probability within the 157.5°–247.5° analysis sector,
  centred on the nominal south-southwest bearing (202.5°), for a typical
  beetle (population direction and concentration, offsets at zero). The
  uniform reference is 0.25; with the light off a typical beetle has no
  preferred direction, so its probability is exactly 0.25. Small points show
  each beetle's posterior mean probability, from its own fitted direction and
  concentration. The on-minus-off change is reported in the notebook; the
  figure no longer has a panel for it.
- **f:** LOIO comparison (`fit_cache/beetles_loio_*.csv` in unwrap-fits,
  written by `checks/exact_loio.py`) of four models: the selected model ("Pooled light-on only":
  each beetle has its own light-off direction, uniform at the population level, and
  light-on directions are pooled), the same model with the light-off
  directions pooled around a shared direction ("Pooled per treatment"), the
  additive-offsets model ("Pooled contrast") and a model with no light
  terms ("No treatment"). Pooled and unpooled refer to the mean directions
  only; concentrations are partially pooled in every model. Each beetle is held out whole and its exits are scored with all of
  its own terms integrated out: by PSIS from the pinned fits, and by an
  exact refit for the two beetles with Pareto k̂ above 0.7 (beetle 3 under
  pooled per treatment, 0.83, and beetle 6 under no treatment, 0.78). The axis is the
  paired ELPD difference from the best model, summed over the ten beetles,
  with bars of one standard error of the difference: pooled per treatment −8.5
  (4.4), pooled contrast −22.9 (7.5), no treatment −114.2 (30.1). The axis is
  broken so the no-treatment model fits without squashing the others
  (`broken_scale`). No beetle has Pareto k̂ above 0.7 under the selected
  model (the largest is 0.68, beetle 3).
- The key under c–e reads "Population" (filled point and bar) and
  "Individual" (small points).

Panels c–e show posterior means and 90% highest-density intervals, using the
same helper as the notebook. There are no new priors, sampling settings,
bootstrap estimates, or refits. The current pinned posterior has four chains
with 2,000 retained draws each and zero divergent transitions; the generator
refuses a cache with divergent transitions. A new fit/data revision requires
an explicit revision-and-checksum update and renewed scientific validation.

The HTML caption is suitable as a starting point for the manuscript caption.
It explicitly distinguishes observed means in b from fitted means in d,
and defines the population-level probability in e–f.

## Supplementary figure: density at the lamp bearing

`beetles_density_supplement` repeats panels e and f with the predictive
density at the 202.5° sector centre instead of the probability within
±45°. Density is per radian, so the uniform reference is 1/(2π) ≈ 0.159.
It uses the same draws, the same population and individual definitions,
and 90% highest-density intervals. From the pinned fit, the population
density rises from 0.09 to 0.63 per radian, with a mean increase of 0.53
(90% HDI −0.0002 to 1.07). The posterior probability of an increase is
0.91, compared with 0.92 for the sector probability. The notebook draws the
same panels with `plots.plot_floodlight_density`, and both use
`plots.floodlight_estimands`.

## Check against the original experiment

The original study is Foster et al. (2021),
[*Light pollution forces a change in dung beetle orientation behavior*](https://doi.org/10.1016/j.cub.2021.06.038).
Its Figure 1 caption describes an **upward sky view** with north at the top,
east on the left, south below, and west on the right. Figure 3 uses that same
convention. This is a reflected view of the sky, not the clockwise plan view
used by this figure and the beetle analysis notebook.

The authors' [bearing-analysis script](https://github.com/JJFosterLab/light-pollution/blob/2dadc3ab3034251e190b04fd9b3cce4cc618669a/Behaviour/LPHeadings-SecurityLightBergsig.R#L42-L54)
explicitly puts zero at the top and makes angles increase clockwise. Their
reported easterly heading of 74° also establishes the compass interpretation
of these values. The original `SecurityLightBergsig.txt` is byte-identical to
the pinned `unwrap-data` input (SHA-256 recorded above). Thus, the current
plot's north-up, east-right orientation is consistent with the bearing data;
it is not intended to reproduce the reflected sky photographs. The N/E/S/W
labels and light crosshairs follow this convention, which is also stated
in the caption.

**Lamp position versus analysis sector:** the original paper describes the
floodlight as south-southwest and reports a collective **beetle heading** of
210°. That statistic is not an independent measurement of the lamp azimuth.
The previous 225° (−135°) centre represented southwest. We replace it with
**202.5°**, the nominal compass bearing of south-southwest. This is an
explicit approximation from the directional description, **not a recovered
surveyed azimuth**. Neither the article nor the authors' bearing-analysis
script specifies an exact lamp azimuth. The archived Figshare image data
were also inspected, but the files inspected did not establish a compass
orientation for measuring the lamp independently. No pixel-derived bearing
is claimed.

[`study.json`](study.json) is the single setting shared by
the publication generator, Python notebook/helper, and R notebook/Quarto
twin. The icon and arc move together, and both probabilities are integrated
over that same sector. A surveyed bearing, if obtained, should replace this
approximation there and trigger regeneration. The caption and provenance
identify its basis. The statistical intervals condition on this centre;
they do not propagate uncertainty about the lamp position.

### Sector centre sensitivity

Using the **same pinned Python posterior**, with the 45° half-width fixed:

| Centre | Off probability | On probability | On − off | 90% HDI of difference |
| --- | ---: | ---: | ---: | ---: |
| 191.25° | 0.25 | 0.878 | 0.628 | 0.553 to 0.698 |
| **202.5° (nominal SSW)** | **0.25** | **0.930** | **0.680** | **0.644 to 0.719** |
| 213.75° | 0.25 | 0.927 | 0.677 | 0.636 to 0.716 |
| 225° (previous SW setting) | 0.25 | 0.868 | 0.618 | 0.541 to 0.695 |

A typical beetle's light-off probability is the uniform 0.25 at every centre,
because the treatment model has no light-off population direction.

191.25° and 213.75° bracket the conventional 22.5° compass sector for SSW;
they are a sensitivity range, **not a confidence interval for the lamp**.
The contrast stays clearly positive at every centre, so the conclusion does
not depend on the assumed centre within this range. Panels c–d and the posterior direction
curves are unchanged; only the marked sector and e–f estimates change.

Reproduce this table from the repository root after generating the figure:

```python
import sys
sys.path.insert(0, "notebooks")
import numpy as np
import xarray as xr
from beetle_light_pollution.figures import DATA_REVISION, FITS_REVISION, posterior_arrays
from unwrap.intervals import linear_hdi_mean

path = f".cache/beetle-figure/{DATA_REVISION}-{FITS_REVISION[:8]}/fit_cache/beetles_light_fit.nc"
with xr.open_dataset(path, group="posterior", engine="h5netcdf") as ds:
    post = ds.load()
for degrees in (191.25, 202.5, 213.75, 225):
    arrays = posterior_arrays(post, sector_center=np.deg2rad(degrees))
    print(degrees, arrays["mass"].mean(axis=1),
          linear_hdi_mean(arrays["difference"], hdi_prob=0.90))
```

## Notebook rebake handoff

Updated sources are `notebooks/beetle_light_pollution/beetle_light_pollution.ipynb`,
`notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb`, and the
generated `notebooks_r/beetle_light_pollution/beetle_light_pollution.qmd`. Only the changed Python plot
cells (zero-based 16–17) and R summary cell (19) have their stale outputs
and execution counts cleared. All other cells, outputs, model priors,
sampling specifications, and notebook metadata are preserved.

For the local rebake:

1. Pull this PR branch and use the existing study environments and data
   checkout. The sector change is post-processing; it does not require a
   refit. To reuse matching caches, set `UNWRAP_PY_FIT_CACHE=1` and
   `UNWRAP_PY_FIT_CACHE_DIR=/path/to/unwrap-data/fit_cache` for Python, and
   `UNWRAP_R_FIT_CACHE=1` and `UNWRAP_R_FIT_CACHE_DIR` to that same directory
   for R. Confirm cache hits for `beetles_light_fit` (Python) and `beetles_light_fit_r` (R); a cache
   miss follows the notebooks' existing refit behavior. Keep the full-budget
   settings, and report whether outputs came from a reused fit or a refit.
2. Execute and save both beetle notebooks. Preserve all model and sampling
   settings and check their diagnostic gates. If a gate fails, record it
   before changing any settings, following `AGENTS.md`.
3. Check that both use 202.5° ±45° and a uniform mass of 0.25. Compare the R
   summaries to its own fit; the numbers in the sensitivity table above
   come from the pinned Python fit. The plots now allow negative difference
   intervals instead of clipping them at zero.
4. Run `python tools/ipynb_to_qmd.py`, then
   `python tools/ipynb_to_qmd.py --check`. The `.ipynb` is the R source of
   truth; do not edit the generated `.qmd` separately.
5. Rebuild the publication exports with the command above. A different fit
   intentionally requires updating its pinned revision and checksums.

The revised publication figure was rebuilt from the saved Python fit.
Full notebook execution and R rendering are left for the local rebake;
they are not represented as completed checks in this PR.

## Exact LOIO tables

`checks/exact_loio.py` writes the per-beetle tables
(`beetles_loio_<model>.csv`) that panel f and the paper read: PSIS of the four
pinned fits, with an exact refit for every beetle whose Pareto k exceeds 0.7,
scored with its offsets integrated out. `fit.py --group-loo` writes the same
tables from PSIS alone. The exact version refits models, so run it on a compute
machine:

```sh
python notebooks/beetle_light_pollution/checks/exact_loio.py --out /path/to/output
```

## Validation

```bash
python -m pytest tests/test_beetle_light_pollution_figures.py
```

The tests cover circular boundary crossing, independent numerical
integration at the revised centre (including the R notebook's quadrature),
matched posterior contrasts, dimension ordering, an analytic uniform
distribution, negative difference intervals, data integrity, and vector
export. Review the generated PNG/PDF at manuscript size after visual changes.
