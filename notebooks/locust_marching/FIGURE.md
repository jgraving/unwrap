# Reproduce the locust density–order figure

The page is 750 × 560 points. Panels a–e use the original manuscript
artwork (photographs, renderings and the vector stimulus schematics), cut
into pieces that are each moved and scaled as a whole
(`artwork_placements` in `figures.py`), so panel d's calibrated 10 cm scale
bar keeps its length relative to its photograph. The photographs share one
row, the density and order levels run from low to high, and the lettering is
set again around them. Panels f–h are redrawn from the numerical inputs; the
blue (order included) and orange (order left out) of f and g have a key.

The current styling uses 16-point panel letters, bold 11-point titles,
9-point statistical labels, thin left/bottom axes, and legends without
frames. Prediction lines are 1.5 points with 0.16-alpha bands. Borders in
d and e are light grey. The density units in e and h use the same compact
typography: ordinary Arial parentheses, a two-thirds size exponent, and a
baseline rise of 2.626465/11 em. No extensible mathematical parentheses or
extra-high superscripts are used.

Arial and the original red/purple, brown/green, and blue/orange palettes are
retained. Statistical curves, bands, axes, schematics, and typography remain
vector. PDF export restores the checked-in high-resolution JPEG image
objects from the author's Keynote export, with interpolation settings,
without changing pixel dimensions. PNG previews are
rendered from that PDF at 3000 × 2240.
The source scale-label backing/mask retains its original raster content. No generated imagery or screenshots of
statistical panels are used. The faithful reproduction baseline is retained
at commit `fb1ad2d60e58facca79c16d597d0d9fbc2b1a9f8`.

## Generate

From the repository root, with Python 3.12+:

```bash
python -m pip install -e '.[figure]'
python notebooks/locust_marching/figures.py --download --font-dir /path/to/arial-fonts
```

Arial regular and bold must be installed or provided with `--font-dir`.
The script refuses a silent font substitution. An explicit alternative is
possible with `--font-family 'Liberation Sans'`; provenance records it.
That override affects redrawn labels; source artwork retains its original
outlined typography.
Font files are not redistributed. SVG/PDF lettering is outlined to preserve
the selected face on other computers. CairoSVG requires the Cairo system
library.

The first run fetches only `locust_density_hier.nc` and its metadata (about
29 MB) from `jgraving/unwrap-data` revision
`32388a4fa045701b67115cdfa6e4fb2dfca3da42`. SHA-256 checksums are verified
before reading. Subsequent runs work offline. Existing files are never
overwritten by a download. No fitting, notebook execution, or full tracking
download is required. The cache has four chains × 1,000 retained draws and
zero divergent transitions; the command rejects divergent caches.
On the eight fixed effects plus the concentration-offset scale, the pinned
cache has maximum rank-normalized R-hat 1.008955, minimum bulk ESS 729.66,
and minimum tail ESS 1150.57 (ArviZ 1.3.1). These are checks of the existing
fit, not a newly sampled fit.

To use an existing data checkout:

```bash
python notebooks/locust_marching/figures.py --data-root /path/to/unwrap-data --font-dir /path/to/arial-fonts
```

The default output is the ignored `figures/locust-density/` directory.
The review snapshot in this PR is regenerated with:

```bash
python notebooks/locust_marching/figures.py --download --font-dir /path/to/arial-fonts --output-dir assets/locust-density-publication
```

| Output | Content |
| --- | --- |
| `locust_density_publication.svg` | Vector figure with embedded original JPEG streams |
| `locust_density_publication.pdf` | Manuscript export with vector statistics and original raster photos |
| `locust_density_publication.png` | 3,000-pixel review preview rendered from the PDF |
| `locust_density_publication.html` | Self-contained review page and full caption |
| `locust_density_publication.json` | Input, source, font and output hashes; versions; numeric summaries |

SVG output is deterministic for identical code, fonts, inputs, and environment.
PDF creation metadata may differ. The JSON records the git revision and actual
source hashes, so uncommitted changes remain identifiable. Preserve and pin
the recorded package versions to reproduce a rendering environment exactly.

## Source images

Seven **native rasters** back panels a–e. The framing and PDF object numbers
come from page 1 of `figures/locust_density_order_figure.pdf` in
the manuscript repository, revision `9bef710eb44fd8d20a61a7119a12e4933d02ce6d`
(SHA-256 `48609fdc9185e20227ae0b1c20dd377301d5aa962c7d57078ef1bf5873d0bf21`),
whose checked-in JPEG streams were originally 144–216 effective dpi. The
files now carry the higher-resolution pixels of the author's Keynote export
of the same figure (SHA-256
`4b953238e985098c1d87c82e7ce6c8f25de6374aefc528900a4ee1cd6e471bf2`): each
raster is resized to at most 400 effective pixels per display point, never
above native, encoded at JPEG quality 88 without its ICC profile (the source
profiles are sRGB-family; measured per-channel bias before dropping them is
below 0.5/255). Inside `original_panels.svg` each replacement image keeps
its ancestor transforms and clipping byte-identical and carries a per-image
`transform="scale(...)"` equal to the manuscript/stored pixel ratio, so
every display box — panel d's calibrated 10 cm scale bar included — stays
exactly as published. Dimensions, policy, and checksums for both
resolutions are in
[`assets/locust_density_order/images.json`](assets/locust_density_order/images.json).
The JPEG files are checked in, so normal generation does not need access to
either source PDF. `original_panels.svg` additionally preserves
the original a–e artwork and all PDF clipping/image transforms, rather than
inventing new image crops.

To repeat the resolution upgrade after a fresh extraction (PyMuPDF is
needed only for these optional preparation steps):

```bash
python -m pip install 'pymupdf>=1.26.6,<2'
python notebooks/locust_marching/figure_images.py --export-pdf /path/to/locust_density_order_figure.pdf
```

`notebooks/locust_marching/figure_refresh.py` re-applies the same upgrade
automatically after every artwork re-extraction, so the high-resolution
payloads survive a refresh deterministically.

The preparation command removes the old f–h statistical drawings while
keeping their panel letters/titles, and removes the old unit line. It
exports the retained source artwork as SVG paths and
images. A pixel comparison at two pixels per point verifies **zero changes**
throughout a–e, excluding only the unit line being replaced. The scale bar
keeps its original endpoints, 139.509506 to 163.978531 PDF points, alongside
the unmodified photo transform and 10 cm label. This avoids recalibrating a
scale bar after changing an image crop.

The baseline asset stays unchanged by styling. The renderer parses a copy,
shrinks only the identified panel-letter glyphs, replaces f–h title glyphs
with bold typesetting of the same wording, and lightens only the d/e frame
strokes. Targeted structure checks guard against editing unexpected paths.
Every source image attribute and ancestor transform/clipping attribute,
and every scale-bar path attribute, is checked for equality before and after
this presentation pass. Source-preparation pixel comparisons refer to the
preserved baseline, before these deliberate typographic/frame edits.

To repeat the extraction from a local copy of the **pinned** source PDF
(PyMuPDF is needed only for this optional preparation step):

```bash
python -m pip install 'pymupdf>=1.24,<2'
python notebooks/locust_marching/figure_assets.py --pdf /path/to/locust_density_order_figure.pdf
```

The command validates the source checksum and extracts image streams
without resampling. Photo credit follows the manuscript: Centre for the Advanced Study
of Collective Behaviour, used with permission. No broader licence is
inferred from extraction; keep the credit with the figure.

## What the statistical panels show

**f — Model comparison.** Five specifications of the step-level hierarchical
model are compared by **PSIS leave-one-individual-out** over 444 individuals.
The input is `assets/locust_density_order/psis_loio_selection.json`, which
`notebooks/locust_marching/figure_loio_selection.py` parses from the notebook's saved
output. It records, for each specification, the ELPD, the difference from
the best model with its paired SE, the maximum Pareto k and the number of
individuals with k > 0.7. Bars are ±1 SE. See "Model selection (panel f)"
below.

**g — Individual variation.** For each of the five fits that panel f scores,
points and bars show the posterior mean and 90% highest-density interval of
the standard deviation of the individual concentration intercepts
(`kappa_1|animal_id_sigma`, on the pre-softplus scale). Rows, symbols and
colours follow panel f, so g has no row labels. The input is
`assets/locust_density_order/individual_sd.json`. Each individual experienced
one combination of density and order, so the stimulus effects are estimated
between individuals: a model without order has to treat the effect of order
as variation between individuals. See "Individual variation (panel g)" below.

**h — Density in the march direction.** Reference predictions set the
individual concentration offset to zero. They do not average fitted offsets
or integrate over a new individual's offset. The curves show
`exp(mean(log f(0)))`, with 90% HDIs formed on log density then exponentiated,
matching the notebook's intended geometric summary. The label explicitly
uses density per radian. This quantity is neither a probability nor an
ELPD score; the dashed uniform reference is `1/(2*pi)`. Curves show uncertainty
in the reference prediction, rather than the spread of individual headings.

**i — Individual-level prediction.** Panel f sums one held-out score per
individual. Panel i shows those terms for two of its models: the ELPD of each
individual under Order minus that under Intercept-only, against the order it
experienced. Points use the colours of f and g, by which model predicts the
individual better; diamonds are means ±1 SE per order level, and open points
have Pareto k > 0.7 in either model. The input is
`assets/locust_density_order/psis_loio_individuals.json`, written by
`notebooks/locust_marching/figure_loio_individuals.py`, which checks that the
scores add up to panel f's totals.

## Correcting prediction coordinates

The current notebook explicitly warns that its manual helpers subtract
training means from **already uncentred** stored Bambi coefficients, then
form an interaction from centred marginal predictors. That changes the
fitted surface. The new generator corrects this reconstruction: it uses the
stored intercept with the original scaled main effects and their product.
The scientific fit, priors, and sampling settings are untouched.

This follows the fitted Bambi 0.21 implementation: its backend subtracts
`mean(design columns) @ slopes` from the sampled intercept when exporting
the posterior. To evaluate its centred PyMC graph again,
`Model._re_center_intercept` adds that factor back. Consequently, predictions
from the exported coefficients use the **original** design columns.
`tests/test_locust_marching_figures.py` verifies this against both components
of a built Bambi/PyMC graph, without sampling, using an unbalanced design
where the interaction mean differs from the product of marginal means.
It evaluates the actual mean and softplus links, bypassing the
known Bambi von Mises prediction special case.

This correction affects the new publication curves. The existing notebook
helpers, notebook prose, and saved notebook outputs are preserved in this PR.
Their broader prediction/PPC correction and rebake remain separate work.
Do not interpret a visual difference from the manuscript's old curves as a
new fit or a change in the model specification.

## Validation

```bash
python -m pytest tests/test_locust_marching_figures.py -q
```

Checks cover the Bambi/PyMC graph comparison, stable density against SciPy,
HDIs against ArviZ, periodicity, dimension order, the analytic uniform case,
input integrity, original image hashes, deterministic SVG generation, and
SVG/PDF export, unique composed SVG IDs, and the checksum of the preserved
a–e artwork. The presentation check verifies photo geometry and calibrated
scale-bar preservation. Source preparation also verifies pixel preservation
of the original baseline panels. Review the PNG and an independently rendered PDF at
intended manuscript size. This PDF contains the source photographs and the
original scale-label backing/mask; statistical content remains vector.

## Source image fidelity

`notebooks/assets/locust_density_order/reference.pdf` is the checksum-pinned
original figure from the manuscript repository at the revision above. It allows offline
comparison of typography, crops, interpolation and the originally embedded
low-resolution image streams; the virtual swarm embedded in that original was
445 × 445 pixels at 144 effective dpi.

The figure now uses the author's Keynote export of the same page as its
raster source (see "Source images"): every photo and rendering has a
higher-resolution native source, stored at up to 400 effective dpi, while
panel crops, placements, the calibrated scale bar and the 10 cm label remain
exactly as in the original.

The workflow `Locust figure fidelity` (on pull requests and pushes to
`main` that touch this figure) runs `figure_refresh.py` twice, checks that
the SVG comes out the same both times, and runs the scientific/export tests. All changes in this pass concern typography
and image export; saved numerical summaries and sampling specifications are unchanged.

## Model selection (panel f)

`notebooks/locust_marching/locust_marching.ipynb` fits the five specifications in Bambi
(nutpie, low-rank mass matrix, 4 chains × 1000 draws after 2000 tuning
steps, seed 123) and stops unless every free parameter of every fit has
R-hat ≤ 1.01, bulk and tail ESS ≥ 400 and there are 0 divergences. It then
runs `unwrap.inference.loo_group_marginal` on each fit: each held-out
individual's concentration random intercept is integrated over N(0, σ²)
by adaptive quadrature around each draw's and individual's mode, and PSIS
reweights the full-data posterior. Individuals with Pareto k > 0.7 have unreliable PSIS scores.
Their number is reported for each specification. Treat those individuals'
estimates with caution, and refit without such an individual if its score
matters to a conclusion.

```bash
python notebooks/locust_marching/figure_loio_selection.py
```

## Individual variation (panel g)

`notebooks/locust_marching/figure_individual_sd.py` reads the five cached candidate fits
of the notebook (`fit_cache/locust_density_hier_*.nc` in
`jgraving/unwrap-data`, the fits that panel f scores), checks each file
against the SHA-256 in its metadata, rejects a fit with divergences, and
writes the posterior mean and 90% HDI of `kappa_1|animal_id_sigma` for each
specification. The asset records the data revision, each fit's checksum and
sampler settings, and `variance_explained`, the share of the Intercept-only
model's between-individual variance that a specification's predictors
account for (`1 - E[sigma^2] / E[sigma^2 of Intercept-only]`; the fits are
separate, so that ratio has no joint interval). Nothing is sampled, and the
figure script itself reads only the small JSON asset.

```bash
python notebooks/locust_marching/figure_individual_sd.py --data-root /path/to/unwrap-data
```

The standard deviation is on the scale of the concentration predictor, before
softplus. Compare the specifications with one another on that scale. The
values are not differences in `kappa`.
