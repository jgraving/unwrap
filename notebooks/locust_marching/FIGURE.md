# Reproduce the locust density–order figure

The page is 750 × 560 points. Panels a–e use the original manuscript
artwork (photographs, renderings and the vector stimulus schematics), cut
into pieces that are each moved and scaled as a whole
(`artwork_placements` in `figures.py`), so panel d's calibrated 10 cm scale
bar keeps its length relative to its photograph. The photographs share one
row, the density and order levels run from low to high, and the lettering is
set again around them. Panels f–i are redrawn from the numerical inputs. Density is
red and order purple in every panel; models without order are gray.

The current styling uses 16-point panel letters, bold 11-point titles,
9-point statistical labels, thin left/bottom axes, and legends without
frames. Prediction lines are 1.5 points with 0.16-alpha bands. Borders in
d and e are light grey. The density units in e and h use the same compact
typography: ordinary Arial parentheses, a two-thirds size exponent, and a
baseline rise of 2.626465/11 em. No extensible mathematical parentheses or
extra-high superscripts are used.

Arial and the original red and purple stimulus palettes are retained. Statistical curves, bands, axes, schematics, and typography remain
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

The first run fetches only the Density × Order fit of the full model,
`locust_density_own_direction_t_densityxt_order_integrated.nc`, from
`jgraving/unwrap-fits` revision `5e3ea19309cd1986fc3c3be9081d6b81e261757c`.
Its SHA-256 checksum is verified before reading. Subsequent runs work
offline. Existing files are never overwritten by a download. No fitting,
notebook execution, or full tracking download is required. The fit has four
chains × 1,000 retained draws and no divergent transitions; the command
rejects divergent fits.

To use an existing checkout of that repository:

```bash
python notebooks/locust_marching/figures.py --data-root /path/to/unwrap-fits --font-dir /path/to/arial-fonts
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

Panels f–i come from the direction-agreement model
(`models.direction_agreement_model`), in which each individual has its own mean
direction: `direction_i ~ vonMises(mu, kappa_mu)` and `y_it ~
vonMises(direction_i, kappa_i)`. Panels f and g read
`assets/locust_density_order/direction_agreement.json`; h and i are computed from
the posterior of the density × order fit.

**f — Model comparison.** ELPD difference from the best of five models by
PSIS leave-one-individual-out over 454 individuals, with bars of ±1 standard
error of the paired difference.

**g — Individual-level prediction.** The terms of f's sums for two pairs of
models: each individual's ELPD under Order minus that under Intercept-only
(top) and under Density × Order minus that under Order (bottom), ranked. The
bottom plot shows what density adds once order is in the model, because density
matters mainly together with order. Both plots share one scale.

**h — Between individuals.** Posterior predictive density, at the marching
direction, of the individuals' mean directions (`mu`, `kappa_mu`), against
order (left) and density (right): posterior mean and 90% HDI.

**i — Within individuals.** The same for the headings of an individual whose
mean direction is `mu`, with its concentration offset at zero (`mu`, `kappa`).
The dashed line in h and i is the uniform density, `1/(2*pi)`, and each ring
is the whole predictive density at one point of the darkest curve.

## Validation

```bash
python -m pytest tests/test_locust_marching_figures.py -q
```

Checks cover the plotted densities against SciPy, the rings, the ranked scores,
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

## Model selection (panels f and g)

`fit.fit_direction_agreement` fits the full model with five sets of predictors
(nutpie, low-rank mass matrix, 4 chains × 3000 draws after 2000 tuning
steps, seed 123) and stops unless every parameter has R-hat ≤ 1.01 and bulk
and tail ESS ≥ 400. No divergences are allowed, except one each in the
density-only and intercept-only fits (`fit.ACCEPTED_DIVERGENCES`). `posthoc.direction_agreement_group_loo`
then scores each held-out individual: its mean direction integrates out
exactly, its concentration offset on a grid, and PSIS reweights the
full-data posterior. No individual has Pareto k > 0.7.

```bash
python notebooks/locust_marching/figure_direction_agreement.py --fits-root <dir>
```

`notebooks/locust_marching/figure_model_comparison.py` draws the supplementary
comparison of the full model with the two simpler ones, which have one
concentration between locusts for all stimuli or one for each order level.
