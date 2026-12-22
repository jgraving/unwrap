# Locust density–order source assets

Seven photo/rendering rasters for the author's manuscript figure. Each file
matches the image checked in at
`figures/locust_density_order_figure.pdf` in the manuscript repository (revision
`9bef710eb44fd8d20a61a7119a12e4933d02ce6d`) in content and placement, but
carries the higher-resolution pixels of the author's Keynote export of the
same figure (`locust_density_order_figure.pdf`, SHA-256 recorded in
`images.json`). These are source pixels, not rendered PDF page crops or
AI-generated replacements. `notebooks/locust_marching/figure_images.py` performs
the swap: each raster is resized to at most 400 effective pixels per display
point (never above native), encoded at JPEG quality 88, and re-anchored in
the SVG with a per-image scale transform so every display box, clip path and
ancestor transform stays exactly as published.

| File | PDF object | Export pixels | Stored pixels | Use |
| --- | ---: | ---: | --- | --- |
| `real_locust.jpeg` | 12 | 3840 × 2160 | 2179 × 1226 | Real focal locust |
| `virtual_locust_front.jpeg` | 14 | 1920 × 1080 | 866 × 487 | Virtual agent, anterior view |
| `virtual_locust_lateral.jpeg` | 13 | 1920 × 1080 | 1165 × 653 | Virtual agent, lateral view |
| `virtual_locust_rear.jpeg` | 15 | 1920 × 1080 | 863 × 485 | Virtual agent, posterior view |
| `vr_arena.jpeg` | 11 | 3840 × 1655 | 2233 × 962 | Panoramic VR apparatus |
| `real_swarm.jpeg` | 20 | 720 × 1080 | 720 × 1080 | Real swarm (native cap) |
| `virtual_swarm.jpeg` | 21 | 3840 × 3840 | 1235 × 1235 | Rendered virtual swarm |

The lateral and rear exports carry a few boundary rows the manuscript crops
omitted; both are cropped to the published framing before resizing.
`images.json` records the low- and high-resolution source PDF SHA-256s, the
resize policy, the manuscript payload hashes, and each stored image hash.
`reference.pdf` remains the checksum-pinned original for typography and crop
comparison; `notebooks/locust_marching/figure_refresh.py` re-extracts the artwork
from it and deterministically re-applies the high-resolution payloads.
`psis_loio_selection.json` is parsed from the Python notebook's saved
five-model PSIS leave-one-individual-out table by
`notebooks/locust_marching/figure_loio_selection.py`; it is not inferred from plotted
coordinates.
`own_direction.json` holds the numbers behind panels f and g: the
leave-one-individual-out scores of the five full-model fits, in which every
individual has its own mean direction, with each fit's sampling checks. It is
written by `notebooks/locust_marching/figure_own_direction.py`.
`individual_sd.json` holds the notebook's between-individual standard deviations
(posterior mean and 90% HDI of `kappa_1|animal_id_sigma` in each of the five
cached candidate fits), written by `notebooks/locust_marching/figure_individual_sd.py`
with the data revision and each fit's checksum.

`model_comparison.json` holds the held-out scores and the concentration of the
individuals' mean directions in the two simpler models of the supplementary
comparison, written by `notebooks/locust_marching/figure_model_comparison.py`.

Photo credit: Centre for the Advanced Study of Collective Behaviour. The
manuscript caption states used with permission; no additional redistribution
licence is inferred. Preserve the credit with the figure.

`original_panels.svg` preserves panels a–e at the original 750 × 525-point
page coordinates, including clipping paths, image transforms, the 10 cm
scale bar, lettering, and the complete vector schematic. Original f–h panel
letters and titles are also retained. Only the statistical drawings and the
old unit line were removed. Source preparation
checks that retained a–e pixels are unchanged, excluding the unit line.
The original scale-label backing and its transparency mask are retained.
`images.json` records the SVG hash and preservation result. The generator
rebuilds statistical panels f–h in code and inserts a correctly typeset unit.
The figure script works on a parsed copy of this asset: it cuts panels a–e
into pieces, moves and scales each piece as a whole, sets the lettering again
and lightens the d/e borders. Each image keeps its proportions, and the scale
bar moves with its photograph; the source asset itself is not rewritten.

To repeat extraction, see [the figure instructions](../../locust_marching/FIGURE.md).
