# Goldshtein bat figure materials

Shared materials for the bat homing figure pipeline:
`bat_sensory_homing/figure_core.py` (pinned inputs, artwork loading, font
resolution) and `bat_sensory_homing/figures.py` (the publication
composite renderer, written up in
[`assets/goldshtein-bats-layout-review/README.md`](../../../assets/goldshtein-bats-layout-review/README.md)).

The composite draws all eight flight maps from tracking data and a pinned
OpenStreetMap extract. The supporting materials are:

* `artwork.json` — verbatim vector extraction of the authored original
  (schema 1: 459 vector drawings, 8 image objects with 12 placements,
  64 text spans). The renderer takes the panel-b treatment-sense icon
  grid (the 69 drawings whose bounding-box centre sits in the icon-grid
  band, checked on load) from it; all other reference content is
  superseded by code-drawn panels.
* `goldshtein_tagged_bat_photo.jpg` — the tagged Kuhl's pipistrelle
  (*Pipistrellus kuhlii*) photograph in panel a, the renderer's default
  photo. Photo by Aya Goldshtein, used with permission; credit it in the
  caption as "Photo: Aya Goldshtein". Cropped from the 1425 × 1521
  original (box x 100–1400, y 230–1458 px) to the panel's 108:102 aspect
  and resized to 1080 × 1020 with Lanczos, JPEG quality 92 with 4:4:4
  chroma.
* `image_279.jpeg` — the tagged-bat photograph from the authored
  original. The 1.4 cm scale is part of the original image. Kept as
  extraction provenance for `artwork.json`; the renderer no longer draws
  it.
* `basemap_osm.geojson.gz` — the pinned vector basemap: water, roads and
  buildings clipped to the map extents from the Geofabrik
  israel-and-palestine free-shp extract (retrieved 2026-11-22), written
  by `notebooks/bat_sensory_homing/build_basemap.py`. The renderer draws this
  file directly — no map service or download at render time. Features
  are © OpenStreetMap contributors (ODbL), so the figure caption should
  credit "Basemap © OpenStreetMap contributors".
* `vanimo.txt` — Fabio Crameri's Vanimo colour table (256 stops) used
  for the directedness scale, so renders do not depend on the Scientific
  Colour Maps package being installed.
* `reference.pdf` — the 583 × 626 pt authored original
  (`goldshtein_bat_figure.pdf`, polished in Inkscape). Not used at render
  time; it is the layout reference the composite's page geometry was
  measured from.

The original figure's own basemap tile mosaics (xref JPEGs 23 and 45)
were committed here until the composite started drawing live CartoDB
tiles itself (see the renderer's `draw_track_map`); they are no longer
needed. The `image_*.jpeg` names are the PDF xrefs of the original image
objects, and `artwork.json` still lists all of them as extraction
provenance.

The renderer verifies every file above against its SHA-256
(`ASSET_SHA256` in `bat_sensory_homing/figure_core.py`) before drawing and
never overwrites or re-downloads them.

## Pinned data and fits

Everything else the figure needs is pinned to
`jgraving/unwrap-data` revision `f25029a3efbe8756e6faa30efdd1d002e96026a2`
with SHA-256 checksums in the core module's `INPUT_HASHES` (the two
tracking workbooks, the Agamon–Hula lake outline, and the two cached
fits `bats_vm_v1` / `bats_vmu_v1` with their metadata), and fetched on
demand with `--download`. The slim fit snapshots strip exactly the
per-observation log-likelihood (vMU also the per-observation
deterministics), which `build_context` recomputes from the stored draws
through the notebook cells' own restoration paths (the rebuilt bambi
graph for the baseline, `restore_per_obs_deterministics` plus the rebuilt
raw-PyMC graph for the mixture).
