# Figures

These rules hold for every figure that is committed, wherever its script is:
here, in `notebooks/`, `simulations/`, `website/diagrams/` or the paper.
`paper_figures/README.md` describes the scripts in this folder. A figure of one
study goes in that study's folder instead.

## Figure fonts: Arial only

Every figure (PNG, PDF, SVG, HTML previews, and anything copied into the
paper repository) must be set in Arial. This is a hard requirement.
The only exception is the code window in the workflow figure
(`paper_figures/graphical_abstract/figure.py`), which uses DejaVu Sans Mono.

- Never fall back to another typeface (Liberation Sans, DejaVu Sans,
  Helvetica, Nimbus, "sans-serif", etc.), even if it is metrically similar,
  and never pass `--font-family` with anything other than Arial for a
  figure that will be committed.
- If Arial is not available in the environment, install it before
  rendering. On Debian/Ubuntu, `ttf-mscorefonts-installer` (contrib) works.
  Otherwise fetch the Microsoft core fonts `arial32.exe`
  (https://downloads.sourceforge.net/corefonts/arial32.exe), extract it with
  `cabextract`, copy the `.TTF` files to `~/.local/share/fonts/` (or pass
  them with `--font-dir`), run `fc-cache -f`, and clear matplotlib's font
  cache (`rm -rf "$(python -c 'import matplotlib; print(matplotlib.get_cachedir())')"/fontlist-*.json`)
  or register the files with `matplotlib.font_manager.fontManager.addfont`.
- Confirm matplotlib resolves Arial without fallback
  (`font_manager.findfont(FontProperties(family="Arial"), fallback_to_default=False)`)
  before rendering.
- After rendering, check the outputs: `pdffonts` on every PDF must list
  only Arial faces (e.g. `ArialMT`, `Arial-BoldMT`). For figures whose text
  is outlined to paths, the provenance JSON must record `font_family:
  "Arial"` with Arial font files. If any other font shows up, fix it and
  re-render before committing.

## Figure style

Result figures follow the beetle figure (`notebooks/beetle_light_pollution/plots.py`).
The full guide is `skills/unwrap-circular-analysis/references/plotting.md`.
Choose the plot that reads best:

- Polar plots for distributions over direction, drawn as ring plots: zero
  at the top and clockwise unless the study defines another convention,
  density outward from a ring at radius 1 (not from the centre, which
  distorts the shape), data as dots on an outer rim. New figures use
  `ring_axes`, `ring_density`, `ring_points` and `ring_interval` from
  `unwrap.plots`.
- Ordinary axes for the rest, including effects of continuous predictors,
  `kappa`, mean resultant length and ELPD. Draw directions on a linear
  axis with `unwrap.intervals.circular_band` and
  `unwrap.plots.plot_wrapped_band` so lines and bands cross the ±180°
  seam without jumping. Do not wrap the values yourself.
- 90% HDIs: capped arcs on polar plots, error bars or bands elsewhere.
- Priors and posteriors over the parameters (`mu`, `kappa`), not as
  densities multiplied on the circle.
- 0.6 pt axes, outward ticks, no grid, no top or right spines. Colours by
  role are grey `#9e9e9e` for the reference, prior and population, amber
  `#f4a300` for treatment and likelihood, blue `#2f64ad` for posteriors and
  estimates, and dark grey `#3a3a3a` for observations.

## Pull requests that update figures

A PR that adds or changes a figure must show the figure directly in the PR
description, as an embedded image. A link or a file in the diff is not enough.

- Embed a PNG of each new or changed figure with Markdown image syntax,
  e.g. `![Beetle figure](https://github.com/jgraving/unwrap/blob/<commit-sha>/assets/beetle_light_pollution/beetles_publication.png?raw=true)`.
  Point the URL at a commit on the PR branch (pin the SHA so the preview
  matches the commit under review) and update it when the figure is
  re-rendered.
- Do not use GitHub Actions storage for previews: no workflow artifacts and
  no uploads. Link the figure files already committed on the PR branch.
- Do not commit preview-only files, unless the figure exists only as a PDF
  or SVG. In that case commit a PNG render of it next to the original so it can be
  embedded.
- When a PR replaces an existing figure, show the new version (and, where
  it helps review, the old one beside it).
