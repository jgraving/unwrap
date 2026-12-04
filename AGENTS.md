# Agent instructions

Rules for AI agents and contributors working in this repository.

## Model priors and sampling specifications

Adjustments to a model's priors or to its sampling configuration (draws,
warmup, target acceptance rate / adapt delta, chains, cores, initial
values, seed) must be systematically tested and justified with documentation
before they land in a notebook or a PR:

- Test the full fit at the proposed specification and check the notebook's
  own hard gates (R-hat, effective sample size, divergences) on identifiable
  quantities. An untested specification change does not go in.
- Isolate changes: do not mix a prior change with a sampling-configuration
  change in one untested step. Change one thing, test it, then layer the
  next.
- Document the evidence for every change that lands: the specification
  tested, the seed, the observed R-hat / ESS / divergence numbers, and the
  verdict. Put it in the PR description, and where a value is load-bearing,
  a short factual note next to the constant in the affected notebook cell.
- Do not raise or drop sampling settings (acceptance target, draw budget)
  as a first response to a failing gate, and do not relax them by default.
  Change them only with the failing/passing numbers quoted and a stated
  reason.
- If a gate fails, stop and report the numbers (parameter, R-hat, ESS,
  divergences) before retrying under a different specification. One bake
  per tested change; no silent retry loops.

## Figure fonts: Arial only

Every figure (PNG, PDF, SVG, HTML previews, and anything copied into the
paper repository) must be set in Arial. This is a hard requirement, not a
default:

- Never fall back to another typeface (Liberation Sans, DejaVu Sans,
  Helvetica, Nimbus, "sans-serif", etc.), even if it is metrically similar,
  and never pass `--font-family` with anything other than Arial for a
  figure that will be committed.
- If Arial is not available in the environment, install it before
  rendering. On Debian/Ubuntu, `ttf-mscorefonts-installer` (contrib) works;
  otherwise fetch the Microsoft core fonts `arial32.exe`
  (https://downloads.sourceforge.net/corefonts/arial32.exe), extract it with
  `cabextract`, copy the `.TTF` files to `~/.local/share/fonts/` (or pass
  them with `--font-dir`), run `fc-cache -f`, and clear matplotlib's font
  cache (`rm -rf "$(python -c 'import matplotlib; print(matplotlib.get_cachedir())')"/fontlist-*.json`)
  or register the files with `matplotlib.font_manager.fontManager.addfont`.
- Confirm matplotlib resolves Arial without fallback
  (`font_manager.findfont(FontProperties(family="Arial"), fallback_to_default=False)`)
  before rendering.
- After rendering, check the outputs: `pdffonts` on every PDF must list
  only Arial faces (e.g. `ArialMT`, `Arial-BoldMT`); for figures whose text
  is outlined to paths, the provenance JSON must record `font_family:
  "Arial"` with Arial font files. If any other font shows up, fix it and
  re-render; do not commit the figure.

## Pull requests that update figures

A PR that adds or changes a figure must show the figure directly in the PR
description, as an embedded image, not only as a link or a file in the diff:

- Embed a PNG of each new or changed figure with Markdown image syntax,
  e.g. `![Beetle figure](https://github.com/jgraving/unwrap/blob/<commit-sha>/assets/beetles-publication/beetles_publication.png?raw=true)`.
  Point the URL at a commit on the PR branch (pin the SHA so the preview
  matches the commit under review) and update it when the figure is
  re-rendered.
- Do not use GitHub Actions storage for previews: no workflow artifacts and
  no uploads. Link the figure files already committed on the PR branch.
- Do not commit preview-only files, unless the figure exists only as a PDF
  or SVG; then commit a PNG render of it next to the original so it can be
  embedded.
- When a PR replaces an existing figure, show the new version (and, where
  it helps review, the old one beside it).
