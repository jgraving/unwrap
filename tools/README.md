# Editing notebooks one cell at a time

`notebook_cells.py` creates a working copy of each cell's source without printing or extracting saved outputs into the source files. It uses Python's standard library. The complete notebook is parsed in the local process, but only the requested cell needs to be read by an editor or assistant.

From the repository root:

```sh
python tools/notebook_cells.py split notebooks/zebra_group_escape/zebra_group_escape.ipynb .notebook-work/zebra
cat .notebook-work/zebra/index.txt
cat .notebook-work/zebra/cells/0000.py
```

The index lists filenames and sizes without dumping cell content. Read and edit one source file at a time. For a long cell, read a bounded line range, for example `sed -n '1,80p' .notebook-work/zebra/cells/0000.py`. These are editing fragments, not standalone runnable scripts. Keep the original notebook as the execution entry point.

Before applying changes:

```sh
python tools/notebook_cells.py check .notebook-work/zebra
python tools/notebook_cells.py apply .notebook-work/zebra
```

Code changes are rejected by default. After reviewing an intentional code edit, pass `--allow-code` to both commands. Outputs and execution counts are cleared only for edited code cells, since their saved results may be stale. Markdown changes preserve all outputs. Cell order, IDs, metadata, attachments, and all other notebook fields are retained. No-op rebuilds preserve the exact original bytes.

The workspace contains an exact backup and its SHA-256 digest. Missing or extra source files, an altered backup, or a notebook changed since extraction cause the operation to fail. Application uses an atomic file replacement so an interrupted write cannot leave half a notebook. Cell insertion, deletion, splitting, and reordering are deliberately outside this helper's scope.

Use one worker per notebook. After applying, inspect the diff and commit a small, complete unit of work. Use a new workspace for the next edit; existing workspaces are never overwritten. The temporary workspaces are ignored by Git and are not durable checkpoints. Push completed commits to preserve progress across sessions.

For assistant workflows, never reconstruct a notebook from displayed tool output: that output may be truncated. Read the file locally, edit the extracted source, and let this helper preserve the untouched content. Keep saved images and other outputs out of conversation context. A successful preservation check does not establish scientific correctness or replace runtime validation for code changes.

Run the preservation tests with:

```sh
python -m unittest discover -s tests -p test_notebook_cells.py
```

# Foundations figures

The figures on the foundations pages (angle, Bayesian and regression basics,
priors, the mathematical guide and the circular links page) are drawn by
`draw_angle_basics.py`, `draw_bayes_basics.py`, `draw_regression_basics.py`,
`draw_prior_choices.py`, `draw_math_guide.py`, `draw_rediscretization.py` and `draw_glossary.py` (the thumbnails of the visual glossary, in `docs/assets/glossary/`). They share `docs_figure_style.py`, which sets the
palette of the study figures (grey and amber, with blue for posteriors),
renders in Arial with text outlined to paths, writes an SVG for the site and a
PNG for pull-request previews, and records the Arial font files in
`docs/assets/docs-figures.json`.

Distributions over a direction are drawn on the circle; functions of a
predictor (link curves, effects of continuous predictors) use ordinary axes,
with `unwrap.plots.plot_wrapped_band` for directions. Densities over a
direction are ring plots: compass bearings, with zero density on a ring at
radius 1 rather than at the centre, which avoids the fisheye distortion of a
radial axis that starts at zero. Intervals are 90% highest density intervals,
drawn as capped arcs.

Every figure has a light and a dark version. The dark one (`<name>-dark.svg`
and `.png`) is drawn on the background of the site's dark (slate) scheme, with
the same colour roles lightened where they would vanish on it. Pages include
both, and Material shows the one that matches the reader's theme:

```markdown
![Description](assets/bayes-update.svg#only-light)
![Description](assets/bayes-update-dark.svg#only-dark)
```

When you add a figure, add both lines, and keep the descriptions the same
unless the text names a colour that differs between themes.

Install Arial first (see `AGENTS.md`), then redraw every figure in both
themes from the repository root:

```sh
python tools/draw_docs_figures.py
python tools/draw_docs_figures.py bayes_basics   # one script, both themes
```

A single script draws the light theme by default; set `UNWRAP_DOCS_THEME=dark`
for the dark one:

```sh
UNWRAP_DOCS_THEME=dark python tools/draw_bayes_basics.py
```

The scripts are deterministic: re-running them without code changes leaves
the assets unchanged.

`draw_social_cards.py` draws the link preview images in `docs/assets/social/`
and their index `cards.json`, which `website/hooks/social_cards.py` turns into
Open Graph and Twitter card tags (see "Link previews" in
`docs/development.md`). It renders each card in headless Chrome.
