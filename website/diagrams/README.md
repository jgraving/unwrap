# Docs figures

The scripts in this folder draw the diagrams in `docs/assets/`. They are run by
hand when a figure changes, and their SVG and PNG output is committed; the
docs build does not run them. `draw_docs_figures.py` runs every theme-aware
script below, `draw_goal_probability.py` also writes the paper's
interpretation cartoons (`tools/reproduce_paper.py` calls it),
`draw_starting_model_map.py` the getting-started map, `draw_logo_wordmark.py`
the logo and `capture_mcmc_card.py` the MCMC explorer tile image.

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

On a phone the wide figures stack their panels. `phone_layouts.py` lists which
panel goes where for each figure, checks that no box cuts through the drawing or
leaves part of it out, and writes `website/hooks/phone_diagrams.json`; the docs
build then cuts the panels out of the committed SVG. Give a new figure with
panels side by side an entry there. It needs CairoSVG (the `figure` extra). A
figure with a panel as wide as the page draws a narrower version instead, with
`save(..., phone=True)`, which writes `<name>-phone.svg`.

Install Arial first (see `AGENTS.md`), then redraw every figure in both
themes from the repository root:

```sh
python website/diagrams/draw_docs_figures.py
python website/diagrams/draw_docs_figures.py bayes_basics   # one script, both themes
```

A single script draws the light theme by default; set `UNWRAP_DOCS_THEME=dark`
for the dark one:

```sh
UNWRAP_DOCS_THEME=dark python website/diagrams/draw_bayes_basics.py
```

The scripts are deterministic: re-running them without code changes leaves
the assets unchanged.

`crop_findings.py` cuts the picture in each study page's "What we found" box
out of the study's committed figure and writes it to `docs/assets/findings/`,
with a `-dark` twin recoloured for the dark theme.
The figure, the box around the panel and the text are in
`website/hooks/findings.yml`. Run it again after one of those figures is
redrawn, and check that the box still frames the panel.

`draw_social_cards.py` draws the link preview images in `docs/assets/social/`
and their index `cards.json`, which `website/hooks/social_cards.py` turns into
Open Graph and Twitter card tags (see "Link previews" in
`docs/development.md`). It renders each card in headless Chrome.
