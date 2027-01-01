# Documentation site

For `docs/`, `website/` and `mkdocs.yml`. The site is MkDocs Material.
`docs/development.md` explains the build, the pop-ups, the reference and the link previews.

## Rules

- Do not name a folder or file of a repository on the site without a link. Link it, or
  leave the name out. Paths that readers type or open in their own copy, and
  `docs/development.md`, are exceptions.
- Do not describe a function in `docs/`. The docstrings (Python) and roxygen comments (R)
  are its reference page.
- No page may load anything from another site (readers' privacy). The build fails if one
  does, and if an image is missing.
- Function names in code blocks and text open their source by themselves, so they need no
  markup (`tests/test_docs_source.py`).
- Edit dataset citations only in `website/hooks/datasets.yml`.
- `docs/notebooks*/` are copies made by `website/sync_notebooks.py`. Edit the notebooks instead.
- The strict build must pass (commands in the main `AGENTS.md`).

## Which file to open

| To change | Open |
| --- | --- |
| Navigation, and the icon of a sidebar entry | `mkdocs.yml`, `website/hooks/nav_icons.py` |
| Visual design and motion | `docs/stylesheets/expressive.css`, `docs/javascripts/motion.js` |
| Interactive figures | `docs/javascripts/lab/circle-lab.js` |
| Interactive lessons and questions of the guide pages | `docs/javascripts/lab/lessons.js`, `docs/stylesheets/lessons.css` |
| Interactive figures of the example studies | `docs/javascripts/lab/studies.js`, `explorer` in `website/hooks/findings.yml`, data from `website/diagrams/export_explorers.py` |
| Zoom viewer, and figures of notebook pages | `docs/javascripts/figure-zoom.js`, `website/hooks/notebook_figures.py` |
| Overview page of a section | `docs/sections/` |
| Home page map, example cards and tiles | `website/hooks/site_visuals.py`, `website/hooks/drawings.py` |
| "What we found" box of a study | `website/hooks/findings.yml`, `website/hooks/notebook_opening.py`, `website/diagrams/crop_findings.py` |
| Cards of a study's extra checks | `website/hooks/checks.yml`, `website/hooks/checks.py` |
| Reference pages and lists of functions | `docs/reference/python/`, `website/docstrings.py`, `website/hooks/api_reference.py`, `website/hooks/reference_index.py` |
| Source pop-ups | `website/hooks/helper_source.py` (notebooks), `website/hooks/docs_source.py` (Markdown pages), `docs/javascripts/helper-source.js` |
| Equations | `website/hooks/math_pages.py`, `website/math/render.js`, `website/hooks/llmstxt_math.py` (for `llms.txt`) |
| Search | `website/hooks/search_index.py`, `website/hooks/search_languages.py` |
| Link previews | `website/hooks/social_cards.py`, `website/diagrams/draw_social_cards.py` |
| Dataset citations on pages | `website/hooks/dataset_citations.py` |
| Notebook styles and tables | `website/hooks/notebook_css.py`, `website/hooks/notebook_tables.py` |
| Wide diagrams on phones | `website/hooks/phone_diagrams.py`, `website/diagrams/phone_layouts.py` |
| Diagrams, logo and other drawings | `website/diagrams/` (run by hand, output committed, see its `README.md`) |
| Checks of the built site | `website/hooks/check_images.py`, `website/hooks/outside_requests.py` |
| Footer, repository link, font, root redirects | `website/overrides/`, `website/make_font.py`, `website/site_root/` |
