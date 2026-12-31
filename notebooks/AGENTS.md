# Example studies

For `notebooks/` (Python) and `notebooks_r/` (R). `notebooks/README.md` lists every
study, its data, and what its validated run covers.

## Before you edit

- Notebooks (`.ipynb`) are the source of truth, and the site shows their committed
  outputs. The docs build never runs a notebook. Rerun a changed notebook end to end
  locally before merge, and commit the outputs of that run.
- Edit notebooks with `tools/notebook_cells.py` (see `tools/README.md`). Never rebuild
  a notebook from displayed tool output, which may be truncated.
- Read `notebooks/PRESENTATION.md` before changing what a notebook says or shows.
- The `.qmd` files are generated. After any R notebook change, run
  `python tools/ipynb_to_qmd.py`.
- The Python and R versions analyse the same data with the same model. Change both, or
  say in the pull request why only one changed.

## Where code goes

- Python: `data.py` and `models.py` hold what runs before the fit (the table, formulas,
  priors, initial values), `fit.py` the fits, `posthoc.py` only calculations on a fitted
  model, `plots.py` the plots, and `figures.py` the paper figures, with `FIGURE.md`.
- R: `data.R`, `models.R`, `posthoc.R` and `plots.R` in the study's folder.
  `notebooks_r/paper_style.R` is the shared figure style. The R notebooks `source()`
  all files in `R/`.
- `assets/` in a study's folder holds the pictures and saved numbers its figures read.
- Extra fits and sensitivity checks go in the study's `checks/` folder, one script per
  question (`link.py`), with small result tables in `checks/results/` and the fits in
  unwrap-fits. They are Python only. List each one in `website/hooks/checks.yml`.
- `classical_tests/headings.csv` is shared by the Python, R and MATLAB versions.
- When a refit changes a study's figure or conclusion, rerun
  `website/diagrams/crop_findings.py` and check the entry in `website/hooks/findings.yml`.

## Text and names

- Do not print the source of a function or Stan program (`inspect.getsource`,
  `cat(readLines(...))`). Its name in the code opens the source on the website
  (`tests/test_helper_source.py`).
- Text about a study says what its groups are, as in "leave one individual out".
- Functions of the studies have plain names, without a leading underscore.
- Read the sections on model priors and saved fits in the main `AGENTS.md` before
  you change a prior, a sampler setting or a pinned fit.
