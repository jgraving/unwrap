"""Serial dependence between steps: one folder for the paper's appendix on it.

The notebook ``heading_autocorrelation.ipynb``, the refit script ``fit.py``
and the paper-figure script ``figures.py`` import from here (``notebooks/``
is on ``sys.path``)::

    from heading_autocorrelation import data, models, fit, posthoc, plots

* ``data``:    every study's step table with its runs, lag pairs and thinning;
* ``models``:  the refits on thinned steps (each study's own model builders);
* ``fit``:     loading the studies' pinned full fits and the pinned refits,
               and a CLI that refits;
* ``posthoc``: residual and heading autocorrelation, the permutation null,
               estimates on thinned steps, the standard errors of the
               model comparisons with the animal as the unit, and the
               turning-angle correlation against step length;
* ``plots``:   the notebook's figures;
* ``figures``: the circstats paper figures (CLI).
"""
