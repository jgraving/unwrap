"""The periwinkle rotation example: one folder, the single source of truth.

The notebook ``periwinkle_rotation.ipynb``, the fit script ``fit.py`` and
the paper-figure script ``figures.py`` all import from here (``notebooks/``
is on ``sys.path``)::

    from periwinkle_rotation import data, models, fit, posthoc, plots

* ``data``:    the 31 periwinkle headings and distances, pinned in
               ``jgraving/unwrap-data``, in the original frame and rotated
               by pi/2;
* ``models``:  the three regressions (von Mises with the identity mean link,
               von Mises with the bounded 2arctan link, Normal), Bambi;
* ``fit``:     seed, sampler settings, fit-cache names, loading the six
               pinned fits, and a CLI that refits;
* ``posthoc``: the convergence gate, predicted mean directions, residual
               bias and PSIS-LOO;
* ``plots``:   the notebook's figures and the published multi-panel figure;
* ``figures``: the circstats supplement figure (CLI).
"""
