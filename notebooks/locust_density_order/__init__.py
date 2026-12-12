"""The locust density-order study: one folder, the single source of truth.

The notebook ``locust_density_order.ipynb``, the fit script ``fit.py`` and
the paper-figure script ``figures.py`` all import from here (``notebooks/``
is on ``sys.path``)::

    from locust_density_order import data, models, fit, posthoc, plots

* ``data``:    rediscretization of the raw tracks into steps;
* ``models``:  the screening model and the five step-level hierarchical
               candidates (Bambi);
* ``fit``:     seed, sampler settings, fit-cache keys, loading the pinned
               fits, and a CLI that refits;
* ``posthoc``: modelling tables, sampling gates, PSIS leave-one-individual-
               out, alignment and predictive summaries;
* ``plots``:   the notebook's figures;
* ``figures``: the circstats paper figures (CLI; ``composite`` needs no
               Bambi).
"""
