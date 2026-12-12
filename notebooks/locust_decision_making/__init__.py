"""The locust decision-making study: one folder, the single source of truth.

The notebook ``locust_decision_making.ipynb``, the fit script
``fit.py`` and the paper-figure script ``figures.py`` all import from here
(``notebooks/`` is on ``sys.path``)::

    from locust_decision_making import models, posthoc, plots, fit

* ``models``:  the bimodal and unimodal PyMC models;
* ``fit``:     sampler settings, fit-cache keys, loading the pinned fits,
               and a CLI that refits;
* ``posthoc``: LOO, population and individual summaries, hypothesis tests;
* ``plots``:   the notebook's figures;
* ``figures``: the circstats paper figures (CLI; imports the rest).
"""
