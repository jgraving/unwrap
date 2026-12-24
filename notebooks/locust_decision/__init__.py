"""The locust decision study: one folder, the single source of truth.

The notebook ``locust_decision.ipynb``, the fit script
``fit.py`` and the paper-figure script ``figures.py`` all import from here
(``notebooks/`` is on ``sys.path``)::

    from locust_decision import models, posthoc, plots, fit

* ``data``:    the headings, from the recorded positions;
* ``models``:  the bimodal and unimodal PyMC models;
* ``fit``:     sampler settings, fit-cache keys, loading the pinned fits,
               and a CLI that refits;
* ``posthoc``: LOO, population and individual summaries, hypothesis tests;
* ``plots``:   the notebook's figures;
* ``figures``: the paper figures (CLI; imports the rest).

``posthoc`` and ``plots`` only re-export the functions, which are in
``mixture_density``, ``model_comparison``, ``population_density``,
``hypothesis_tests`` and ``ppc``, and in ``plot_common``, ``result_plots``
and ``ppc_plots``.
"""
