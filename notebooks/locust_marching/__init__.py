"""The locust marching study: one folder, the single source of truth.

The notebook ``locust_marching.ipynb``, the fit script ``fit.py`` and
the paper-figure script ``figures.py`` all import from here (``notebooks/``
is on ``sys.path``)::

    from locust_marching import data, models, fit, posthoc, plots

* ``data``:    rediscretization of the raw tracks into steps;
* ``models``:  the screening model and the five step-level hierarchical
               candidates (Bambi);
* ``fit``:     seed, sampler settings, fit-cache keys, loading the pinned
               fits, and a CLI that refits;
* ``posthoc``: modelling tables, sampling gates, PSIS leave-one-individual-
               out, alignment and predictive summaries;
* ``plots``:   the notebook's figures;
* ``figures``: the paper figures (CLI; ``composite`` needs no
               Bambi).

The ``figure_*`` scripts prepare the inputs that ``figures`` reads (see
``FIGURE.md``): ``figure_assets`` and ``figure_images`` extract the panel
artwork and photos from the manuscript PDF, ``figure_refresh`` re-exports
the figure artwork without the model fits, and ``figure_loio_selection``
and ``figure_individual_sd`` write the panel f and g summaries.
"""
