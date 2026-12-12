"""The beetle light-pollution study: one folder, the single source of truth.

The notebook ``beetle_light_pollution.ipynb``, the fit script ``fit.py`` and
the paper-figure script ``figures.py`` all import from here (``notebooks/``
is on ``sys.path``)::

    from beetle_light_pollution import data, models, fit, posthoc, plots

* ``data``:    the security-light trials as the modelling table;
* ``models``:  the treatment and baseline models (Bambi);
* ``fit``:     seed, sampler settings, fit-cache keys, loading the pinned
               fits, and a CLI that refits;
* ``posthoc``: concentration of the individual means, posterior predictive
               statistics and leave-one-beetle-out;
* ``plots``:   the notebook's figures;
* ``figures``: the circstats paper figures (CLI).

``study.json`` holds the floodlight sector shared with the R twin.
"""
