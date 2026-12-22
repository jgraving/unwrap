"""The Grevy's zebra group-escape study: one folder, the single source of truth.

The notebook ``zebra_group_escape.ipynb``, the fit script ``fit.py`` and the
paper-figure script ``figures.py`` all import from here (``notebooks/`` is
on ``sys.path``)::

    from zebra_group_escape import data, models, fit, posthoc, plots

* ``data``:          the drone tracks as the step table (and the flight time
                     series and glitch masking for the maps);
* ``models``:        the five step-level circular regressions (Bambi);
* ``fit``:           seed, fit-cache keys, loading the pinned fits, and a CLI
                     that refits;
* ``posthoc``:       leave-one-zebra-out, the response curves, the approach
                     decomposition and the posterior predictive statistics;
* ``plots``:         the notebook's figures;
* ``summary_cache``: an on-disk cache of the paper figure's summaries;
* ``figures``:       the paper figures (CLI).

``posthoc`` and ``plots`` re-export the functions of the topic modules listed
in their docstrings, so call them as ``posthoc.<name>`` and ``plots.<name>``.
"""
