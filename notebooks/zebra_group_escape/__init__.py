"""The Grevy's zebra group-escape study.

The notebook ``zebra_group_escape.ipynb`` and the figure script ``figures.py`` import from
here (``notebooks/`` is on ``sys.path``)::

    from zebra_group_escape import before_after, consensus, consensus_results, data, plots

* ``data``:              the table of steps, and the time series of a flight;
* ``before_after``:      the headings of each flight before and after the approach (Bambi);
* ``consensus``:         the models of the headings of the steps (PyMC), their pinned fits, and
                         the leave-one-individual-out comparison;
* ``consensus_results``: the estimates, the direct and indirect effects of the approach, and the
                         response curves;
* ``joint_density``:     the density over pairs of predictors;
* ``ppc``:               the posterior predictive checks;
* ``plots``:             the figures of the notebook;
* ``figures``:           the figures of the paper (also a command);
* ``summary_cache``:     a cache of the summaries that the paper figures show;
* ``checks``:            the sensitivity checks and the simulations.
"""
