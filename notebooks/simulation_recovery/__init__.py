"""The simulation recovery check of the paper: one folder for its scripts
(``notebooks/`` is on ``sys.path``).

* ``fit``:     simulates headings with known parameters, fits them with the
               paper's main model forms and scores the candidates (CLI);
* ``figures``: the supplement figure and its numbers, from the saved results
               (CLI);
* ``scenarios``: five more studies that vary the design: individual mean
               directions, few individuals, two directions, partly directed
               headings and correlated steps (CLI);
* ``scenario_summary``: tables of their results: convergence, coverage and
               model comparison (CLI);
* ``scenario_figures``: figures of their results (CLI).

The results and the figure are in ``assets/simulation-recovery/``, with a
README on the design, the sampling checks and what was found.
"""
