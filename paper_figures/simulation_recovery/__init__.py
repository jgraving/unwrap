"""The simulation recovery check of the paper: one folder for its scripts
(``paper_figures/`` is on ``sys.path``).

* ``fit``:     simulates headings with known parameters, fits them with the
               paper's main model forms and scores the candidates (CLI);
* ``figures``: the supplement figure and its numbers, from the saved results
               (CLI);
* ``scenarios``: six more studies that vary the design: individual mean
               directions, few individuals, two directions, partly directed
               headings, correlated steps, and effects of density and order
               in the design of the locust study (CLI);
* ``locust_steps``: compares the steps of the simulated and the real locusts
               (CLI);
* ``scenario_summary``: tables of their results: convergence, coverage and
               model comparison (CLI);
* ``scenario_figures``: figures of their results (CLI).

The results and the figure are in ``assets/paper_figures/simulation_recovery/``, with a
README on the design, the sampling checks and what was found.
"""
