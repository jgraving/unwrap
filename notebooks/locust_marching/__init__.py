"""The locust marching study: one folder, the single source of truth.

The notebook ``locust_marching.ipynb``, the fit script ``fit.py`` and
the paper-figure script ``figures.py`` all import from here (``notebooks/``
is on ``sys.path``)::

    from locust_marching import data, models, fit, posthoc, plots

* ``data``:    rediscretization of the raw tracks into steps, and the table
               that the models are fitted to;
* ``models``:  the simpler models (Bambi) and the full model (PyMC);
* ``fit``:     seed, sampler settings, fit-cache keys, loading the pinned
               fits, and a CLI that refits;
* ``posthoc``: sampling gates, PSIS leave-one-individual-
               out, alignment and predictive summaries;
* ``plots``:   the notebook's figures;
* ``figures``: the paper figures (CLI; ``composite`` needs no
               Bambi).

``posthoc`` and ``plots`` only re-export the functions, which are in
``direction_agreement``, ``order_density_effects``,
``model_comparison`` and ``ppc``, and in ``plot_common``,
``trajectory_plots``, ``result_plots`` and ``ppc_plots``.

The ``figure_*`` scripts prepare the inputs that ``figures`` reads (see
``FIGURE.md``): ``figure_assets`` and ``figure_images`` extract the panel
artwork and photos from the manuscript PDF, ``figure_refresh`` re-exports
the figure artwork without the model fits, ``figure_direction_agreement`` writes
the held-out scores of panels f and g, and ``figure_model_comparison`` draws
the supplementary comparison with the simpler models.
"""
