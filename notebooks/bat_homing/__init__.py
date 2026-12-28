"""The bat homing study: one folder, the single source of truth.

The notebook ``bat_homing.ipynb`` and the paper-figure scripts
``figures.py`` and ``goalward_sweep.py`` all import from here
(``notebooks/`` is on ``sys.path``)::

    from bat_homing import data, posthoc, plots

* ``data``:           the tracks as homing steps (rediscretization, the
                      harmonic-field target bearings), and the table that
                      the models are fitted to;
* ``posthoc``:        the mixture summaries, posterior predictive checks
                      and leave-one-bat-out, re-exported from its topic
                      modules ``numerics``, ``loo``,
                      ``summaries``, ``ppc``, ``evidence`` and
                      ``directedness``;
* ``plots``:          the notebook's figures, re-exported from
                      ``plot_common``, ``treatment_plots``, ``ppc_plots``
                      and ``curve_plots``;
* ``figure_core``:    the paper figure's pinned inputs, fits and artwork;
* ``layout_data``:    the numbers the paper figure draws;
* ``figures``:        the paper composite (CLI);
* ``goalward_sweep``: the goalward-probability supplement (CLI);
* ``onset_plots``:    the onset of directed flight in example flights;
* ``onset_examples``: the supplement of example flights with their onsets (CLI);
* ``build_basemap``:  rebuilds the figure's vector basemap extract (CLI).
"""
