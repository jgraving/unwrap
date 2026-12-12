"""The bat sensory-homing study: one folder, the single source of truth.

The notebook ``bat_sensory_homing.ipynb`` and the paper-figure scripts
``figures.py`` and ``goalward_sweep.py`` all import from here
(``notebooks/`` is on ``sys.path``)::

    from bat_sensory_homing import data, posthoc, plots

* ``data``:           the tracks as homing steps (rediscretization, the
                      harmonic-field target bearings);
* ``posthoc``:        the mixture summaries, posterior predictive checks
                      and leave-one-bat-out;
* ``plots``:          the notebook's figures;
* ``figure_core``:    the paper figure's pinned inputs, fits and artwork;
* ``layout_data``:    the numbers the paper figure draws;
* ``figures``:        the paper composite (CLI);
* ``goalward_sweep``: the goalward-probability supplement (CLI);
* ``build_basemap``:  rebuilds the figure's vector basemap extract (CLI).
"""
