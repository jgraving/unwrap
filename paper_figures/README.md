# Paper figures without a notebook

These scripts draw the paper's figures that belong to none of the example
notebooks. A figure of one example is drawn by `figures.py` in that example's
folder under [`notebooks/`](../notebooks/README.md).

| Script | What it draws |
| --- | --- |
| [`graphical_abstract/figure.py`](graphical_abstract/README.md) | The workflow figure (graphical abstract), from one simulated experiment that `model.py` simulates and fits |
| `kappa_reference.py` | The concentration κ next to other measures of circular concentration |
| `example_figures.py` | Von Mises against Normal densities, and the link functions with their gradients |
| `simulation_recovery/` | The simulation recovery check (known parameters, simulated headings) |

In `simulation_recovery/`, `fit.py` runs the check and `figures.py` draws the
figure from the saved results. `scenarios.py` simulates harder conditions:
individuals with their own mean directions, few individuals, two directions,
headings that are only partly directed, correlated steps, and effects of
density and order in the design of the locust study. `scenario_summary.py`
writes its tables and `scenario_figures.py` its figures. `locust_steps.py`
compares the steps of the simulated and the real locusts. See the
[design and results](../assets/paper_figures/simulation_recovery/README.md).

`python tools/reproduce_paper.py` runs these scripts and those of the examples
and rebuilds every figure of the paper (`--list` shows the names, `--only`
selects some).
