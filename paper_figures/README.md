# Paper figures without a notebook

These scripts draw the paper's figures that belong to none of the example
notebooks. A figure of one example is drawn by `figures.py` in that example's
folder under [`notebooks/`](../notebooks/README.md).

| Script | What it draws |
| --- | --- |
| [`graphical_abstract/figure.py`](graphical_abstract/README.md) | The workflow figure (graphical abstract), from one simulated experiment that `model.py` simulates and fits |
| `kappa_reference.py` | The concentration κ next to other measures of circular concentration |
| `example_figures.py` | Von Mises against Normal densities, and the link functions with their gradients |
| [`sandhopper/figure.py`](sandhopper/README.md) | The reanalysis of sandhopper escape directions, whose models are in the same folder |

The simulations of the paper and their figures are in
[`simulations/`](../simulations/README.md).

`python tools/reproduce_paper.py` runs these scripts and those of the examples
and rebuilds every figure of the paper (`--list` shows the names, `--only`
selects some).
