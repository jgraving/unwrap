# Sandhopper escape directions

[Rivest and Kato (2019)](https://doi.org/10.1002/cjs.11520) analyzed the escape
directions of 59 sandhoppers, each released five times. Their model has one
within-individual concentration for all animals. These scripts fit a Bayesian
version of it and two models in which every animal has its own concentration
(softplus and log link), and compare how well the three predict held-out animals.

The headings come from the R package
[CircularRegression](https://cran.r-project.org/package=CircularRegression) 0.5.1
(GPL-3). `data.py` downloads them and checks their SHA-256. They are not stored here.

| Script | What it does |
| --- | --- |
| `data.py` | Downloads the headings and predictors, and calculates the mean direction from them (equation 11 of the paper) |
| `fit.py` | Fits the three models with two seeds and compares them. `--wide-priors` doubles the prior scales of the concentration |
| `exact.py` | Refits the models without each animal whose approximate held-out score is unreliable (Pareto k above 0.7) |
| `summary.py` | Writes the values that the figure shows, from the fits |
| `figure.py` | Draws the figure from the saved values, without fitting |
| `divergences.py` | Finds where the divergent transitions happen |

Run them in this order from the root of the repository, for example:

```bash
uv pip install -e ".[figure]"
python paper_figures/sandhopper/fit.py
```

`fit.py` saves its fits in this folder (`.nc` files, not in git), and `exact.py`
and `summary.py` read them. To redraw only the figure, run `figure.py`.

## Results

| Folder in `results/` | What it holds |
| --- | --- |
| `main/` | Estimates, checks and comparison of the reported fits |
| `wide_priors/` | The same with twice the prior scales |
| `target_accept_95/` | The first fits, with a lower target acceptance rate |
| `exact/` | Exact held-out scores |
| `figure/` | Values of the figure |
| `divergences/` | The steps at which divergences happened |

In the reported fits, R-hat is at most 1.003 and the bulk effective sample size at
least 1,871. Five of the six fits have 1 to 3 divergent transitions in 8,000 draws. They
start where the vector that defines the mean direction has a length close to zero, so
that its direction is almost undefined. All three models have the same equation for it.
