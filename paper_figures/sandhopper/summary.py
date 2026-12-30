"""Values for each sandhopper that ``figure.py`` plots.

Reads the saved fits of ``fit.py`` (seed 42) and the exact scores of ``exact.py``,
fits nothing, and writes three tables to ``results/figure/``:

* ``directions.csv``: the fitted direction of each individual at each release (posterior
  circular mean of the prediction of the shared-concentration model, plus the mean
  direction of the individual's residuals), in degrees;
* ``individuals.csv``: residual mean resultant length, concentrations and held-out scores;
* ``expected.csv``: the sorted mean resultant lengths of 59 simulated individuals, for
  each model (mean and 90% interval over 2,000 posterior draws)::

    python paper_figures/sandhopper/summary.py
"""
import arviz as az
import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi_mean
from unwrap.link.numpy import softplus

from data import TRIALS, load, mean_direction
from fit import HERE, MODELS, draws, group_loo

N_DRAWS = 2000


def main():
    d = load()
    n = len(d["y"])
    exact = pd.read_csv(HERE / "results/exact/individuals.csv")
    individuals, expected = pd.DataFrame({"individual": np.arange(n)}), []
    for name in MODELS:
        idata = az.from_netcdf(HERE / f"fits_{name}_42_accept99_scale1.nc")
        b = draws(idata, "b")
        rng = np.random.default_rng(42)
        pick = rng.choice(len(b), N_DRAWS, replace=False)

        score = group_loo(name, idata, d)
        elpd = pd.Series(score.elpd_i, index=np.asarray(score.groups)).reindex(range(n))
        for row in exact[exact.model == name].itertuples():
            elpd[row.individual] = row.elpd_exact
        individuals[f"elpd_{name}"] = elpd.to_numpy()

        vectors = np.stack([np.exp(1j * (d["y"] - mean_direction(b[p], d, np))) for p in pick])
        individuals[f"R_{name}"] = np.abs(vectors.mean(2)).mean(0)
        if name == "constant":
            residual = np.angle(vectors.mean(0))
            own_mean = np.angle(np.exp(1j * residual).mean(1, keepdims=True))
            directions = np.degrees(np.angle(np.exp(1j * (d["y"] - residual + own_mean))))
            shared = draws(idata, "kappa")
            kappa = np.broadcast_to(shared[pick, None], (N_DRAWS, n))
            mean, low, high = linear_hdi_mean(shared, hdi_prob=0.9)
            individuals["kappa_constant"], individuals["kappa_constant_low"] = mean, low
            individuals["kappa_constant_high"] = high
        else:
            link = softplus if name == "softplus" else np.exp
            eta0, sigma, z = (draws(idata, v) for v in ("eta0", "sigma", "z"))
            each = link(eta0[:, None] + sigma[:, None] * z)
            summary = np.array([[np.median(x), *linear_hdi_mean(np.log(x), hdi_prob=0.9)[1:]]
                                for x in each.T])
            individuals[f"kappa_{name}"] = summary[:, 0]
            individuals[f"kappa_{name}_low"] = np.exp(summary[:, 1])
            individuals[f"kappa_{name}_high"] = np.exp(summary[:, 2])
            kappa = link(eta0[pick, None] + sigma[pick, None] * rng.standard_normal((N_DRAWS, n)))
        simulated = rng.vonmises(0, np.maximum(kappa, 1e-6)[..., None], (N_DRAWS, n, TRIALS))
        lengths = np.sort(np.abs(np.exp(1j * simulated).mean(2)), axis=1)
        low, high = np.quantile(lengths, [0.05, 0.95], axis=0)
        expected.append(pd.DataFrame({"model": name, "rank": np.arange(1, n + 1),
                                      "mean": lengths.mean(0), "low": low, "high": high}))
    out = HERE / "results/figure"
    out.mkdir(parents=True, exist_ok=True)
    directions = pd.DataFrame(directions, columns=range(1, TRIALS + 1)).rename_axis("individual")
    directions = directions.reset_index().melt("individual", var_name="release", value_name="direction")
    directions.round(2).to_csv(out / "directions.csv", index=False)
    individuals.round(4).to_csv(out / "individuals.csv", index=False)
    pd.concat(expected).round(4).to_csv(out / "expected.csv", index=False)
    print(individuals.describe().round(2).to_string())
    for name in MODELS[1:]:
        print(name, "minus constant, sum:", (individuals[f"elpd_{name}"] - individuals.elpd_constant).sum())


if __name__ == "__main__":
    main()
