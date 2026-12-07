"""Write the fitter's input from the study data, and check the Rust log density.

Builds the step-level table of notebooks/locust_density_order.ipynb (same
preprocessing, 444 individuals and 23,740 headings), then writes to
``$LOCUST_LOIO_WORK`` (default ``tools/locust_loio/work/``):

* ``data.npz`` (``y``, centred design ``Xc``, individual index ``g``) and
  ``data.bin``, the same in the fitter's binary layout;
* ``valid_points.txt``: log density and gradient of the notebook's Bambi
  final-fit graph at five random points. ``fitter validate`` must reproduce
  them (|dlogp| about 1e-9 of about 4e4, gradient relative error about 1e-14).

Usage: python tools/locust_loio/prepare.py   (UNWRAP_DATA_ROOT as for the notebooks)
"""
import os
import subprocess
import sys

import bambi as bmb
import numpy as np
from pymc.blocking import DictToArrayBijection
from pymc.distributions.transforms import LogExpM1 as Softplus

from common import DATA_BIN, DATA_NPZ, FITTER, HERE, WORK

sys.path.insert(0, str(HERE.parents[1] / "notebooks"))
import locust_density_posthoc as posthoc  # noqa: E402
from locust_density_preprocess import rediscretize_density_order  # noqa: E402
from unwrap.datasets import load_density_order  # noqa: E402
from unwrap.link import inverse_softplus  # noqa: E402
from unwrap.link.bambi import softplus  # noqa: E402


def final_model(df):
    """The notebook's final hierarchical model (formula, priors, links)."""
    formula = bmb.Formula("y ~ t_density * t_order",
                          "kappa ~ t_density * t_order + (1 | animal_id)")
    priors = {
        "Intercept": bmb.Prior("VonMises", mu=0.0, kappa=3.0),
        "t_density": bmb.Prior("Normal", mu=0.0, sigma=0.5 * np.pi),
        "t_order": bmb.Prior("Normal", mu=0.0, sigma=0.5 * np.pi),
        "t_density:t_order": bmb.Prior("Normal", mu=0.0, sigma=0.25 * np.pi),
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=0.5),
            "t_density": bmb.Prior("Normal", mu=0.0, sigma=0.6),
            "t_order": bmb.Prior("Normal", mu=0.0, sigma=0.6),
            "t_density:t_order": bmb.Prior("Normal", mu=0.0, sigma=0.4),
            "1|animal_id": bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior(
                "Normal", mu=inverse_softplus(1.0), sigma=0.3, transform=Softplus())),
        },
    }
    m = bmb.Model(formula=formula, data=df, family="vonmises", priors=priors,
                  link={"mu": "identity", "kappa": softplus}, center_predictors=True,
                  categorical="animal_id", dropna=True)
    m.build()
    return m


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    raw = load_density_order(data_root=os.environ.get("UNWRAP_DATA_ROOT"))
    df = posthoc.fit_table(rediscretize_density_order(raw))
    model = final_model(df)
    d = model.data
    g = d["animal_id"].cat.codes.to_numpy().astype(np.int64)
    td, to = d["t_density"].to_numpy(), d["t_order"].to_numpy()
    X = np.column_stack([td, to, td * to])
    Xc = X - X.mean(0)
    y = d["y"].to_numpy()
    within = d.groupby("animal_id", observed=True)[["t_density", "t_order"]].std().fillna(0)
    assert within.to_numpy().max() == 0, "an individual has more than one condition"
    first = d.groupby("animal_id", observed=True).first()
    np.savez(DATA_NPZ, y=y, Xc=Xc, g=g,
             animal_id=np.asarray(d["animal_id"].cat.categories, dtype=str),
             fname=np.asarray(first["fname"], dtype=str),
             density=first["density"].to_numpy(float), order=first["order"].to_numpy(float),
             n_headings=np.bincount(g))
    np.concatenate([[len(y), g.max() + 1], y, g.astype(float), Xc.ravel()]).astype("<f8") \
        .tofile(DATA_BIN)
    print(f"{len(y)} headings, {g.max() + 1} individuals -> {DATA_BIN}")

    pm_model = model.backend.model
    logp, dlogp = pm_model.compile_logp(), pm_model.compile_dlogp()
    ip = pm_model.initial_point()
    rng = np.random.default_rng(0)
    points = WORK / "valid_points.txt"
    with open(points, "w") as f:
        for _ in range(5):
            pt = {k: v + rng.normal(0, 0.3, size=np.shape(v)) for k, v in ip.items()}
            x = DictToArrayBijection.map(pt).data
            f.write(" ".join(map(repr, x.tolist())) + "\n" + repr(float(logp(pt))) + "\n"
                    + " ".join(map(repr, dlogp(pt).tolist())) + "\n")
    if FITTER.exists():
        print(subprocess.run([str(FITTER), "validate", str(DATA_BIN), str(points)],
                             capture_output=True, text=True, check=True).stdout)
    else:
        print(f"build the fitter, then run: {FITTER} validate {DATA_BIN} {points}")


if __name__ == "__main__":
    main()
