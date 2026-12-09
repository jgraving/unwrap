"""R twin of the leave-one-group-out helpers (R/unwrap_helpers.R) against
Python's ``unwrap.inference``. Skipped without Rscript and the loo package."""
import shutil
import subprocess
from pathlib import Path

import arviz as az
import numpy as np
import pandas as pd
import pytest

from unwrap.inference import group_marginal_log_likelihood, loo_group_marginal

ROOT = Path(__file__).resolve().parents[1]
RSCRIPT = shutil.which("Rscript")


def _has_loo():
    res = subprocess.run([RSCRIPT, "-e", "quit(status = !requireNamespace('loo', quietly = TRUE))"],
                         capture_output=True)
    return res.returncode == 0


@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
def test_r_matches_python(tmp_path):
    if not _has_loo():
        pytest.skip("R package loo not installed")
    rng = np.random.default_rng(5)
    nc, nd, n = 2, 150, 60
    S = nc * nd
    group = rng.integers(0, 6, n)
    y = rng.vonmises(0.3, 2.0, n)
    mu = 0.3 + rng.normal(0, 0.05, (S, n))
    eta = 0.8 + rng.normal(0, 0.05, (S, n))
    sc = pd.DataFrame({"chain": np.repeat(np.arange(1, nc + 1), nd),
                       "sd_a": 0.6 + rng.normal(0, 0.03, S),
                       "kb": 5.0 + rng.normal(0, 0.3, S),
                       "sd_b": 0.4 + rng.normal(0, 0.03, S),
                       "sd_c1": 0.3 + rng.normal(0, 0.02, S),
                       "sd_c2": 0.2 + rng.normal(0, 0.02, S)})
    x = rng.normal(size=(n, 2))
    for name, a in (("y", y[:, None]), ("group", group[:, None]), ("mu", mu), ("eta", eta),
                    ("x", x)):
        np.savetxt(tmp_path / f"{name}.csv", a, delimiter=",", fmt="%.17g")
    sc.to_csv(tmp_path / "scales.csv", index=False)
    res = subprocess.run([RSCRIPT, "tests/r/loo_group_parity.R", str(tmp_path)], cwd=ROOT,
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr

    slopes = [(sc.sd_c1.to_numpy(), x[:, 0]), (sc.sd_c2.to_numpy(), x[:, 1])]
    cases = {"none": {}, "conc": {"concentration_sigma": sc.sd_a},
             "vm": {"direction_kappa": sc.kb}, "normal": {"direction_sigma": sc.sd_b},
             "vm_conc": {"direction_kappa": sc.kb, "concentration_sigma": sc.sd_a},
             "normal_conc": {"direction_sigma": sc.sd_b, "concentration_sigma": sc.sd_a},
             "conc_gh": {"concentration_sigma": sc.sd_a, "method": "gauss_hermite"},
             "vm_conc_gh": {"direction_kappa": sc.kb, "concentration_sigma": sc.sd_a,
                            "method": "gauss_hermite"},
             "vm_conc_exp": {"direction_kappa": sc.kb, "concentration_sigma": sc.sd_a,
                             "kappa_link": "exp"},
             "slope": {"concentration_sigma": sc.sd_a,
                       "concentration_slopes": slopes[:1], "n_nodes": 6},
             "vm_slopes_exp": {"direction_kappa": sc.kb, "concentration_sigma": sc.sd_a,
                               "concentration_slopes": slopes, "kappa_link": "exp",
                               "n_nodes": 5},
             "vm_slopes_gh": {"direction_kappa": sc.kb, "concentration_sigma": sc.sd_a,
                              "concentration_slopes": slopes, "method": "gauss_hermite",
                              "n_nodes": 8},
             "slope_only": {"direction_kappa": sc.kb, "concentration_slopes": slopes[1:]}}
    for name, kw in cases.items():
        py, _ = group_marginal_log_likelihood(y, group, mu, eta, **{"n_nodes": 30, **kw})
        r = np.loadtxt(tmp_path / f"ll_{name}.csv", delimiter=",")
        # The adaptive rule's mode is found to Newton tolerance, so the two
        # languages agree to about 1e-9 there and to rounding otherwise.
        np.testing.assert_allclose(r, py, rtol=1e-8, err_msg=name)

    idata = az.from_dict({"posterior": {"x": np.zeros((nc, nd))}, "observed_data": {"y": y}})
    py = loo_group_marginal(idata, group, mu=mu, eta=eta, y=y,
                            concentration_sigma=sc.sd_a.to_numpy(), n_nodes=30)
    r = pd.read_csv(tmp_path / "loo.csv")
    assert r["group"].tolist() == py.groups.tolist()
    # PSIS implementations differ slightly between ArviZ and loo
    np.testing.assert_allclose(r["elpd_i"], py.elpd_i, atol=0.02)
    np.testing.assert_allclose(r["k"], py.pareto_k, atol=0.15)
