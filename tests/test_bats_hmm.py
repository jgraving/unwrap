"""The hidden Markov model of the bat flights (``bat_homing/checks/hmm``)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("numpyro")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from numpyro.infer.util import log_density  # noqa: E402

from bat_homing.checks.hmm import model as m  # noqa: E402
from bat_homing.checks.hmm.group_loo import log_likelihood_at  # noqa: E402
from bat_homing.checks.hmm.steps import CODINGS, RESULTS, make_design  # noqa: E402
from bat_homing.models import vmu_model  # noqa: E402


@pytest.fixture
def design():
    """Two individuals per treatment, each with two sequences."""
    rng = np.random.default_rng(1)
    return make_design(pd.DataFrame([
        {"tag": f"{i}", "treatment": i % 4 + 1, "sequence": 2 * i + r, "heading": rng.uniform(-np.pi, np.pi)}
        for i in range(8) for r in range(2) for _ in range(rng.integers(2, 9))]))


@pytest.mark.parametrize("coding, treatments", [("full", "each"), ("pooled", "pooled"), ("null", "none")])
def test_the_mixture_is_the_model_of_the_study(design, coding, treatments):
    """The same joint log density at random parameter values."""
    d, n = design, design.n_individuals
    study = vmu_model(pd.DataFrame({
        "HeadingRadians": d.y, "tag": d.tags[d.individual],
        "treatment": pd.Categorical((d.treatment[d.individual] + 1).astype(str))}), treatments=treatments)
    rng, n_effects = np.random.default_rng(4), max(CODINGS[coding])
    logp = study.compile_logp(jacobian=False)
    for _ in range(3):
        p = {"mu0": rng.normal(0, 0.5), "mu_tag_kappa": rng.uniform(4, 40),
             "mu_tag": rng.normal(0, 0.4, n), "eta_kappa0": rng.normal(4, 1),
             "sigma_kappa_tag": rng.uniform(0.2, 2), "eta_kappa_tag": rng.normal(0, 1, n),
             "logit_p0": rng.normal(1.5, 1), "sigma_p_tag": rng.uniform(0.2, 2),
             "logit_p_tag": rng.normal(0, 1, n)}
        if n_effects:
            p |= {name: rng.normal(0, 0.5, n_effects) for name in ("mu_treat", "kappa_treat", "beta_treat")}
        value = {}
        for rv, v in study.rvs_to_values.items():
            if rv.name in p:
                value[v.name] = (p[rv.name] if v.name == rv.name else
                                 study.rvs_to_transforms[rv].forward(p[rv.name], *rv.owner.inputs).eval())
        ours = float(log_density(m.model, (d, coding, False), {}, p)[0])
        assert abs(float(logp(value)) - ours) < 1e-6


def test_the_hmm_without_persistence_is_the_mixture(design):
    rng, n = np.random.default_rng(3), design.n_individuals
    mu, kappa, w = rng.uniform(-1, 1, n), rng.uniform(0.5, 6, n), rng.uniform(0.2, 0.9, n)
    assert np.isclose(m.log_likelihood(design, mu, kappa, w, np.zeros(n)),
                      m.log_likelihood(design, mu, kappa, w))


def test_the_likelihood_of_one_individual_adds_up(design):
    """``group_loo.log_likelihood_at`` has its own loop over the steps."""
    rng, n = np.random.default_rng(2), design.n_individuals
    points = np.column_stack([rng.uniform(-1, 1, n), rng.normal(3, 1, n), rng.normal(1, 1, n), rng.normal(2, 1, n)])
    first = np.r_[True, np.diff(design.sequence) != 0]
    each = [float(log_likelihood_at(design.y[design.individual == i], first[design.individual == i], points[[i]])[0])
            for i in range(n)]
    parameters = (points[:, 0], np.logaddexp(0, points[:, 1]), *(1 / (1 + np.exp(-points[:, k])) for k in (2, 3)))
    assert np.isclose(sum(each), float(m.log_likelihood(design, *parameters)))


def test_the_reported_fits_converged():
    fits = pd.read_csv(RESULTS / "convergence.csv")
    final = fits[fits["passed"]].set_index("fit")
    assert {"hmm_full", "hmm_pooled", "hmm_null"} <= set(final.index)
    assert (final["max_rhat"] <= 1.01).all() and (final["divergences"] == 0).all()
    assert (final[["min_ess_bulk", "min_ess_tail"]] >= 400).all(axis=None)
