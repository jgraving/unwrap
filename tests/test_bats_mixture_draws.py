"""The bats' shared reader of the vMU mixture's posterior draws."""
from pathlib import Path
import sys

import numpy as np
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from bat_homing.numerics import mixture_draws  # noqa: E402

DRAWS = ("chain", "draw")


@pytest.fixture
def post():
    rng = np.random.default_rng(0)
    scalars = {k: (DRAWS, rng.normal(size=(2, 30))) for k in
               ("mu0", "eta_kappa0", "logit_p0", "sigma_kappa_tag", "sigma_p_tag")}
    effects = {k: (DRAWS + ("treat",), rng.normal(size=(2, 30, 3))) for k in
               ("mu_treat", "kappa_treat", "beta_treat")}
    bats = {k: (DRAWS + ("tag",), rng.normal(size=(2, 30, 5))) for k in
            ("mu_tag", "eta_kappa_tag", "logit_p_tag")}
    return xr.Dataset({**scalars, **effects, **bats})


def flat(post, name):
    return post[name].values.reshape(60, -1)


def test_control_comes_first_and_bats_add_scaled_offsets(post):
    draws = mixture_draws(post, 4, individuals=True)
    np.testing.assert_allclose(draws.eta_kappa[:, [0]], flat(post, "eta_kappa0"))
    np.testing.assert_allclose(draws.logit_p[:, [2]],
                               flat(post, "logit_p0") + flat(post, "beta_treat")[:, [1]])
    mu, eta_kappa, _ = draws.of_individual(3, 4)
    direction = flat(post, "mu0")[:, 0] + flat(post, "mu_treat")[:, 2] + flat(post, "mu_tag")[:, 4]
    np.testing.assert_allclose(np.exp(1j * mu), np.exp(1j * direction))
    np.testing.assert_allclose(
        eta_kappa, flat(post, "eta_kappa0")[:, 0] + flat(post, "kappa_treat")[:, 2]
        + flat(post, "sigma_kappa_tag")[:, 0] * flat(post, "eta_kappa_tag")[:, 4])
    steps = draws.of_individual(np.array([0, 3]), np.array([1, 4]))
    np.testing.assert_allclose(steps[1][:, 1], eta_kappa)


def test_effects_left_out_are_zero_and_a_wrong_count_is_an_error(post):
    draws = mixture_draws(post.drop_vars("kappa_treat"), 4)
    np.testing.assert_allclose(draws.eta_kappa, np.repeat(flat(post, "eta_kappa0"), 4, axis=1))
    with pytest.raises(ValueError, match="expected 2"):
        mixture_draws(post, 3)
    with pytest.raises(KeyError, match="logit_p0"):
        mixture_draws(post.drop_vars("logit_p0"))


def test_kept_draws_stay_paired(post):
    draws = mixture_draws(post, max_draws=10, seed=1)
    np.testing.assert_allclose(draws.eta_kappa, mixture_draws(post).eta_kappa[draws.index])
    assert len(set(draws.index)) == 10
