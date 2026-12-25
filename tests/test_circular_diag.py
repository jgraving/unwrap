"""Circular r_hat/ESS in ``circular_summary`` (issue #117).

``circ_diag="circular"`` mirrors the R twins' ``diagnose_fit`` treatment
of angular variables: ``r_hat``, ESS and ``mcse_mean`` on the deviations
from the circular mean of all chains pooled, wrapped to ``[-pi, pi)``. These tests pin the
Python side against that contract (including agreement with the R
implementation itself when Rscript is available) and keep the default
arviz-0.23 verbatim behaviour behind ``circ_diag="linear"``.
"""
from __future__ import annotations

import numpy as np
import pytest

from unwrap.circular import wrap_pi
from unwrap.diagnostics import circular_summary


def _idata(arr):
    import arviz as az
    return az.from_dict({"posterior": {"mu": np.asarray(arr, float)}})


def _seam_fixture():
    """Chains ONE circularly, read as two modes by the linear diagnostics.

    Chains 1-2 straddle the +-pi seam around the circle point pi; chains
    3-4 sit just inside the same cluster. Circularly a single cluster;
    linearly the straddling chains store a mean near 0 and read as a
    second mode far from the others.
    """
    rng = np.random.default_rng(11)
    c12 = wrap_pi(rng.vonmises(0.0, 25.0, (2, 1500)) + np.pi)
    c34 = wrap_pi(rng.vonmises(0.0, 200.0, (2, 1500)) + (np.pi - 0.3))
    return np.vstack([c12, c34])


def _ar_fixture():
    """Autocorrelated chains (HMC-like) diffusing through the +-pi seam."""
    rng = np.random.default_rng(4)
    z = np.empty((4, 1500))
    z[:, 0] = 0.05 * rng.normal(size=4)
    for t in range(1, z.shape[1]):
        z[:, t] = 0.9 * z[:, t - 1] + 0.05 * rng.normal(size=4)
    return wrap_pi(z + (np.pi - 0.02))


def test_circ_diag_circular_differs_from_linear_at_the_seam():
    idata = _idata(_seam_fixture())
    lin = circular_summary(idata, circ_var_names=["mu"], circ_diag="linear")
    cir = circular_summary(idata, circ_var_names=["mu"],
                           circ_diag="circular")
    # Same draws: the diagnostics must genuinely differ, and the linear
    # r_hat reads the fake seam split while the circular one is calmer.
    assert lin.loc["mu", "r_hat"] > 1.01
    assert cir.loc["mu", "r_hat"] < lin.loc["mu", "r_hat"]
    assert (cir.loc["mu", "ess_bulk"] != lin.loc["mu", "ess_bulk"])


def test_circ_diag_is_rotation_invariant():
    arr = _seam_fixture()
    a = circular_summary(_idata(arr), circ_var_names=["mu"],
                         circ_diag="circular")
    b = circular_summary(_idata(wrap_pi(arr + 0.9)), circ_var_names=["mu"],
                         circ_diag="circular")
    # The centred deviations are identical under rotation, so R-hat and
    # ESS are too (up to rounding).
    assert a.loc["mu", "ess_bulk"] == pytest.approx(b.loc["mu", "ess_bulk"],
                                                    abs=1e-2)
    assert a.loc["mu", "r_hat"] == pytest.approx(b.loc["mu", "r_hat"],
                                                 abs=1e-3)


def test_circ_diag_default_is_circular_and_validates():
    idata = _idata(_seam_fixture())
    default = circular_summary(idata, circ_var_names=["mu"])
    circular = circular_summary(idata, circ_var_names=["mu"],
                                circ_diag="circular")
    assert default.equals(circular)
    # "linear" still reproduces arviz 0.23: plain r_hat on the raw angles.
    import arviz as az
    linear = circular_summary(idata, circ_var_names=["mu"],
                              circ_diag="linear")
    assert linear.loc["mu", "r_hat"] == pytest.approx(
        round(float(az.rhat(_seam_fixture())), 3), abs=1e-3)
    with pytest.raises(ValueError, match="circ_diag"):
        circular_summary(idata, circ_var_names=["mu"], circ_diag="sine")


def _whole_turn_fixture():
    """Four well-mixed chains on one direction, two of them a turn away.

    This is what an identity-link (or any) von Mises regression coefficient
    can do, because the likelihood is periodic in mu: chains 3-4 settle
    on the same direction as chains 1-2, plus 2*pi.
    """
    rng = np.random.default_rng(7)
    arr = 2.5 + 0.1 * rng.normal(size=(4, 1000))
    arr[2:] += 2 * np.pi
    return arr


def test_circular_rhat_ignores_whole_turn_splits():
    from unwrap.diagnostics import circular_ess, circular_rhat
    import arviz as az

    arr = _whole_turn_fixture()
    assert float(az.rhat(arr)) > 1.5          # linear R-hat: "unconverged"
    assert circular_rhat(arr) < 1.01          # circular R-hat: converged
    assert circular_ess(arr, "bulk") > 2000
    assert circular_ess(arr, "tail") > 1000
    s = circular_summary(_idata(arr), circ_var_names=["mu"])
    assert s.loc["mu", "r_hat"] < 1.01


def test_circular_rhat_flags_chains_on_different_directions():
    from unwrap.diagnostics import circular_rhat

    rng = np.random.default_rng(8)
    arr = 0.1 * rng.normal(size=(4, 1000))
    arr[2:] += 1.5                            # genuinely different direction
    assert circular_rhat(arr) > 1.1


def test_circular_rhat_flags_chains_at_opposite_directions_at_any_origin():
    """One pooled centre: opposite chains stay apart after centring."""
    from unwrap.diagnostics import circular_rhat

    rng = np.random.default_rng(0)
    arr = rng.vonmises(0.0, 50.0, (4, 1000))
    arr[2:] = wrap_pi(arr[2:] + np.pi)
    for rot in (0, 15, 30, 45, 90, 137):
        assert circular_rhat(wrap_pi(arr + np.deg2rad(rot))) > 1.5


def test_circular_rhat_passes_well_mixed_near_uniform_draws():
    from unwrap.diagnostics import circular_rhat

    rng = np.random.default_rng(1)
    assert circular_rhat(rng.uniform(-np.pi, np.pi, (4, 1000))) < 1.01


def _ar_chains(mu, rng, sd=0.15, rho=0.7, shape=(4, 1000)):
    """Gaussian AR(1) chains around ``mu``, with known ESS."""
    z = np.empty(shape)
    z[:, 0] = sd * rng.normal(size=shape[0])
    innov = sd * np.sqrt(1 - rho ** 2) * rng.normal(size=shape)
    for t in range(1, shape[1]):
        z[:, t] = rho * z[:, t - 1] + innov[:, t]
    return mu + z


@pytest.mark.parametrize("mu", [0.0, np.pi - 0.3, np.pi])
def test_circular_ess_matches_known_ess_at_the_seam(mu):
    """Bulk ESS of AR(1) chains is about n (1 - rho) / (1 + rho) = 706.

    Wrapping alone overstates it near +-pi (draws jumping across the seam
    look independent); the centred ESS does not.
    """
    import arviz as az
    from unwrap.diagnostics import circular_ess

    rng = np.random.default_rng(3)
    true_ess = 4000 * (1 - 0.7) / (1 + 0.7)
    ess = [circular_ess(wrap_pi(_ar_chains(mu, rng))) for _ in range(20)]
    assert np.median(ess) == pytest.approx(true_ess, rel=0.1)
    if mu == np.pi:
        wrapped = [float(az.ess(wrap_pi(_ar_chains(mu, rng)))) for _ in range(20)]
        assert np.median(wrapped) > 2 * true_ess


def test_circular_mcse_ignores_2pi_shifts():
    from unwrap.diagnostics import circular_ess, circular_mcse
    from scipy import stats as scs

    arr = _whole_turn_fixture()
    one_turn = arr.copy()
    one_turn[2:] -= 2 * np.pi
    assert circular_mcse(arr) == pytest.approx(circular_mcse(one_turn), rel=1e-9)
    expected = (scs.circstd(arr, high=np.pi, low=-np.pi)
                / np.sqrt(circular_ess(arr, "mean")))
    assert circular_mcse(arr) == pytest.approx(expected, rel=1e-9)


def test_circular_rhat_and_ess_validate_input():
    from unwrap.diagnostics import circular_ess, circular_rhat

    one_chain = _whole_turn_fixture()[0]
    # A 1-D input is read as a single chain.
    np.testing.assert_equal(circular_rhat(one_chain),
                            circular_rhat(one_chain[np.newaxis]))
    with pytest.raises(ValueError):
        circular_rhat(np.zeros((2, 2, 10)))
    with pytest.raises(ValueError, match="method"):
        circular_ess(one_chain, "median")


def _find_rscript():
    import shutil
    cand = shutil.which("Rscript")
    return cand if cand and __import__("pathlib").Path(cand).exists() else None


def test_circ_diag_matches_r_twin(tmp_path):
    """Python circular r_hat/ESS == the R twins' formulas on one fixture."""
    rscript = _find_rscript()
    if rscript is None:
        pytest.skip("Rscript not available")
    import pathlib
    import subprocess

    arr = _ar_fixture()  # [chain, draw] in Python
    x_iter_chain = np.asarray(arr).T  # [iteration, chain] for R
    csv = tmp_path / "draws.csv"
    np.savetxt(csv, x_iter_chain, delimiter=",")

    # Extract Rhat_unwrap verbatim from the shared R helpers.
    helpers = (pathlib.Path(__file__).resolve().parents[1] / "R" /
               "diagnostics.R").read_text()
    start = helpers.find("Rhat_unwrap = function")
    assert start != -1, "Rhat_unwrap not found in R/diagnostics.R"
    ob = helpers.find("{", start)
    depth, i = 0, ob
    while True:
        if helpers[i] == "{":
            depth += 1
        elif helpers[i] == "}":
            depth -= 1
            if depth == 0:
                break
        i += 1
    rhat_src = helpers[start:i + 1]
    start = helpers.find("circular_mcse <- function")
    assert start != -1, "circular_mcse not found in R/diagnostics.R"
    end = helpers.find("\n}\n", start)
    rhat_src += "\n" + helpers[start:end + 3]
    (tmp_path / "rhat.R").write_text(
        "library(posterior)\n"
        "wrap_pi <- function(x) (x + pi) %% (2 * pi) - pi\n"
        "circular_mean <- function(a) atan2(mean(sin(a)), mean(cos(a)))\n"
        + rhat_src + "\n")

    runner = tmp_path / "run.R"
    runner.write_text(
        "args <- commandArgs(trailingOnly = TRUE)\n"
        "source(args[1])\n"
        "x <- as.matrix(read.csv(args[2], header = FALSE))\n"
        "writeLines(sprintf('%.10f', Rhat_unwrap(x))[1])\n"
        "writeLines(sprintf('%.10f', "
        "posterior::ess_bulk(wrap_pi(x - circular_mean(x))))[1])\n"
        "writeLines(sprintf('%.10f', circular_mcse(x)))\n")
    proc = subprocess.run([rscript, str(runner), str(tmp_path / "rhat.R"),
                           str(csv)], cwd=str(tmp_path), capture_output=True,
                          text=True)
    if proc.returncode != 0:
        pytest.skip(f"Rscript failed: {proc.stderr.strip()[:200]}")
    r_rhat, r_ess, r_mcse = (float(v) for v in proc.stdout.split())

    got = circular_summary(_idata(arr), circ_var_names=["mu"],
                           circ_diag="circular")
    # Same formulas; arviz and posterior implement split-rhat and Geyer
    # ESS independently, so allow implementation noise, not semantics.
    assert got.loc["mu", "r_hat"] == pytest.approx(r_rhat, abs=5e-4)
    assert got.loc["mu", "ess_bulk"] == pytest.approx(r_ess, rel=0.25)
    from unwrap.diagnostics import circular_mcse
    assert circular_mcse(arr) == pytest.approx(r_mcse, rel=0.05)


def _labelled_idata():
    """A categorical-coded variable whose coordinates are level names."""
    import arviz as az
    rng = np.random.default_rng(1)
    t = np.stack([rng.vonmises(m, 50, (4, 500)) for m in (0.1, 1.0, 2.0)], -1)
    return t, az.from_dict(
        {"posterior": {"treatment": t, "Intercept": rng.vonmises(3.0, 50, (4, 500))}},
        coords={"treatment_dim": ["2", "3", "4"]},
        dims={"treatment": ["treatment_dim"]})


def test_circular_rows_follow_coordinate_labels():
    """treatment[4] is the level named 4, not the third position."""
    from unwrap.diagnostics import circular_ess
    from unwrap.intervals import circ_hdi

    t, idata = _labelled_idata()
    s = circular_summary(idata, circ_var_names=["treatment", "Intercept"])
    for k, level in enumerate(("2", "3", "4")):
        lo, hi = circ_hdi(t[..., k].ravel(), 0.94)
        row = s.loc[f"treatment[{level}]"]
        assert row["hdi_3%"] == pytest.approx(lo, abs=1e-3)
        assert row["hdi_97%"] == pytest.approx(hi, abs=1e-3)
        assert row["ess_tail"] == pytest.approx(circular_ess(t[..., k], "tail"))


def test_circular_summary_prints_the_circular_values():
    """The displayed table is the stored one (no cached linear copy)."""
    _, idata = _labelled_idata()
    s = circular_summary(idata, circ_var_names=["Intercept"])
    assert type(s) is __import__("pandas").DataFrame
    shown = s.to_string()
    assert f"{s.loc['Intercept', 'mean']:.3f}" in shown


def test_circular_rhat_is_not_rounded_below_the_gate():
    from unwrap.diagnostics import circular_rhat

    _, idata = _labelled_idata()
    s = circular_summary(idata, circ_var_names=["Intercept"])
    assert s.loc["Intercept", "r_hat"] == circular_rhat(
        idata.posterior["Intercept"].values)


def test_missing_circular_row_raises():
    _, idata = _labelled_idata()
    import arviz as az
    idata2 = az.from_dict({"posterior": {"mu": np.zeros((2, 50))}})
    with pytest.raises(KeyError):
        circular_summary(idata2, circ_var_names=["nope"])
