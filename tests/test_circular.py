"""Vectorised circular-statistics primitives shared by the research notebooks."""
import math

import numpy as np
import pytest
from scipy.integrate import simpson

from unwrap.bootstrap import (
    bootstrap_statistic,
    bootstrap_track_condition,
    hierarchical_bootstrap_group,
    resample_groups,
    sorted_groups,
)
from unwrap.circular import (
    circ_dist,
    circ_mean,
    circ_mod,
    circular_mean,
    resultant_length_angles,
    wrap_0_2pi,
)
from unwrap.intervals import (
    circ_hdi,
    circ_hdi_centered,
    circ_xerr_from_interval,
    linear_hdi,
    linear_hdi_mean,
)
from unwrap.posterior import stack_draws, stack_posterior_1d
from unwrap.vonmises import (
    A_of_kappa,
    sector_probability,
    von_mises_kde,
    vonmises_interval_mass,
    vonmises_kappa_from_R,
    vonmises_logpdf,
    vonmises_pdf,
)


# ---------------------------------------------------------------------------
# Wrapping
# ---------------------------------------------------------------------------

def test_wrap_pi_bounds():
    x = np.array([-4 * np.pi, -np.pi, 0, 0.5, np.pi, 2 * np.pi, 3 * np.pi, 10.0])
    w = circ_mod(x)
    assert (w >= -np.pi).all() and (w <= np.pi).all()
    # +pi maps to the closed -pi end
    assert circ_mod(np.pi) == pytest.approx(-np.pi)


def test_wrap_0_2pi():
    w = wrap_0_2pi(np.array([0, 1, 2 * np.pi, -1, 3 * np.pi]))
    assert (w >= 0).all() and (w <= 2 * np.pi).all()


def test_circ_mod_matches_notebook_identity():
    # The notebooks defined  (x + pi) % (2 pi) - pi  -- identical.
    x = np.linspace(-10 * np.pi, 10 * np.pi, 2000)
    assert np.allclose(circ_mod(x), (x + np.pi) % (2 * np.pi) - np.pi)


def test_circ_dist_symmetry_and_fold():
    a = np.array([0.0, 0.5, 3.0])
    b = np.array([0.1, 1.5, 3.2])
    assert np.allclose(circ_dist(a, b), circ_dist(b, a))
    # a raw gap > pi folds back to the short arc
    assert circ_dist(0.0, 3.2) == pytest.approx(2 * np.pi - 3.2)


# ---------------------------------------------------------------------------
# Moments
# ---------------------------------------------------------------------------

def test_circ_mean_periodic_identity():
    assert circ_mean(np.array([0.1, 0.1])) == pytest.approx(0.1)
    # symmetric pair about 0 -> 0 (mod 2pi)
    v = circ_mean(np.array([0.2, -0.2]))
    assert min(v, 2 * np.pi - v) < 1e-9


def test_circ_mean_winds_around():
    # angles clustered across the -pi/pi seam still average correctly (no seam bias)
    a = np.array([-3.0, -2.9, -2.8, -2.7])
    assert circ_mod(circ_mean(a)) == pytest.approx(-2.85, abs=0.01)


def test_circular_mean_negative_pi_range():
    m = circular_mean(np.array([3.0, 3.05]))
    assert -np.pi <= m <= np.pi
    assert m == pytest.approx(3.02, abs=0.05)


def test_resultant_length_limits():
    assert resultant_length_angles(np.array([0.0, 0.0, 0.01])) == pytest.approx(1.0, abs=1e-3)
    assert resultant_length_angles(np.array([0, 0, np.pi, np.pi])) == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# Densities / kappa
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("kappa", [0.1, 1.0, 5.0])
def test_vonmises_pdf_integrates_to_one(kappa):
    t = np.linspace(-np.pi, np.pi, 40001)
    assert simpson(vonmises_pdf(t, 0.4, kappa), x=t) == pytest.approx(1.0, rel=1e-4)


def test_von_mises_kde_positive_and_bimodal_support():
    rng = np.random.default_rng(0)
    data = rng.normal(0.0, 0.1, 200)
    pts = np.linspace(-np.pi, np.pi, 721)
    d = von_mises_kde(data, pts, kappa=8.0)
    assert (d > 0).all()
    assert d.argmin() != d.argmax()  # has a bump and a valley


def test_A_of_kappa_equals_the_scalar_ratio():
    from unwrap.vonmises import bessel_ratio

    k = np.concatenate([[0.0, np.inf], np.geomspace(1e-8, 1e12, 200)]).reshape(2, -1)
    expected = np.array([[bessel_ratio(v) for v in row] for row in k])
    np.testing.assert_array_equal(A_of_kappa(k), expected)
    assert float(A_of_kappa(2.0)) == bessel_ratio(2.0)
    for bad in (-1.0, np.nan):
        with pytest.raises(ValueError):
            A_of_kappa(np.array([1.0, bad]))


def test_A_of_kappa_limits_and_stability():
    assert A_of_kappa(np.array([0.0]))[0] == pytest.approx(0.0)
    assert A_of_kappa(np.array([1.0]))[0] == pytest.approx(0.44638996, rel=1e-6)
    # scaled bessel keeps large kappa finite (naive i1/i0 would overflow)
    assert np.isfinite(A_of_kappa(np.array([1e6]))).all()


@pytest.mark.parametrize("R", [0.2, 0.5, 0.9, 0.99])
def test_kappa_from_R_roundtrip(R):
    k = vonmises_kappa_from_R(np.array([R]))[0]
    assert A_of_kappa(np.array([k]))[0] == pytest.approx(R, rel=1e-6)


# ---------------------------------------------------------------------------
# Credible intervals
# ---------------------------------------------------------------------------

def test_linear_hdi_covers_center():
    s = np.linspace(0, 1, 101)
    lo, hi = linear_hdi(s, 0.95)
    assert lo <= 0.5 <= hi


def test_linear_hdi_empty():
    lo, hi = linear_hdi(np.array([]), 0.95)
    assert np.isnan(lo) and np.isnan(hi)


def shortest_interval(x, prob):
    """The HDI by trying every interval, to check ArviZ's result against."""
    x = sorted(x)
    gap = min(math.floor(prob * len(x)), len(x) - 1)
    return min(((x[i], x[i + gap]) for i in range(len(x) - gap)), key=lambda ab: ab[1] - ab[0])


def test_hdi_known_answers():
    assert linear_hdi([10, 0, 1, 2, 3], 0.6) == (0, 3)
    assert linear_hdi([0, 5, 6, 7, 20], 0.5) == (5, 7)
    # Around 180 degrees, with an outlier: the interval crosses the seam.
    lo, hi = circ_hdi(np.radians([170, 175, 180, 185, 190, 0]), 0.7)
    np.testing.assert_allclose(np.degrees([lo, hi]) % 360, [170, 190])


@pytest.mark.parametrize("n", [1, 2, 9, 10, 1001, 4000])
@pytest.mark.parametrize("prob", [0.5, 0.89, 0.9, 0.95])
def test_hdi_is_the_shortest_interval(n, prob):
    x = np.random.default_rng(n).normal(3.0, 0.4, n)
    expected = shortest_interval(x, prob)
    assert linear_hdi(x, prob) == expected
    assert linear_hdi_mean(x, prob) == (x.mean(), *expected)
    m = circular_mean(x)
    np.testing.assert_allclose(circ_mod(np.array(circ_hdi(x, prob)) - m),
                               shortest_interval(circ_mod(x - m), prob), atol=1e-12)


def test_linear_hdi_along_an_axis():
    x = np.random.default_rng(3).gamma(2.0, size=(200, 3, 4))
    lo, hi = linear_hdi(x, 0.9, axis=0)
    assert lo.shape == hi.shape == (3, 4)
    for i, j in np.ndindex(3, 4):
        assert (lo[i, j], hi[i, j]) == linear_hdi(x[:, i, j], 0.9)
    np.testing.assert_array_equal(linear_hdi(np.moveaxis(x, 0, 2), 0.9, axis=2), (lo, hi))


def test_linear_hdi_nan():
    x = np.random.default_rng(4).normal(size=(50, 3))
    x[:7, 1] = np.nan
    x[:, 2] = np.nan
    lo, hi = linear_hdi(x, 0.9, axis=0)
    assert np.isfinite([lo[0], hi[0]]).all() and np.isnan([lo[1:], hi[1:]]).all()
    lo, hi = linear_hdi(x, 0.9, axis=0, skipna=True)
    assert (lo[1], hi[1]) == linear_hdi(x[7:, 1], 0.9)
    assert np.isnan(lo[2]) and np.isnan(hi[2])


def test_circ_hdi_centered_empty_and_range():
    assert np.isnan(circ_hdi_centered([], 0.9)).all()
    m, lo, hi = circ_hdi_centered(np.random.default_rng(5).normal(np.pi, 0.2, 2000), 0.9)
    assert all(-np.pi <= v < np.pi for v in (m, lo, hi)) and lo > hi


def test_circ_hdi_centered_contiguous():
    rng = np.random.default_rng(1)
    m, lo, hi = circ_hdi_centered(rng.normal(1.0, 0.1, 5000), 0.95)
    assert np.isfinite(m) and np.isfinite(lo) and np.isfinite(hi)
    # interval is narrow around the centre in wrapped difference
    assert abs(circ_mod(m - lo)) < 0.5 and abs(circ_mod(hi - m)) < 0.5


def test_circ_xerr_from_interval():
    m, lo, hi = circ_hdi_centered(np.random.default_rng(2).normal(0.0, 0.2, 5000), 0.95)
    wlo, whi = circ_xerr_from_interval(m, lo, hi)
    assert wlo > 0 and whi > 0
    # half-widths are the wrapped angular distance, in degrees
    assert wlo == pytest.approx(abs(np.degrees(circ_mod(m - lo))))
    assert whi == pytest.approx(abs(np.degrees(circ_mod(hi - m))))


# ---------------------------------------------------------------------------
# Bootstrap / posterior helpers
# ---------------------------------------------------------------------------

def test_bootstrap_track_condition_shape_and_range():
    rng = np.random.default_rng(3)
    y = rng.normal(0.5, 0.2, 50)
    mu, R = bootstrap_track_condition(y, B=200, seed=0)
    assert mu.shape == (200,) and R.shape == (200,)
    assert (R >= 0).all() and (R <= 1).all()
    # near-deterministic input -> high mean alignment
    assert R.mean() > 0.9


def test_bootstrap_track_condition_empty():
    mu, R = bootstrap_track_condition(np.array([]), B=10, seed=0)
    assert mu.size == 0 and R.size == 0


def test_hierarchical_bootstrap_group_keys():
    import pandas as pd

    rng = np.random.default_rng(4)
    rows = []
    for t in range(6):
        for c in (0, 1):
            for _ in range(40):
                rows.append(("T0" + str(t), c, rng.normal(0.3 if c == 0 else -0.3, 0.2)))
    df = pd.DataFrame(rows, columns=["Track", "PostStimulus", "HeadingRadians"])
    out = hierarchical_bootstrap_group(df, B=50, seed=0)
    assert set(out) >= {"mu_pre", "mu_post", "R_pre", "R_post", "tracks"}
    assert len(out["tracks"]) == 6
    assert (np.isnan(out["R_pre"]).sum() == 0)
    assert (out["R_pre"] <= 1).all()


def test_hierarchical_bootstrap_group_takes_column_and_condition_names():
    import pandas as pd

    rng = np.random.default_rng(4)
    df = pd.DataFrame({"Track": rng.integers(1, 12, 300), "PostStimulus": rng.integers(0, 2, 300),
                       "HeadingRadians": rng.vonmises(0.3, 2.0, 300)})
    expected = hierarchical_bootstrap_group(df, B=40, seed=0)
    renamed = df.rename(columns={"Track": "Beetle", "PostStimulus": "Light",
                                 "HeadingRadians": "Heading"})
    out = hierarchical_bootstrap_group(renamed, B=40, seed=0, group="Beetle", condition="Light",
                                       heading="Heading", names=("off", "on"))
    assert out["tracks"] == [str(i) for i in range(1, 12)]
    for new, old in (("off", "pre"), ("on", "post")):
        np.testing.assert_array_equal(out[f"mu_{new}"], expected[f"mu_{old}"])
        np.testing.assert_array_equal(out[f"R_{new}"], expected[f"R_{old}"])


def test_bootstrap_statistic_matches_a_loop():
    y = np.arange(20.0)
    rng = np.random.default_rng(3)
    expected = [y[rng.integers(0, 20, 20)].mean() for _ in range(15)]
    np.testing.assert_array_equal(bootstrap_statistic(y, np.mean, 15, seed=3), expected)


def test_resample_groups_draws_groups_then_values():
    groups = [np.full(3, 0.0), np.full(5, 1.0), np.arange(10.0, 14.0), np.array([])]
    for seed in range(20):
        out = resample_groups(groups, np.random.default_rng(seed))
        assert len(out) == len(groups)
        for sample in out:
            # every sample comes from one group and keeps that group's size
            assert any(len(sample) == len(g) and np.isin(sample, g).all() for g in groups)


def test_stack_posterior_1d_missing_raises():
    import xarray as xr

    post = xr.DataArray(np.ones((2, 3)), dims=("chain", "draw"), name="a").to_dataset()
    with pytest.raises(KeyError):
        stack_posterior_1d(post, "nope")


def test_sorted_groups_numeric_then_lexical():
    assert sorted_groups(["3", "1", "2", "10"]) == ["1", "2", "3", "10"]
    assert sorted_groups(["b", "a", "c"]) == ["a", "b", "c"]


# ---------------------------------------------------------------------------
# von Mises log-density
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("kappa", [0.5, 2.0, 8.0])
def test_vonmises_logpdf_matches_scipy(kappa):
    from scipy.stats import vonmises as sc_vm
    th = np.linspace(-np.pi, np.pi, 9, endpoint=False)
    got = vonmises_logpdf(th, 0.4, kappa)
    want = sc_vm.logpdf(th, kappa=kappa, loc=0.4)
    np.testing.assert_allclose(got, want, rtol=1e-10, atol=1e-12)


def test_vonmises_logpdf_stable_at_large_kappa():
    # the plain-pdf path overflows around kappa ~ 700; the log-density must
    # stay finite at the concentrations the fitted studies actually reach
    kappa = 1000.0
    got = vonmises_logpdf(0.0, 0.0, kappa)
    assert np.isfinite(got)
    # peak log pdf = kappa - log(2 pi) - log I0(kappa); with the asymptotic
    # log I0(k) = k - 0.5 log(2 pi k) - 1/(8k) + O(k^-2) that is
    # 0.5 log(kappa / (2 pi)) - 1/(8 kappa) + O(k^-2)
    expected = 0.5 * np.log(kappa / (2.0 * np.pi)) - 1.0 / (8.0 * kappa)
    assert got == pytest.approx(expected, abs=1e-6)


def test_vonmises_logpdf_periodic_in_angles():
    a, m = 3 * np.pi / 2, 3 * np.pi / 2
    assert vonmises_logpdf(a, m - 2 * np.pi, 5.0) == pytest.approx(
        vonmises_logpdf(a, m, 5.0))


def test_vonmises_logpdf_exponentiates_to_pdf():
    th = np.array([0.0, 0.7, -1.9])
    np.testing.assert_allclose(
        np.exp(vonmises_logpdf(th, 0.0, 3.0)),
        vonmises_pdf(th, 0.0, 3.0), rtol=1e-10, atol=1e-12)


def test_vonmises_logpdf_vectorised_kappa():
    got = vonmises_logpdf(0.0, 0.0, np.array([1.0, 4.0]))
    assert got.shape == (2,)
    assert got[0] == pytest.approx(vonmises_logpdf(0.0, 0.0, 1.0))


def test_circular_band_is_continuous_across_seam():
    from unwrap.intervals import circular_band
    rng = np.random.default_rng(0)
    x = np.linspace(-1, 1, 101)
    truth = np.pi - 0.3 + 0.8 * x            # crosses +pi at x = 0.375
    draws = np.angle(np.exp(1j * (truth + rng.normal(0, 0.1, (2000, 1)))))
    center, lo, hi = circular_band(draws, prob=0.9)
    # no 2*pi jumps along the grid, and the centre tracks the truth
    assert np.max(np.abs(np.diff(center))) < 0.1
    assert np.allclose(np.angle(np.exp(1j * (center - truth))), 0, atol=0.02)
    # the band brackets the centre with the expected half-width
    assert np.all(lo < center) and np.all(center < hi)
    assert np.allclose(hi - lo, 2 * 1.645 * 0.1, rtol=0.1)


def test_circular_band_rejects_1d():
    from unwrap.intervals import circular_band
    with pytest.raises(ValueError):
        circular_band(np.zeros(10))


# ---------------------------------------------------------------------------
# Goal-directed summaries: sector probability and target density
# ---------------------------------------------------------------------------

def _sector_by_quadrature(mu, kappa, half, center=0.0, n=20001):
    t = np.linspace(-half, half, n)
    return np.trapezoid(np.exp(kappa * np.cos(center + t - mu))
                        / (2 * np.pi * np.i0(kappa)), t)


@pytest.mark.parametrize("mu,kappa,half,center", [
    (0.0, 10.0, np.deg2rad(5), 0.0),
    (np.deg2rad(30), 3.0, np.deg2rad(45), 0.0),
    (np.deg2rad(170), 4.0, np.deg2rad(30), 0.0),       # mean near the seam
    (np.pi - 0.05, 2.0, 0.3, -np.pi + 0.05),           # sector crosses +/-pi
    (np.deg2rad(-120), 0.5, np.deg2rad(90), np.deg2rad(200)),
    (5 * np.pi, 6.0, 1.0, np.pi),                       # unwrapped mean
])
def test_sector_probability_matches_quadrature(mu, kappa, half, center):
    from unwrap.vonmises import sector_probability
    got = sector_probability(mu, kappa, half, center)
    assert got == pytest.approx(_sector_by_quadrature(mu, kappa, half, center), abs=1e-7)


def test_sector_probability_uniform_and_limits():
    from unwrap.vonmises import sector_probability
    half = np.deg2rad([0, 5, 45, 90, 180, 200])
    # Uniform headings (kappa = 0 or uniform weight 1) give the sector's share.
    np.testing.assert_allclose(sector_probability(0.3, 0.0, half), np.minimum(half, np.pi) / np.pi,
                               atol=1e-12)
    np.testing.assert_allclose(sector_probability(0.3, 5.0, half, uniform_weight=1.0),
                               np.minimum(half, np.pi) / np.pi, atol=1e-12)
    assert sector_probability(1.0, 50.0, np.pi) == 1.0
    assert sector_probability(1.0, 50.0, 0.0) == 0.0


def test_sector_probability_mixture_and_broadcasting():
    from unwrap.vonmises import sector_probability
    mu = np.array([0.0, 0.5, -2.5])[:, None]
    kappa = np.array([1.0, 4.0])[None, :]
    half = np.deg2rad(30)
    w = 0.2
    got = sector_probability(mu, kappa, half, uniform_weight=w)
    assert got.shape == (3, 2)
    want = (1 - w) * sector_probability(mu, kappa, half) + w * half / np.pi
    np.testing.assert_allclose(got, want)


def test_target_density_values():
    from unwrap.vonmises import target_density
    # Values quoted on the docs page and in the paper.
    assert target_density(0.0, 10.0) == pytest.approx(1.245019, abs=1e-6)
    assert target_density(np.deg2rad(210), 3.0, np.deg2rad(180)) == pytest.approx(0.438187, abs=1e-6)
    assert target_density(0.3, 0.0) == pytest.approx(1 / (2 * np.pi))
    assert target_density(0.3, 8.0, uniform_weight=1.0) == pytest.approx(1 / (2 * np.pi))
    # Finite where a plain I0 would overflow.
    assert np.isfinite(target_density(0.0, 5000.0))


def test_density_is_finite_at_high_concentration():
    kappa = np.array([0.0, 5.0, 5000.0])
    np.testing.assert_allclose(vonmises_pdf(0.1, 0.1, kappa),
                               np.exp(vonmises_logpdf(0.1, 0.1, kappa)), rtol=1e-12)


def test_circular_mean_along_an_axis():
    a = np.random.default_rng(3).uniform(2.5, 4.0, (4, 9))
    rows = circular_mean(a, axis=1)
    np.testing.assert_allclose(rows, [circular_mean(row) for row in a], atol=1e-14)
    np.testing.assert_allclose(wrap_0_2pi(rows), circ_mean(a, axis=1), atol=1e-14)
    assert isinstance(circular_mean(a), float)


def test_interval_mass_runs_counterclockwise_across_the_seam():
    mu, kappa = np.array([np.pi, 0.3]), np.array([4.0, 1.0])
    inside = vonmises_interval_mass(2.5, -2.5, mu, kappa)
    np.testing.assert_allclose(
        inside, sector_probability(mu, kappa, np.pi - 2.5, center=np.pi), atol=1e-14)
    np.testing.assert_allclose(inside + vonmises_interval_mass(-2.5, 2.5, mu, kappa), 1.0)


def test_stack_draws_puts_the_draws_first():
    import xarray as xr

    values = np.arange(24).reshape(3, 2, 4)
    da = xr.DataArray(values, dims=("obs", "chain", "draw"))
    draws = stack_draws(da)
    np.testing.assert_array_equal(draws, values.reshape(3, 8).T)
    assert draws.dtype == float
    np.testing.assert_array_equal(stack_draws(da, [5, 0]), draws[[5, 0]])


def test_mean_resultant_length_matches_the_bessel_ratio():
    from scipy.special import i0, i1

    kappa = np.array([0.0, 0.5, 2.0, 30.0])
    np.testing.assert_allclose(A_of_kappa(kappa), i1(kappa) / i0(kappa))
    assert np.isfinite(A_of_kappa(1e4))
