"""Vectorised circular-statistics primitives shared by the research notebooks."""
import math

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import simpson

from unwrap.bootstrap import (
    bootstrap_histogram,
    bootstrap_kde,
    bootstrap_mean,
    bootstrap_statistic,
    bootstrap_mean_vector,
    hierarchical_bootstrap,
    resample_groups,
    sorted_groups,
)
from unwrap.circular import (
    circ_dist,
    circular_mean,
    resultant_length,
    wrap_0_2pi,
    wrap_pi,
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
    concentration_from_resultant_length,
    resultant_length_from_concentration,
    sector_probability,
    vonmises_kde,
    vonmises_logpdf,
    vonmises_pdf,
)


# ---------------------------------------------------------------------------
# Wrapping
# ---------------------------------------------------------------------------

def test_wrap_pi_bounds():
    x = np.array([-4 * np.pi, -np.pi, 0, 0.5, np.pi, 2 * np.pi, 3 * np.pi, 10.0])
    w = wrap_pi(x)
    assert (w >= -np.pi).all() and (w <= np.pi).all()
    # +pi maps to the closed -pi end
    assert wrap_pi(np.pi) == pytest.approx(-np.pi)


def test_wrap_0_2pi():
    w = wrap_0_2pi(np.array([0, 1, 2 * np.pi, -1, 3 * np.pi]))
    assert (w >= 0).all() and (w <= 2 * np.pi).all()


def test_wrap_pi_formula():
    x = np.linspace(-10 * np.pi, 10 * np.pi, 2000)
    assert np.allclose(wrap_pi(x), (x + np.pi) % (2 * np.pi) - np.pi)


def test_circ_dist_symmetry_and_fold():
    a = np.array([0.0, 0.5, 3.0])
    b = np.array([0.1, 1.5, 3.2])
    assert np.allclose(circ_dist(a, b), circ_dist(b, a))
    # a raw gap > pi folds back to the short arc
    assert circ_dist(0.0, 3.2) == pytest.approx(2 * np.pi - 3.2)


# ---------------------------------------------------------------------------
# Moments
# ---------------------------------------------------------------------------

def test_circular_mean_averages_directions():
    assert circular_mean(np.array([0.1, 0.1])) == pytest.approx(0.1)
    assert circular_mean(np.array([0.2, -0.2])) == pytest.approx(0.0, abs=1e-12)
    # angles on both sides of the seam
    assert circular_mean(np.array([-3.1, -3.0, 3.0, 3.1])) == pytest.approx(-np.pi, abs=1e-12)


def test_circular_mean_negative_pi_range():
    m = circular_mean(np.array([3.0, 3.05]))
    assert -np.pi <= m <= np.pi
    assert m == pytest.approx(3.02, abs=0.05)


def test_resultant_length_limits():
    assert resultant_length(np.array([0.0, 0.0, 0.01])) == pytest.approx(1.0, abs=1e-3)
    assert resultant_length(np.array([0, 0, np.pi, np.pi])) == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# Densities / kappa
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("kappa", [0.1, 1.0, 5.0])
def test_vonmises_pdf_integrates_to_one(kappa):
    t = np.linspace(-np.pi, np.pi, 40001)
    assert simpson(vonmises_pdf(t, 0.4, kappa), x=t) == pytest.approx(1.0, rel=1e-4)


def test_vonmises_kde_positive_and_bimodal_support():
    rng = np.random.default_rng(0)
    data = rng.normal(0.0, 0.1, 200)
    pts = np.linspace(-np.pi, np.pi, 721)
    d = vonmises_kde(data, pts, kappa=8.0)
    assert (d > 0).all()
    assert d.argmin() != d.argmax()  # has a bump and a valley


def test_resultant_length_of_numbers_and_arrays():
    k = np.concatenate([[0.0, np.inf], np.geomspace(1e-8, 1e12, 200)]).reshape(2, -1)
    lengths = resultant_length_from_concentration(k)
    np.testing.assert_array_equal(
        lengths, [[resultant_length_from_concentration(v) for v in row] for row in k])
    assert isinstance(resultant_length_from_concentration(2.0), float)
    assert isinstance(concentration_from_resultant_length(0.5), float)
    assert concentration_from_resultant_length(np.full((2, 3), 0.5)).shape == (2, 3)
    for bad in (-1.0, np.nan):
        with pytest.raises(ValueError):
            resultant_length_from_concentration(np.array([1.0, bad]))


def test_resultant_length_limits_and_stability():
    assert resultant_length_from_concentration(np.array([0.0]))[0] == pytest.approx(0.0)
    assert resultant_length_from_concentration(np.array([1.0]))[0] == pytest.approx(0.44638996, rel=1e-6)
    # scaled bessel keeps large kappa finite (naive i1/i0 would overflow)
    assert np.isfinite(resultant_length_from_concentration(np.array([1e6]))).all()


@pytest.mark.parametrize("R", [0.2, 0.5, 0.9, 0.99])
def test_kappa_from_R_roundtrip(R):
    k = concentration_from_resultant_length(np.array([R]))[0]
    assert resultant_length_from_concentration(np.array([k]))[0] == pytest.approx(R, rel=1e-6)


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
    np.testing.assert_allclose(wrap_pi(np.array(circ_hdi(x, prob)) - m),
                               shortest_interval(wrap_pi(x - m), prob), atol=1e-12)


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
    assert abs(wrap_pi(m - lo)) < 0.5 and abs(wrap_pi(hi - m)) < 0.5


def test_circ_xerr_from_interval():
    m, lo, hi = circ_hdi_centered(np.random.default_rng(2).normal(0.0, 0.2, 5000), 0.95)
    wlo, whi = circ_xerr_from_interval(m, lo, hi)
    assert wlo > 0 and whi > 0
    # half-widths are the wrapped angular distance, in degrees
    assert wlo == pytest.approx(abs(np.degrees(wrap_pi(m - lo))))
    assert whi == pytest.approx(abs(np.degrees(wrap_pi(hi - m))))


# ---------------------------------------------------------------------------
# Bootstrap / posterior helpers
# ---------------------------------------------------------------------------

def test_bootstrap_mean_vector():
    y = np.random.default_rng(3).normal(0.5, 0.2, 50)
    direction, length = bootstrap_mean_vector(y, n_boot=200)
    assert direction.shape == length.shape == (200,)
    assert length.mean() == pytest.approx(np.exp(-0.2 ** 2 / 2), abs=0.02) and (length <= 1).all()
    assert direction.std() == pytest.approx(0.2 / np.sqrt(50), rel=0.3)
    assert [a.size for a in bootstrap_mean_vector([], n_boot=10)] == [0, 0]


def test_hierarchical_bootstrap_of_several_conditions():
    rng = np.random.default_rng(4)
    group = np.repeat([f"g{i}" for i in range(12)], 90)
    condition = np.tile(["a", "b", "c"], 360)
    group_offset = rng.normal(0, 0.1, 12)[np.repeat(np.arange(12), 90)]
    shift = {"a": 0.0, "b": 1.0, "c": 3.1}
    y = np.array([shift[c] for c in condition]) + group_offset + rng.normal(0, 0.2, 1080)
    y[:5] = np.nan
    out = hierarchical_bootstrap(y, group, condition, n_boot=100)
    assert list(out) == ["a", "b", "c"]
    for c, (direction, length) in out.items():
        error = np.angle(np.exp(1j * (direction - shift[c])))
        # the uncertainty of 12 groups that differ, not of 360 headings
        assert abs(error.mean()) < 0.1 and 0.015 < error.std() < 0.05
        assert (length > 0.98).all()
    # the groups are drawn once for all conditions, so their differences are paired
    shifts = np.angle(np.exp(1j * (out["b"][0] - out["a"][0])))
    assert shifts.std() < 0.8 * np.hypot(out["a"][0].std(), out["b"][0].std())


def test_hierarchical_bootstrap_without_conditions():
    y = np.random.default_rng(0).vonmises(1.0, 5.0, 60)
    group = np.repeat(np.arange(6), 10)
    direction, length = hierarchical_bootstrap(y, group, n_boot=30)
    one = hierarchical_bootstrap(y, group, np.full(60, "x"), n_boot=30)["x"]
    np.testing.assert_array_equal(direction, one[0])
    np.testing.assert_array_equal(length, one[1])


def test_bootstrap_mean_matches_a_loop():
    rng = np.random.default_rng(5)
    values, group = rng.normal(size=(23, 4)), rng.integers(8, 13, 23)
    one = bootstrap_mean(values, n_boot=130, seed=2)
    np.testing.assert_allclose(
        one, bootstrap_statistic(values, lambda v: v.mean(axis=0), 130, seed=2), atol=1e-14)
    # groups first, then rows, and every drawn group counts the same
    groups = [values[group == g] for g in np.unique(group)]
    seeds = np.random.default_rng(2).integers(0, np.iinfo(np.int32).max, size=130)
    loop = [np.mean([g.mean(axis=0) for g in resample_groups(groups, np.random.default_rng(s))],
                    axis=0) for s in seeds]
    np.testing.assert_allclose(bootstrap_mean(values, group, n_boot=130, seed=2), loop, atol=1e-14)
    assert bootstrap_mean(np.arange(5.0), n_boot=7).shape == (7,)


def test_bootstrap_densities_of_groups():
    rng = np.random.default_rng(6)
    y = np.append(rng.vonmises(3.0, 2.0, 300), np.nan)   # crosses the seam
    group = np.append(np.repeat(np.arange(10), 30), 0)
    centers, histograms = bootstrap_histogram(y, 12, group, n_boot=200)
    assert histograms.shape == (200, 12)
    np.testing.assert_allclose(histograms.sum(axis=1) * (2 * np.pi / 12), 1.0)
    np.testing.assert_allclose(histograms.mean(axis=0),
                               np.histogram(wrap_pi(y[:-1]), 12, (-np.pi, np.pi), density=True)[0],
                               atol=0.02)
    kde = bootstrap_kde(y, centers, 10.0, group, n_boot=200)
    np.testing.assert_allclose(kde.mean(axis=0), vonmises_kde(y[:-1], centers, 10.0), atol=0.02)
    with pytest.raises(ValueError):
        bootstrap_kde([np.nan], centers, 10.0)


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
    got = sector_probability(mu, kappa, half, center)
    assert got == pytest.approx(_sector_by_quadrature(mu, kappa, half, center), abs=1e-7)


def test_sector_probability_uniform_and_limits():
    half = np.deg2rad([0, 5, 45, 90, 180, 200])
    # Uniform headings (kappa = 0 or uniform weight 1) give the sector's share.
    np.testing.assert_allclose(sector_probability(0.3, 0.0, half), np.minimum(half, np.pi) / np.pi,
                               atol=1e-12)
    np.testing.assert_allclose(sector_probability(0.3, 5.0, half, uniform_weight=1.0),
                               np.minimum(half, np.pi) / np.pi, atol=1e-12)
    assert sector_probability(1.0, 50.0, np.pi) == 1.0
    assert sector_probability(1.0, 50.0, 0.0) == 0.0


def test_sector_probability_mixture_and_broadcasting():
    mu = np.array([0.0, 0.5, -2.5])[:, None]
    kappa = np.array([1.0, 4.0])[None, :]
    half = np.deg2rad(30)
    w = 0.2
    got = sector_probability(mu, kappa, half, uniform_weight=w)
    assert got.shape == (3, 2)
    want = (1 - w) * sector_probability(mu, kappa, half) + w * half / np.pi
    np.testing.assert_allclose(got, want)


def test_density_at_a_target():
    # Values quoted on the docs page and in the paper.
    assert vonmises_pdf(0.0, 0.0, 10.0) == pytest.approx(1.245019, abs=1e-6)
    assert vonmises_pdf(np.deg2rad(180), np.deg2rad(210), 3.0) == pytest.approx(0.438187, abs=1e-6)
    assert vonmises_pdf(0.0, 0.3, 0.0) == pytest.approx(1 / (2 * np.pi))
    # Finite where a plain I0 would overflow.
    assert np.isfinite(vonmises_pdf(0.0, 0.0, 5000.0))


def test_density_is_finite_at_high_concentration():
    kappa = np.array([0.0, 5.0, 5000.0])
    np.testing.assert_allclose(vonmises_pdf(0.1, 0.1, kappa),
                               np.exp(vonmises_logpdf(0.1, 0.1, kappa)), rtol=1e-12)


def test_circular_mean_along_an_axis():
    a = np.random.default_rng(3).uniform(2.5, 4.0, (4, 9))
    rows = circular_mean(a, axis=1)
    np.testing.assert_allclose(rows, [circular_mean(row) for row in a], atol=1e-14)
    assert isinstance(circular_mean(a), float)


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
    np.testing.assert_allclose(resultant_length_from_concentration(kappa), i1(kappa) / i0(kappa))
    assert np.isfinite(resultant_length_from_concentration(1e4))


def test_bootstrap_groups_can_be_dates_or_missing():
    y = np.array([0.1, 0.2, 1.0, 1.1, 2.0])
    names = np.array(["a", "a", "b", "b", None], dtype=object)
    dates = pd.to_datetime(["2020-01-01", "2020-01-01", "2020-01-02", "2020-01-02", None])
    known = slice(None, 4)
    for draw in (bootstrap_mean, hierarchical_bootstrap):
        expected = draw(y[known], names[known], n_boot=50)
        for group in (names, dates):
            result = draw(y, group, n_boot=50)
            assert np.array_equal(np.asarray(result), np.asarray(expected))


@pytest.mark.parametrize("prob", [0.5, 0.95])
def test_circular_band_is_the_shortest_interval(prob):
    """Draws with a long tail to one side tell a shortest interval from an equal-tailed one."""
    from unwrap.intervals import circular_band
    draws = np.random.default_rng(0).exponential(0.2, (4000, 1))
    _, lo, hi = circular_band(np.angle(np.exp(1j * (draws + 3.0))), prob=prob)
    start, stop = shortest_interval(draws[:, 0], prob)
    assert hi[0] - lo[0] == pytest.approx(stop - start, abs=0.01)


def test_circ_hdi_centered_of_missing_draws_is_missing():
    assert np.isnan(circ_hdi_centered([0.1, 0.2, np.nan], 0.9)).all()
