"""Regression tests for the von Mises component's heading densities and goal-sector probabilities.

Panel c drops the uniform component and the mixture weight. The fixtures keep a
fitted mixture weight so the tests confirm it has no effect on the outputs.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr
from scipy.integrate import quad, trapezoid
from scipy.stats import vonmises

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
from bat_homing import layout_data as layout  # noqa: E402
from bat_homing import posthoc  # noqa: E402
from unwrap.link.numpy import softplus  # noqa: E402


# The first state alone contains the 90% HDI. A 95% interval must include both.
STATE_COUNTS = [74, 6]


def expected_summary(draws):
    return [np.average(draws, weights=STATE_COUNTS), draws[0], draws[0]]


@pytest.fixture
def predictions(monkeypatch):
    # Two joint states with positively correlated mixture weight and concentration.
    # The control mean bearing straddles the ±180° seam.
    state = np.repeat([0, 1], STATE_COUNTS)
    mu = np.deg2rad(np.array([[178, -179, -3, 178], [-178, -173, 3, -178]])[state])
    kappa = np.array([[1, 3, 9, 1], [9, 11, 1, 9]])[state]
    omega = np.array([[0.2, 0.3, 0.8, 0.2], [0.8, 0.9, 0.2, 0.8]])[state]
    monkeypatch.setattr(layout, "population_parameters", lambda *_: (mu, kappa))
    levels = [1, 2, 3, 4]
    data = layout.mixture_predictions(None, levels, dict.fromkeys(levels, 1), posthoc)
    return data, mu[[0, -1]], kappa[[0, -1]]


def test_draw_weighted_component_densities_and_intervals(predictions):
    data, mu, kappa = predictions
    angle = data["density_bearings"]
    goal_draws = []
    for i, level in enumerate([1, 2, 3, 4]):
        mixture = vonmises.pdf(angle, kappa[:, i, None], loc=mu[:, i, None])
        curve = data["density_profiles"][level]
        np.testing.assert_allclose(curve["mean"], np.average(mixture, axis=0, weights=STATE_COUNTS))
        np.testing.assert_allclose(curve["lo"], mixture[0])
        np.testing.assert_allclose(curve["hi"], mixture[0])

        assert trapezoid(curve["mean"], angle) == pytest.approx(1)
        goal = mixture[:, angle == 0].ravel()
        goal_draws.append(goal)
        np.testing.assert_allclose(data["density_at_zero_by_treatment"][level], expected_summary(goal))
    for level, draws in enumerate(goal_draws[1:], start=2):
        difference = draws - goal_draws[0]
        np.testing.assert_allclose(data["full_contrasts"][level], expected_summary(difference), atol=1e-14)


def sector_integral(mu, kappa, half_width=90):
    """Independent quadrature of the von Mises component over a goal sector."""
    bound = half_width * np.pi / 180
    return quad(lambda x: vonmises.pdf(x, kappa, loc=mu), -bound, bound)[0]


@pytest.mark.parametrize("half_width", [30, 90])
def test_population_sector_contrasts_are_paired_in_each_draw(predictions, half_width):
    data, mu, kappa = predictions
    assert layout.PANEL_C_HDI_PROB == 0.90
    assert data["goal_window_half_width_degrees"] == 90
    windows = data["goal_window_summaries_by_half_width_degrees"]
    assert data["goal_window_groups"] == windows[90]["goal_window_groups"]
    assert data["goal_window_contrasts"] == windows[90]["goal_window_contrasts"]
    sector = windows[half_width]
    group_draws = []
    for i, level in enumerate([1, 2, 3, 4]):
        draws = np.array([sector_integral(m, k, half_width)
                          for m, k in zip(mu[:, i], kappa[:, i], strict=True)])
        group_draws.append(draws)
        np.testing.assert_allclose(sector["goal_window_groups"][level], expected_summary(draws), atol=1e-14)
    for level, draws in enumerate(group_draws[1:], start=2):
        delta = draws - group_draws[0]
        np.testing.assert_allclose(sector["goal_window_contrasts"][level], expected_summary(delta), atol=1e-14)


def test_pooled_model_contrast_is_covered_eyes_minus_its_own_control():
    state = np.repeat([0, 1], STATE_COUNTS)
    values = {"mu0": [.1, -.2], "eta_kappa0": [4., 3.], "logit_p0": [1., 2.]}
    effects = {"mu_treat": [.3, .1], "kappa_treat": [-1.5, -.5], "beta_treat": [2., -2.]}
    posterior = xr.Dataset(
        {name: (("chain", "draw"), np.array(v)[state][None]) for name, v in values.items()}
        | {name: (("chain", "draw", "effect"), np.array(v)[state][None, :, None])
           for name, v in effects.items()})
    bearings = np.linspace(-np.pi, np.pi, 361)
    predictions = layout.pooled_model_predictions(posterior, bearings)
    contrasts = predictions["goal_window_contrasts"]
    assert set(contrasts) == {30, 90}
    mu = np.array(values["mu0"])
    eta = np.array(values["eta_kappa0"])
    for half_width, summary in contrasts.items():
        control, covered = (
            np.array([sector_integral(m, k, half_width) for m, k in zip(a, softplus(b), strict=True)])
            for a, b in ((mu, eta), (mu + effects["mu_treat"], eta + effects["kappa_treat"])))
        np.testing.assert_allclose(summary, expected_summary(covered - control), atol=1e-10)
    for name, i in (("control", 0), ("covered", 1)):
        density = vonmises.pdf(bearings, softplus(eta + i * np.array(effects["kappa_treat"]))[:, None],
                               loc=(mu + i * np.array(effects["mu_treat"]))[:, None])
        np.testing.assert_allclose(predictions["density_profiles"][name]["mean"],
                                   np.average(density, axis=0, weights=STATE_COUNTS))


def individual_posterior(tag_index, mu, kappa, weight):
    state = np.repeat([0, 1], STATE_COUNTS)
    directed_share = weight[state][:, tag_index]
    return xr.Dataset({
        "mu": (("chain", "draw", "mu_dim_0"), mu[state][:, tag_index][None]),
        "kappa": (("chain", "draw", "kappa_dim_0"), kappa[state][:, tag_index][None]),
        "p_goal": (("chain", "draw", "p_goal_dim_0", "p_goal_dim_1"),
                   np.stack([directed_share, 1 - directed_share], axis=-1)[None]),
    })


def test_each_fitted_bat_is_counted_once_in_its_observed_treatment():
    # A and B share a treatment but differ in their individual effects. Each is
    # observed a different number of times, and labels appear in non-model order.
    tag_index = np.array([1, 0, 1, 2, 0, 1])
    tags = np.array(["a", "b", "c"])
    groups = [1, 1, 3]
    observed = pd.DataFrame({"tag": tags[tag_index], "treatment": np.array(groups)[tag_index]},
                            index=[29, 13, 7, 31, 9, 3])
    mu = np.array([[0.1, 1.4, 2.9], [-0.5, 0.1, -2.9]])
    kappa = np.array([[9., 2., 5.], [2., 9., 4.]])
    weight = np.array([[0.9, 0.2, 0.], [0.3, 0.8, 0.]])
    posterior = individual_posterior(tag_index, mu, kappa, weight)
    bearings = np.deg2rad(np.arange(-180, 181))
    predictions = layout.individual_predictions(posterior, observed, posthoc, bearings)
    rows = predictions["goal_window_by_bat"]
    curves = predictions["individual_density_profiles"]
    assert set(curves) == {1, 3}
    assert set(curves[1]) == {"a", "b"}
    assert list(curves[3]) == ["c"]
    assert [row["tag"] for row in rows] == list(tags)
    assert [row["treatment"] for row in rows] == groups
    for i, row in enumerate(rows):
        draws = np.array([sector_integral(m, k)
                          for m, k in zip(mu[:, i], kappa[:, i], strict=True)])
        np.testing.assert_allclose([row["mean"], row["lo"], row["hi"]], expected_summary(draws))
    # Bat c has a mixture weight of zero, but panel c reads only its
    # von Mises component, which points away from the goal.
    assert rows[2]["mean"] < 0.01
    observed.loc[7, "treatment"] = 4
    with pytest.raises(ValueError, match="more than one treatment"):
        layout.individual_predictions(posterior, observed, posthoc, bearings)


def test_exemplars_use_each_treatments_ranks_and_individual_joint_posteriors():
    # Six ranked controls include ties at the low and lower-middle ranks.
    # The other groups have odd and even sizes and different sets of bats.
    labels = np.array(["broad-b", "broad-a", "mid-b", "mid-a", "high", "upper-mid"])
    group_members = [[0, 1, 2, 3, 4, 5], [0, 1, 2, 4, 5], [0, 2, 4, 5], [0, 3, 5]]
    index = np.concatenate(group_members)
    groups = np.repeat([1, 2, 3, 4], [len(members) for members in group_members])
    tags = np.array([f"{group}-{label}" for group, label in zip(groups, labels[index], strict=True)])
    # Mix group order and repeat observations. Ranking is over bats, not observations.
    tag_index = np.r_[np.arange(len(tags))[::-1], 0, 4, 2, 3, 0, 5]
    observed = pd.DataFrame({"tag": tags[tag_index], "treatment": groups[tag_index]})
    mu = np.array([[0., 0., .22, .22, -.16, -.12],
                   [0., 0., -.65, -.65, .95, .6]])[:, index] + .04 * groups
    kappa = np.array([[3., 3., 2., 2., 9., 8.],
                      [3., 3., 7., 7., 3., 4.]])[:, index]
    weight = np.array([[0., 0., .25, .25, .85, .65],
                       [0., 0., .70, .70, .25, .35]])[:, index]
    posterior = individual_posterior(tag_index, mu, kappa, weight)
    angle = np.deg2rad(np.arange(-180, 181))
    predictions = layout.individual_predictions(posterior, observed, posthoc, angle)
    grouped = predictions["individual_density_profiles"]
    assert {level: list(profiles) for level, profiles in grouped.items()} == {
        1: ["1-mid-a", "1-broad-a", "1-upper-mid"],
        2: ["2-mid-b", "2-broad-b", "2-upper-mid"],
        3: ["3-mid-b", "3-broad-b", "3-upper-mid"],
        4: ["4-mid-a", "4-broad-b", "4-upper-mid"],
    }
    for curves in grouped.values():
        for tag, profile in curves.items():
            i = np.flatnonzero(tags == tag)[0]
            mixture = vonmises.pdf(angle, kappa[:, i, None], loc=mu[:, i, None])
            np.testing.assert_allclose(profile["mean"], np.average(mixture, axis=0, weights=STATE_COUNTS))
            np.testing.assert_allclose(profile["lo"], mixture[0])
            np.testing.assert_allclose(profile["hi"], mixture[0])
            assert trapezoid(profile["mean"], angle) == pytest.approx(1)
