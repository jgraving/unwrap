"""The hidden Markov model of directed and undirected steps (``unwrap.hmm``)."""
import itertools

import numpy as np
import pytest
from scipy.stats import vonmises

jax = pytest.importorskip("jax")

from unwrap.hmm import (log_likelihood, pack_runs, predict_directed, simulate_switching,  # noqa: E402
                        smooth_directed)
from unwrap.integrals.adaptive.jax import enable_x64  # noqa: E402
from unwrap.mixture import vonmises_uniform_logpdf  # noqa: E402

RUN = np.repeat([0, 1, 2, 3, 4], [5, 1, 7, 4, 2])


@pytest.fixture(autouse=True)
def double_precision():
    with enable_x64(True):
        yield


@pytest.fixture
def parameters():
    """Headings, and parameters that differ between runs."""
    rng = np.random.default_rng(1)
    per_run = (rng.uniform(-1, 1, 5), rng.uniform(0.5, 6, 5), rng.uniform(0.2, 0.9, 5),
               rng.uniform(0.1, 0.95, 5))
    return rng.uniform(-np.pi, np.pi, len(RUN)), *(p[RUN] for p in per_run)


def sequences(y, mu, kappa, w, persistence):
    """Every sequence of components of one run, and its joint density with the headings."""
    share = np.array([w[0], 1 - w[0]])
    move = persistence[0] * np.eye(2) + (1 - persistence[0]) * share
    density = np.stack([vonmises.pdf(y, kappa[0], mu[0]), np.full(len(y), 1 / (2 * np.pi))])
    for s in itertools.product((0, 1), repeat=len(y)):
        yield np.array(s), (share[s[0]] * np.prod(density[list(s), np.arange(len(y))])
                            * np.prod([move[a, b] for a, b in zip(s, s[1:])]))


def test_likelihood_is_the_sum_over_all_sequences(parameters):
    total = sum(np.log(sum(p for _, p in sequences(*(x[RUN == r] for x in parameters))))
                for r in np.unique(RUN))
    assert np.isclose(float(log_likelihood(*parameters, pack_runs(RUN))), total, rtol=1e-12)


def test_smoothing_is_the_sum_over_all_sequences(parameters):
    found = np.asarray(smooth_directed(*parameters, pack_runs(RUN)))
    for r in np.unique(RUN):
        s, p = zip(*sequences(*(x[RUN == r] for x in parameters)))
        expected = np.average(np.array(s) == 0, axis=0, weights=p)
        np.testing.assert_allclose(found[RUN == r], expected, rtol=1e-10)


def test_prediction_uses_only_earlier_steps(parameters):
    found = np.asarray(predict_directed(*parameters, pack_runs(RUN)))
    y, mu, kappa, w, persistence = (x[RUN == 2] for x in parameters)
    steps = found[RUN == 2]
    assert np.isclose(steps[0], w[0])
    for t in range(1, len(y)):
        s, p = zip(*sequences(*(x[:t] for x in (y, mu, kappa, w, persistence))))
        last = np.average(np.array(s)[:, -1] == 0, weights=p)
        assert np.isclose(steps[t], persistence[0] * last + (1 - persistence[0]) * w[0])


def test_without_persistence_it_is_the_mixture(parameters):
    y, mu, kappa, w, _ = parameters
    expected = vonmises_uniform_logpdf(y, mu, kappa, w).sum()
    assert np.isclose(float(log_likelihood(y, mu, kappa, w, 0.0, pack_runs(RUN))), expected)


def test_the_likelihood_works_under_jit_and_has_a_gradient(parameters):
    y, mu, kappa, w, persistence = parameters
    runs = pack_runs(RUN)

    def value(p, runs):
        return log_likelihood(y, mu, kappa, w, p, runs)

    slope = float(jax.jit(jax.grad(value))(0.5, runs))
    assert np.isclose(slope, float(value(0.5 + 1e-5, runs) - value(0.5 - 1e-5, runs)) / 2e-5, rtol=1e-5)


def test_every_step_has_one_cell():
    runs = pack_runs(RUN)
    assert sorted(runs.cell[runs.cell >= 0]) == list(range(len(RUN)))
    assert sorted(runs.cell[runs.start]) == [0, 5, 6, 13, 17]
    with pytest.raises(ValueError, match="consecutive"):
        pack_runs([0, 1, 0])
    with pytest.raises(ValueError, match="one value per step"):
        pack_runs([])


def test_simulated_steps_switch_as_often_as_the_model_says():
    run = np.repeat([0, 1], 50_000)
    w, persistence = 0.7, 0.9
    y, directed = simulate_switching(run, 0.5, 8.0, w, persistence, np.random.default_rng(2))
    assert abs(directed.mean() - w) < 0.02
    ends = ~directed[1:][directed[:-1]]
    assert abs(ends.mean() - (1 - persistence) * (1 - w)) < 0.003
    assert abs(np.angle(np.exp(1j * y[directed]).mean()) - 0.5) < 0.02
    assert abs(np.exp(1j * y[~directed]).mean()) < 0.02
