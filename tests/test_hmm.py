"""The hidden Markov model of directed and undirected steps (``unwrap.hmm``)."""
import itertools

import numpy as np
import pytest
from scipy.stats import vonmises

jax = pytest.importorskip("jax")

from unwrap.hmm import (log_likelihood, pack_sequences, predict_directed, simulate_switching,  # noqa: E402
                        smooth_directed)
from unwrap.integrals.adaptive.jax import enable_x64  # noqa: E402
from unwrap.mixture import vonmises_uniform_logpdf  # noqa: E402

SEQUENCE = np.repeat([0, 1, 2, 3, 4], [5, 1, 7, 4, 2])


@pytest.fixture(autouse=True)
def double_precision():
    with enable_x64(True):
        yield


@pytest.fixture
def parameters():
    """Headings, and parameters that differ between sequences."""
    rng = np.random.default_rng(1)
    per_sequence = (rng.uniform(-1, 1, 5), rng.uniform(0.5, 6, 5), rng.uniform(0.2, 0.9, 5),
               rng.uniform(0.1, 0.95, 5))
    return rng.uniform(-np.pi, np.pi, len(SEQUENCE)), *(p[SEQUENCE] for p in per_sequence)


def orders(y, mu, kappa, w, persistence):
    """Every order of components in one sequence, and its joint density with the headings."""
    share = np.array([w[0], 1 - w[0]])
    move = persistence[0] * np.eye(2) + (1 - persistence[0]) * share
    density = np.stack([vonmises.pdf(y, kappa[0], mu[0]), np.full(len(y), 1 / (2 * np.pi))])
    for s in itertools.product((0, 1), repeat=len(y)):
        yield np.array(s), (share[s[0]] * np.prod(density[list(s), np.arange(len(y))])
                            * np.prod([move[a, b] for a, b in zip(s, s[1:])]))


def test_likelihood_is_the_sum_over_all_orders(parameters):
    total = sum(np.log(sum(p for _, p in orders(*(x[SEQUENCE == r] for x in parameters))))
                for r in np.unique(SEQUENCE))
    assert np.isclose(float(log_likelihood(*parameters, pack_sequences(SEQUENCE))), total, rtol=1e-12)


def test_smoothing_is_the_sum_over_all_orders(parameters):
    found = np.asarray(smooth_directed(*parameters, pack_sequences(SEQUENCE)))
    for r in np.unique(SEQUENCE):
        s, p = zip(*orders(*(x[SEQUENCE == r] for x in parameters)))
        expected = np.average(np.array(s) == 0, axis=0, weights=p)
        np.testing.assert_allclose(found[SEQUENCE == r], expected, rtol=1e-10)


def test_prediction_uses_only_earlier_steps(parameters):
    found = np.asarray(predict_directed(*parameters, pack_sequences(SEQUENCE)))
    y, mu, kappa, w, persistence = (x[SEQUENCE == 2] for x in parameters)
    steps = found[SEQUENCE == 2]
    assert np.isclose(steps[0], w[0])
    for t in range(1, len(y)):
        s, p = zip(*orders(*(x[:t] for x in (y, mu, kappa, w, persistence))))
        last = np.average(np.array(s)[:, -1] == 0, weights=p)
        assert np.isclose(steps[t], persistence[0] * last + (1 - persistence[0]) * w[0])


def test_without_persistence_it_is_the_mixture(parameters):
    y, mu, kappa, w, _ = parameters
    expected = vonmises_uniform_logpdf(y, mu, kappa, w).sum()
    assert np.isclose(float(log_likelihood(y, mu, kappa, w, 0.0, pack_sequences(SEQUENCE))), expected)


def test_the_likelihood_works_under_jit_and_has_a_gradient(parameters):
    y, mu, kappa, w, persistence = parameters
    sequences = pack_sequences(SEQUENCE)

    def value(p, sequences):
        return log_likelihood(y, mu, kappa, w, p, sequences)

    slope = float(jax.jit(jax.grad(value))(0.5, sequences))
    assert np.isclose(slope, float(value(0.5 + 1e-5, sequences) - value(0.5 - 1e-5, sequences)) / 2e-5, rtol=1e-5)


def test_every_step_has_one_cell():
    sequences = pack_sequences(SEQUENCE)
    assert sorted(sequences.cell[sequences.cell >= 0]) == list(range(len(SEQUENCE)))
    assert sorted(sequences.cell[sequences.start]) == [0, 5, 6, 13, 17]
    with pytest.raises(ValueError, match="consecutive"):
        pack_sequences([0, 1, 0])
    with pytest.raises(ValueError, match="one value per step"):
        pack_sequences([])


def test_simulated_steps_switch_as_often_as_the_model_says():
    sequence = np.repeat([0, 1], 50_000)
    w, persistence = 0.7, 0.9
    y, directed = simulate_switching(sequence, 0.5, 8.0, w, persistence, np.random.default_rng(2))
    assert abs(directed.mean() - w) < 0.02
    ends = ~directed[1:][directed[:-1]]
    assert abs(ends.mean() - (1 - persistence) * (1 - w)) < 0.003
    assert abs(np.angle(np.exp(1j * y[directed]).mean()) - 0.5) < 0.02
    assert abs(np.exp(1j * y[~directed]).mean()) < 0.02
