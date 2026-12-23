"""Mathematical invariants and agreement between numerical backends."""
import numpy as np
import pytest
import pytensor.tensor as pt
from numpy.testing import assert_allclose

from unwrap.link import numpy as np_links
from unwrap.link import pymc as pt_links
from unwrap.link.bambi import LINKS


@pytest.mark.parametrize("name", ["modulo", "circular_modulo", "atan2"])
def test_wrapping_preserves_direction_and_periodicity(name):
    angles = np.array([-20.1, -np.pi, -0.1, 0, np.pi, 19.3])
    wrap = getattr(np_links, name)
    wrapped = wrap(angles)
    assert_allclose(np.exp(1j * wrapped), np.exp(1j * angles), atol=1e-13)
    assert_allclose(np.exp(1j * wrap(angles + 8 * np.pi)),
                    np.exp(1j * wrapped), atol=1e-13)
    lower, upper = (0, 2 * np.pi) if name == "modulo" else (-np.pi, np.pi)
    assert np.all((wrapped >= lower) & (wrapped <= upper))


def test_circular_modulo_boundary_convention():
    assert_allclose(np_links.circular_modulo(np.array([-np.pi, np.pi, 3 * np.pi])), -np.pi)


@pytest.mark.parametrize("name", sorted(np_links.LINKS))
def test_backend_and_bambi_link_agreement(name):
    eta = np.array([-6.0, -0.2, 0.0, 0.8, 6.0])
    expected = np_links.LINKS[name].linkinv(eta)
    assert_allclose(pt_links.LINKS[name].linkinv(pt.as_tensor_variable(eta)).eval(), expected, atol=1e-12)
    assert_allclose(LINKS[name].linkinv(eta), expected, atol=1e-12)
    assert_allclose(LINKS[name].linkinv_backend(pt.as_tensor_variable(eta)).eval(), expected, atol=1e-12)


@pytest.mark.parametrize("backend", ["numpy", "pymc"])
def test_identity_link_leaves_predictor_unchanged(backend):
    eta = np.array([-20.1, -np.pi, 0.0, np.pi, 19.3])
    links = np_links if backend == "numpy" else pt_links
    out = links.LINKS["identity"].linkinv(eta)
    if backend == "pymc":
        out = pt.as_tensor_variable(out).eval()
    assert_allclose(out, eta)


@pytest.mark.parametrize("name", ["softplus"])
def test_positive_link_roundtrip(name):
    eta = np.linspace(-10, 10, 21)
    for backend in (np_links, pt_links):
        link = backend.LINKS[name]
        positive = link.linkinv(eta)
        result = link.link(positive)
        if backend is pt_links:
            positive, result = positive.eval(), result.eval()
        assert np.all(positive > 0)
        assert_allclose(result, eta, atol=1e-10)


@pytest.mark.parametrize("backend", [np_links, pt_links])
def test_softplus_extreme_inputs_stay_finite(backend):
    eta = np.array([-100.0, 0.0, 100.0, 1000.0])
    mu = backend.softplus(eta)
    if backend is pt_links:
        mu = mu.eval()
    assert np.isfinite(mu).all()
    assert np.all(mu > 0)
    assert_allclose(mu, np.logaddexp(0, eta), rtol=1e-12)
    recovered = backend.inverse_softplus(mu)
    if backend is pt_links:
        recovered = recovered.eval()
    assert_allclose(recovered, eta, atol=1e-12)


@pytest.mark.parametrize("backend", [np_links, pt_links])
def test_logit_roundtrip_and_extreme_inputs(backend):
    def value(x):
        return x.eval() if backend is pt_links else x

    assert backend.inv_logit is backend.inverse_logit
    eta = np.array([-700.0, -30.0, -1.0, 0.0, 1.0, 10.0])
    p = value(backend.LINKS["logit"].linkinv(eta))
    assert np.all((p > 0) & (p < 1))
    assert_allclose(value(backend.LINKS["logit"].link(p)), eta, atol=1e-10)
    assert_allclose(value(backend.logit(np.array([0.5, 0.8]))), [0.0, np.log(4.0)], atol=1e-12)
    assert_allclose(value(backend.inverse_logit(np.array([-1000.0, 1000.0]))), [0.0, 1.0])


def test_symbolic_inverse_softplus_gradient_at_large_input():
    mu = pt.dscalar("mu")
    derivative = pt.grad(pt_links.inverse_softplus(mu), mu)
    assert_allclose(derivative.eval({mu: 1000.0}), 1.0, atol=1e-12)


def test_public_registry_names_and_bambi_exports():
    from unwrap.link import bambi as bambi_links
    expected = {
        "identity",
        "softplus", "logexpm1", "log1pexp", "logit",
        "modulo", "mod", "shifted_modulo", "shift_mod", "rotated_modulo",
        "rot_mod", "circular_modulo", "circ_mod", "rectifier", "relu", "atan2",
    }
    assert set(np_links.LINKS) == set(pt_links.LINKS) == set(LINKS) == expected
    for name in expected:
        assert getattr(bambi_links, name) is LINKS[name]
        assert LINKS[name].name == name


@pytest.mark.parametrize("alias,canonical", [
    ("logexpm1", "softplus"), ("log1pexp", "softplus"),
    ("mod", "modulo"),
    ("shifted_modulo", "circular_modulo"), ("shift_mod", "circular_modulo"),
    ("rotated_modulo", "circular_modulo"), ("rot_mod", "circular_modulo"),
    ("circ_mod", "circular_modulo"), ("relu", "rectifier"),
])
def test_aliases_use_the_canonical_transforms(alias, canonical):
    for backend in (np_links, pt_links):
        assert backend.LINKS[alias].link is backend.LINKS[canonical].link
        assert backend.LINKS[alias].linkinv is backend.LINKS[canonical].linkinv


@pytest.mark.parametrize("backend", [np_links, pt_links])
def test_inv_softplus_is_the_mathematical_inverse(backend):
    """inv_softplus is an alias of inverse_softplus, never 1 / softplus."""
    assert backend.inv_softplus is backend.inverse_softplus
    kappa = np.array([1e-3, 0.5, 1.0, 2.0, 15.0, 300.0])
    eta = backend.inv_softplus(kappa)
    back = backend.softplus(eta)
    if backend is pt_links:
        back = back.eval()
    assert_allclose(back, kappa, rtol=1e-12)


def test_reciprocal_softplus_is_gone():
    import unwrap.link as link_pkg
    from unwrap.link import bambi as bambi_links
    for module in (np_links, pt_links, link_pkg, bambi_links):
        assert not hasattr(module, "reciprocal_softplus")
        assert not hasattr(module, "inverse_reciprocal_softplus")
    for registry in (np_links.LINKS, pt_links.LINKS, LINKS):
        assert "reciprocal_softplus" not in registry
        assert "inv_softplus" not in registry
