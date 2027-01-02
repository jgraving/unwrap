"""How much of the approach response each mediator carries.

:func:`approach_decomposition` runs these steps:

1. draw zebras from the population (:func:`draw_new_individuals`);
2. split the approach's effect on their following among the factors
   (:func:`unwrap.mediation.split_effect`), with :func:`mean_response` as the
   model's prediction for a table of steps.
"""
from dataclasses import dataclass

import numpy as np
from scipy.special import i0e

from unwrap.intervals import linear_hdi
from unwrap.mediation import split_effect
from unwrap.vonmises import resultant_length_from_concentration

from ..models import KAPPA_LINK, KAPPA_TERMS, kappa_from_eta
from ..step_terms import SUMMARY_HDI_PROB, window_density


#: The factors of :func:`approach_decomposition`, in display order: the
#: approach indicator itself (the direct effect) and the mediators. Own speed
#: (with its square) and the neighbors' speed move together as one factor:
#: they are correlated 0.81 over all steps, and how the model splits their credit between
#: them depended on the form of the speed term, while their sum held.
DECOMPOSITION_FACTORS = (("Direct", None),
                         ("Speed", ("SpeedZ", "SpeedSq", "NeighborSpeedZ")),
                         ("Neighbor distance", "DistanceZ"),
                         ("Neighbor alignment", "AlignmentZ"))


@dataclass
class IndividualDraws:
    """Posterior draws of the model for zebras drawn from the population, ``n_individuals`` per draw.

    ``b_mu``, ``b_mu_approach``, ``k0`` and ``k_approach`` have shape (draw,);
    ``slope`` and ``slope_approach`` hold one such array per term. The
    zebras' offsets ``u0``, ``u_approach``, ``u_slope[term]`` and
    ``direction`` have shape (draw, individual)."""
    b_mu: np.ndarray
    b_mu_approach: np.ndarray
    k0: np.ndarray
    k_approach: np.ndarray
    slope: dict
    slope_approach: dict
    u0: np.ndarray
    u_approach: np.ndarray
    u_slope: dict
    direction: np.ndarray


def choose_backend(backend):
    """``"numpy"`` or ``"jax"``; None is ``"jax"`` when JAX is installed."""
    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"
    if backend not in ("numpy", "jax"):
        raise ValueError(f"backend must be 'numpy' or 'jax', got {backend!r}")
    if backend == "jax" and KAPPA_LINK != "log":
        raise ValueError("the JAX backend assumes the log concentration link")
    return backend


def model_factors(post, factors):
    """The ``factors`` that the model has, as ``[(name, columns or None)]``.

    A factor moves one column or several together (own speed and its
    square); it is in the model if its first column is."""
    factors = [(n, None if c is None else ((c,) if isinstance(c, str) else tuple(c)))
               for n, c in factors]
    return [(n, c) for n, c in factors if c is None or f"kappa_{c[0]}" in post]


def draw_new_individuals(post, terms, n_draws, n_individuals, rng):
    """Zebras from the population (:class:`IndividualDraws`) for ``n_draws`` random posterior draws."""
    S = post.sizes["chain"] * post.sizes["draw"]
    d = np.sort(rng.choice(S, min(n_draws, S), replace=False))

    def draws(name):
        if name not in post:
            return np.zeros(d.size)
        return post[name].stack(sample=("chain", "draw")).to_numpy()[..., d].reshape(-1)

    z = rng.standard_normal((2 + len(terms), d.size, n_individuals))
    return IndividualDraws(
        b_mu=draws("Intercept"), b_mu_approach=draws("Approach"),
        k0=draws("kappa_Intercept"), k_approach=draws("kappa_Approach"),
        slope={t: draws(f"kappa_{t}") for t in terms},
        slope_approach={t: draws(f"kappa_Approach:{t}") for t in terms},
        u0=draws("kappa_1|Track_sigma")[:, None] * z[0],
        u_approach=draws("kappa_Approach|Track_sigma")[:, None] * z[1],
        u_slope={t: draws(f"kappa_{t}|Track_sigma")[:, None] * z[2 + q]
                 for q, t in enumerate(terms)},
        direction=rng.vonmises(0.0, draws("1|Track_kappa")[:, None], (d.size, n_individuals)))


def step_state(individuals, steps):
    """The approach indicator of a table of steps, and each term's values."""
    return float(steps["Approach"].iloc[0]), {t: steps[t].to_numpy(float) for t in individuals.slope}


def kappa_and_mu(individuals, state):
    """Concentration and mean direction, (draw, individual, pair) and (draw, individual, 1)."""
    a, x = state
    eta = ((individuals.k0 + individuals.k_approach * a)[:, None, None]
           + individuals.u0[..., None] + individuals.u_approach[..., None] * a)
    for t in individuals.slope:
        xt = x[t][None, None, :]
        slope = (individuals.slope[t] + individuals.slope_approach[t] * a)[:, None, None]
        eta = eta + slope * xt + individuals.u_slope[t][..., None] * xt
    mu = (individuals.b_mu + individuals.b_mu_approach * a)[:, None, None] + individuals.direction[..., None]
    return kappa_from_eta(eta), mu


def jax_arguments(individuals, state):
    """The terms of :func:`kappa_and_mu` before they are expanded over the
    step pairs, as ``decomposition.jax`` takes them."""
    a, x = state
    terms = list(individuals.slope)
    base = (individuals.k0 + individuals.k_approach * a)[:, None] + individuals.u0 + individuals.u_approach * a
    slope = np.array([(individuals.slope[t] + individuals.slope_approach[t] * a)[:, None]
                      + individuals.u_slope[t] for t in terms])
    return (base, slope.reshape(len(terms), *individuals.u0.shape),
            np.array([x[t] for t in terms]).reshape(len(terms), -1),
            (individuals.b_mu + individuals.b_mu_approach * a)[:, None] + individuals.direction)


def mean_response(individuals, state, stat, backend):
    """The response ``stat`` in one state, averaged over zebras and pairs, (draw,)."""
    if backend == "jax":
        from . import jax as decomposition_jax
        return decomposition_jax.level(*jax_arguments(individuals, state), stat)
    kappa, mu = kappa_and_mu(individuals, state)
    if stat == "density":
        return window_density(mu, kappa).mean(axis=(1, 2))
    return (resultant_length_from_concentration(kappa) * np.cos(mu)).mean(axis=(1, 2))


def heading_density(individuals, state, theta, backend):
    """The predictive density of headings at ``theta`` in one state."""
    if backend == "jax":
        from . import jax as decomposition_jax
        return decomposition_jax.density(*jax_arguments(individuals, state), theta)
    kappa, mu = kappa_and_mu(individuals, state)
    return np.array([np.mean(np.exp(kappa * (np.cos(t - mu) - 1.0))
                             / (2 * np.pi * i0e(kappa))) for t in theta])


def approach_decomposition(idata, df, *, stat="density", n_draws=400, n_pairs=800,
                           n_individuals=8, n_match=10, within="interventional",
                           hdi_prob=SUMMARY_HDI_PROB, n_theta=181,
                           seed=0, backend=None, factors=None):
    """Split the approach's total effect on heading concentration: direct, indirect, attributions.

    Following is, with ``stat="density"``, the predictive density of
    headings at the neighbor direction (heading 0, per radian, as in the
    main figure's panels g-j) or, with ``stat="mrl"``, the mean resultant length around
    the neighbor direction, averaged over the variation between zebras (direction offset and
    concentration intercept and slopes drawn from their population
    distributions) on a randomly drawn step. Each step state has four
    factors: the approach indicator (the direct effect) and the three
    mediators, speed, neighbor distance and neighbor alignment.

    The attribution follows causal Shapley values (Heskes et al. 2020,
    NeurIPS, arXiv:2011.01625) under the causal ordering approach ->
    {speed, neighbor distance, neighbor alignment} -> heading
    concentration, with the three mediators as one chain component (no
    known order among them):

    * The mediators move as a block. A pre-approach step ``i`` and a
      post-approach step ``j`` are drawn at random; "mediators pre" reads
      all three from ``i`` and "mediators post" all three from ``j``, so
      both keep the mediators' observed joint distribution. The approach
      and the block share the total effect as a two-player Shapley value:
      ``Direct`` is the approach's average change with the block pre and
      post, and ``Indirect`` (the block's value) is the rest. Together they
      add up to the total effect for every posterior draw.
    * Within the block, the mediators are treated as causally linked
      (``within="interventional"``, the default): when a subset of
      mediators is moved to its post-approach values ``x_S(j)``, the
      others keep the step's own pre-approach values. A mediator then gets
      credit only through its own model terms, so a mediator with no
      effect gets zero even when it is correlated with others (neighbor
      speed is correlated 0.81 with own speed over all steps). Each
      mediator's contribution is its Shapley value within the block,
      averaged over the approach off and on (the Owen value for the
      coalition structure {approach}, {mediators}), so they add up to
      ``Indirect``. ``within="conditional"`` instead treats the
      dependence as confounding and draws the unmoved mediators from a
      pre-approach step among the ``n_match`` nearest in ``x_S``
      (z-scored), an empirical ``p(x_rest | x_S, pre)``; that rule lets
      a correlated mediator carry the others' effect. Direct, Indirect
      and the total are the same under both.

    The per-mediator split is still an attribution, not path-specific
    effects: the mediators have no known order, the focal zebra and its
    neighbors influence each other, and the environment is unmeasured.
    Returns ``{"R": {state: (mean, lo, hi)}, "contrib": DataFrame,
    "theta": grid, "density": {state: density}}`` where ``state`` is
    ``"pre"``, ``"direct"`` (approach on, mediators pre) and ``"post"``.

    ``backend`` evaluates the model with ``"numpy"`` or ``"jax"`` (double
    precision, on a GPU when JAX has one); None uses ``"jax"`` when JAX is
    installed. Both use the same random draws and agree to rounding error.

    ``factors`` replaces :data:`DECOMPOSITION_FACTORS` (same format). The
    random draws are the same for every choice, so the total, direct and
    indirect effects are identical.
    """
    backend = choose_backend(backend)
    post = idata.posterior
    factors = model_factors(post, DECOMPOSITION_FACTORS if factors is None else factors)
    names = [n for n, _ in factors]
    column_of = {n: c for n, c in factors if c}
    # One fixed order (KAPPA_TERMS), so each term gets the same random draws
    # whatever the factor set, and the total, direct and indirect effects
    # agree across factor sets.
    used = {t for c in column_of.values() for t in c if t in df}
    terms = [t for t in KAPPA_TERMS if t in used]

    rng = np.random.default_rng(seed)
    individuals = draw_new_individuals(post, terms, n_draws, n_individuals, rng)
    split = split_effect(
        lambda steps: mean_response(individuals, step_state(individuals, steps), stat, backend),
        df[["Approach", *terms]], "Approach",
        {n: [t for t in c if t in used] for n, c in column_of.items()},
        n_pairs=n_pairs, within=within, n_match=n_match, seed=rng)

    theta = np.linspace(-np.pi, np.pi, n_theta)
    states = {"pre": frozenset(), "direct": frozenset({"Direct"}), "post": frozenset(names)}
    return {"R": {k: (float(split.responses[c].mean()),
                      *linear_hdi(split.responses[c], hdi_prob)) for k, c in states.items()},
            "contrib": split.table(hdi_prob), "theta": theta,
            "density": {k: heading_density(individuals, step_state(individuals, split.pairs.table(c)),
                                           theta, backend)
                        for k, c in states.items()},
            "stat": stat}


def direct_effect_summary(decomposition):
    """The approach decomposition's predictive densities and direct effect, as text.

    The direct effect is the mean of two contrasts: switching the approach
    on with the mediators at their pre-approach values, and with them at
    their post-approach values (posterior means). ``decomposition`` is the
    result of :func:`approach_decomposition`.
    """
    R = decomposition["R"]
    direct = float(decomposition["contrib"].set_index("factor").loc["Direct", "mean"])
    at_pre = R["direct"][0] - R["pre"][0]
    return (f"pre-approach {R['pre'][0]:.3f} -> post-approach {R['post'][0]:.3f} "
            f"(density per radian)\n"
            f"direct effect: {at_pre:+.3f} with the mediators at pre-approach values, "
            f"{2 * direct - at_pre:+.3f} at post-approach values, mean {direct:+.3f}")
