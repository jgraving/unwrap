"""How much of the approach response each mediator carries.

:func:`approach_decomposition` runs these steps:

1. draw new zebras from the population (:func:`_draw_zebras`);
2. draw pairs of pre- and post-approach steps (:func:`_draw_steps`);
3. compute the response in every state, one per subset of factors that are
   moved to their post-approach values;
4. split the total change among the factors (:func:`_shapley_values`) and
   summarize it (:func:`_contribution_table`).
"""
from dataclasses import dataclass
from itertools import combinations
from math import factorial

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.special import i0e

from unwrap.intervals import linear_hdi as _linear_hdi
from unwrap.vonmises import A_of_kappa as _A_of_kappa

from .models import KAPPA_LINK, KAPPA_TERMS, _kappa_of
from .step_terms import SUMMARY_HDI_PROB, _window_density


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
class _Zebras:
    """Posterior draws of the model for new zebras, ``n_zebras`` per draw.

    ``b_mu``, ``b_mu_approach``, ``k0`` and ``k_approach`` have shape (draw,);
    ``slope`` and ``slope_approach`` hold one such array per term. The
    zebras' offsets ``u0``, ``u_approach``, ``u_slope[term]`` and
    ``direction`` have shape (draw, zebra)."""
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


@dataclass
class _Steps:
    """Pairs of a pre-approach and a post-approach step.

    ``columns`` holds each term's values over all steps and ``column_of``
    the columns of each mediator. ``post`` are the rows of the post-approach
    steps. ``unmoved[S]`` are the rows that give the other mediators' values
    when the mediators ``S`` are moved to their post-approach values."""
    columns: dict
    column_of: dict
    post: np.ndarray
    unmoved: dict

    def values(self, moved):
        """The approach indicator and each term's values with ``moved`` post."""
        mediators = frozenset(moved) - {"Direct"}
        return (1.0 if "Direct" in moved else 0.0,
                {t: self.columns[t][self.post if n in mediators else self.unmoved[mediators]]
                 for n, c in self.column_of.items() for t in c if t in self.columns})


def _choose_backend(backend):
    """``"numpy"`` or ``"jax"``; None is ``"jax"`` when JAX is installed."""
    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"
    if backend not in ("numpy", "jax"):
        raise ValueError(f"backend must be 'numpy' or 'jax', got {backend!r}")
    if backend == "jax" and KAPPA_LINK != "log":
        raise ValueError("the JAX backend assumes the log concentration link")
    return backend


def _model_factors(post, factors):
    """The ``factors`` that the model has, as ``[(name, columns or None)]``.

    A factor moves one column or several together (own speed and its
    square); it is in the model if its first column is."""
    factors = [(n, None if c is None else ((c,) if isinstance(c, str) else tuple(c)))
               for n, c in factors]
    return [(n, c) for n, c in factors if c is None or f"kappa_{c[0]}" in post]


def _draw_zebras(post, terms, n_draws, n_zebras, rng):
    """New zebras (:class:`_Zebras`) for ``n_draws`` random posterior draws."""
    S = post.sizes["chain"] * post.sizes["draw"]
    d = np.sort(rng.choice(S, min(n_draws, S), replace=False))

    def draws(name):
        if name not in post:
            return np.zeros(d.size)
        return post[name].stack(sample=("chain", "draw")).to_numpy()[..., d].reshape(-1)

    z = rng.standard_normal((2 + len(terms), d.size, n_zebras))
    return _Zebras(
        b_mu=draws("Intercept"), b_mu_approach=draws("Approach"),
        k0=draws("kappa_Intercept"), k_approach=draws("kappa_Approach"),
        slope={t: draws(f"kappa_{t}") for t in terms},
        slope_approach={t: draws(f"kappa_Approach:{t}") for t in terms},
        u0=draws("kappa_1|Track_sigma")[:, None] * z[0],
        u_approach=draws("kappa_Approach|Track_sigma")[:, None] * z[1],
        u_slope={t: draws(f"kappa_{t}|Track_sigma")[:, None] * z[2 + q]
                 for q, t in enumerate(terms)},
        direction=rng.vonmises(0.0, draws("1|Track_kappa")[:, None], (d.size, n_zebras)))


def _draw_steps(df, terms, column_of, n_pairs, n_match, within, rng):
    """``n_pairs`` random pairs of a pre- and a post-approach step (:class:`_Steps`)."""
    pre_rows = np.flatnonzero(df["Approach"].to_numpy() == 0)
    post_rows = np.flatnonzero(df["Approach"].to_numpy() == 1)
    i = rng.choice(pre_rows, n_pairs)
    j = rng.choice(post_rows, n_pairs)
    columns = {t: df[t].to_numpy(float) for t in terms}
    mediators = list(column_of)
    z = {n: (columns[c[0]] - columns[c[0]][pre_rows].mean()) / columns[c[0]][pre_rows].std()
         for n, c in column_of.items()}
    unmoved = {frozenset(): i, frozenset(mediators): j}
    for r in range(1, len(mediators)):
        for moved in combinations(mediators, r):
            # The match is drawn under both rules, so that both use the same
            # random numbers for the later subsets.
            X = np.column_stack([z[n] for n in moved])
            _, nearest = cKDTree(X[pre_rows]).query(X[j], k=n_match)
            pick = pre_rows[nearest[np.arange(n_pairs), rng.integers(0, n_match, n_pairs)]]
            # "interventional": the unmoved mediators keep the values of the
            # pre-approach step i, whatever the moved ones are.
            unmoved[frozenset(moved)] = i if within == "interventional" else pick
    return _Steps(columns, column_of, j, unmoved)


def _kappa_and_mu(zebras, state):
    """Concentration and mean direction, (draw, zebra, pair) and (draw, zebra, 1)."""
    a, x = state
    eta = ((zebras.k0 + zebras.k_approach * a)[:, None, None]
           + zebras.u0[..., None] + zebras.u_approach[..., None] * a)
    for t in zebras.slope:
        xt = x[t][None, None, :]
        slope = (zebras.slope[t] + zebras.slope_approach[t] * a)[:, None, None]
        eta = eta + slope * xt + zebras.u_slope[t][..., None] * xt
    mu = (zebras.b_mu + zebras.b_mu_approach * a)[:, None, None] + zebras.direction[..., None]
    return _kappa_of(eta), mu


def _jax_arguments(zebras, state):
    """The terms of :func:`_kappa_and_mu` before they are expanded over the
    step pairs, as ``unwrap._decomposition_jax`` takes them."""
    a, x = state
    terms = list(zebras.slope)
    base = (zebras.k0 + zebras.k_approach * a)[:, None] + zebras.u0 + zebras.u_approach * a
    slope = np.array([(zebras.slope[t] + zebras.slope_approach[t] * a)[:, None]
                      + zebras.u_slope[t] for t in terms])
    return (base, slope.reshape(len(terms), *zebras.u0.shape),
            np.array([x[t] for t in terms]).reshape(len(terms), -1),
            (zebras.b_mu + zebras.b_mu_approach * a)[:, None] + zebras.direction)


def _response(zebras, state, stat, backend):
    """The response ``stat`` in one state, averaged over zebras and pairs, (draw,)."""
    if backend == "jax":
        from unwrap import _decomposition_jax
        return _decomposition_jax.level(*_jax_arguments(zebras, state), stat)
    kappa, mu = _kappa_and_mu(zebras, state)
    if stat == "density":
        return _window_density(mu, kappa).mean(axis=(1, 2))
    return (_A_of_kappa(kappa) * np.cos(mu)).mean(axis=(1, 2))


def _heading_density(zebras, state, theta, backend):
    """The predictive density of headings at ``theta`` in one state."""
    if backend == "jax":
        from unwrap import _decomposition_jax
        return _decomposition_jax.density(*_jax_arguments(zebras, state), theta)
    kappa, mu = _kappa_and_mu(zebras, state)
    return np.array([np.mean(np.exp(kappa * (np.cos(t - mu) - 1.0))
                             / (2 * np.pi * i0e(kappa))) for t in theta])


def _shapley_values(R, mediators):
    """Each factor's share of the total effect, per posterior draw.

    ``R[S]`` is the response with the factors ``S`` at their post-approach
    values. ``Direct`` is the two-player Shapley value of the approach against
    the block of mediators. Each mediator gets its Shapley value within the
    block, averaged over the approach off and on."""
    none, block, direct = frozenset(), frozenset(mediators), frozenset({"Direct"})
    values = {"Direct": 0.5 * ((R[direct] - R[none]) + (R[block | direct] - R[block]))}
    m = len(mediators)
    for f in mediators:
        others = [g for g in mediators if g != f]
        value = np.zeros(R[none].size)
        for base in (none, direct):
            for r in range(m):
                weight = factorial(r) * factorial(m - r - 1) / factorial(m)
                for c in combinations(others, r):
                    S = frozenset(c) | base
                    value = value + 0.5 * weight * (R[S | {f}] - R[S])
        values[f] = value
    return values


def _contribution_table(values, total, names, hdi_prob):
    """Mean, HDI and share of the total: one row per factor, then the total and
    the indirect effect (the three mediators together)."""
    rows = []
    for name, v in [*((n, values[n]) for n in names),
                    ("Total", total), ("Indirect", total - values["Direct"])]:
        lo, hi = _linear_hdi(v, hdi_prob)
        rows.append({"factor": name, "mean": float(v.mean()), "lo": lo, "hi": hi,
                     "share": float(v.mean() / total.mean())})
    return pd.DataFrame(rows)


def approach_decomposition(idata, df, *, stat="density", n_draws=400, n_pairs=800,
                           n_zebras=8, n_match=10, within="interventional",
                           hdi_prob=SUMMARY_HDI_PROB, n_theta=181,
                           seed=0, backend=None, factors=None):
    """Split the approach's total effect on heading concentration: direct, indirect, attributions.

    Following is, with ``stat="density"``, the predictive density of
    headings at the group direction (heading 0, per radian, as in the
    main figure's panels g-j) or, with ``stat="mrl"``, the mean resultant length around
    the group direction, for a new zebra (its direction offset and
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
    backend = _choose_backend(backend)
    post = idata.posterior
    factors = _model_factors(post, DECOMPOSITION_FACTORS if factors is None else factors)
    names = [n for n, _ in factors]
    column_of = {n: c for n, c in factors if c}
    # One fixed order (KAPPA_TERMS), so each term gets the same random draws
    # whatever the factor set, and the total, direct and indirect effects
    # agree across factor sets.
    used = {t for c in column_of.values() for t in c if t in df}
    terms = [t for t in KAPPA_TERMS if t in used]

    rng = np.random.default_rng(seed)
    zebras = _draw_zebras(post, terms, n_draws, n_zebras, rng)
    steps = _draw_steps(df, terms, column_of, n_pairs, n_match, within, rng)

    # The response with every subset of the factors moved to post-approach values.
    R = {frozenset(c): _response(zebras, steps.values(c), stat, backend)
         for r in range(len(names) + 1) for c in combinations(names, r)}
    total = R[frozenset(column_of) | {"Direct"}] - R[frozenset()]
    contrib = _contribution_table(_shapley_values(R, list(column_of)), total, names, hdi_prob)

    theta = np.linspace(-np.pi, np.pi, n_theta)
    states = {"pre": frozenset(), "direct": frozenset({"Direct"}), "post": frozenset(names)}
    return {"R": {k: (float(R[c].mean()), *_linear_hdi(R[c], hdi_prob))
                  for k, c in states.items()},
            "contrib": contrib, "theta": theta,
            "density": {k: _heading_density(zebras, steps.values(c), theta, backend)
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
