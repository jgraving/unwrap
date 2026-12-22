"""How much of the approach response each mediator carries."""
import numpy as np
import pandas as pd

from unwrap.circular import (
    A_of_kappa as _A_of_kappa,
    linear_hdi as _linear_hdi,
)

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
    from itertools import combinations
    from math import factorial

    from scipy.special import i0e

    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"
    if backend not in ("numpy", "jax"):
        raise ValueError(f"backend must be 'numpy' or 'jax', got {backend!r}")
    if backend == "jax":
        if KAPPA_LINK != "log":
            raise ValueError("the JAX backend assumes the log concentration link")
        from unwrap import _decomposition_jax

    post = idata.posterior
    rng = np.random.default_rng(seed)
    S = post.sizes["chain"] * post.sizes["draw"]
    d = np.sort(rng.choice(S, min(n_draws, S), replace=False))

    def draws(name):
        if name not in post:
            return np.zeros(d.size)
        return post[name].stack(sample=("chain", "draw")).to_numpy()[..., d].reshape(-1)

    b_mu = draws("Intercept")
    b_mu_a = draws("Approach")
    k_dir = draws("1|Track_kappa")
    k0, ka = draws("kappa_Intercept"), draws("kappa_Approach")
    # A factor moves one column or several together (own speed and its
    # square); it is in the model if its first column is.
    factors = [(n, None if c is None else ((c,) if isinstance(c, str) else tuple(c)))
               for n, c in (DECOMPOSITION_FACTORS if factors is None else factors)]
    factors = [(n, c) for n, c in factors if c is None or f"kappa_{c[0]}" in post]
    # One fixed order (KAPPA_TERMS), so each term gets the same random draws
    # whatever the factor set, and the total, direct and indirect effects
    # agree across factor sets.
    used = {t for _, c in factors if c for t in c if t in df}
    terms = [t for t in KAPPA_TERMS if t in used]
    kb = {c: draws(f"kappa_{c}") for c in terms}                  # slopes
    kx = {c: draws(f"kappa_Approach:{c}") for c in terms}         # x approach
    # A new zebra's concentration intercept and slopes: n_zebras per draw.
    zr = rng.standard_normal((2 + len(terms), d.size, n_zebras))
    u0 = draws("kappa_1|Track_sigma")[:, None] * zr[0]
    ua = draws("kappa_Approach|Track_sigma")[:, None] * zr[1]
    us = {c: draws(f"kappa_{c}|Track_sigma")[:, None] * zr[2 + q]
          for q, c in enumerate(terms)}
    v_dir = rng.vonmises(0.0, k_dir[:, None], (d.size, n_zebras))     # direction offsets

    from scipy.spatial import cKDTree

    pre_rows = np.flatnonzero(df["Approach"].to_numpy() == 0)
    post_rows = np.flatnonzero(df["Approach"].to_numpy() == 1)
    i = rng.choice(pre_rows, n_pairs)
    j = rng.choice(post_rows, n_pairs)
    cols = {c: df[c].to_numpy(float) for c in terms}
    names = [n for n, _ in factors]
    mediators = [n for n, c in factors if c]
    col_of = {n: c for n, c in factors if c}

    # Pre-approach step whose unshifted mediators go with the shifted
    # mediators' post values: i (none shifted), j itself (all shifted), or
    # a pre step drawn from the n_match nearest in the shifted mediators.
    zcols = {n: (cols[c[0]] - cols[c[0]][pre_rows].mean()) / cols[c[0]][pre_rows].std()
             for n, c in col_of.items()}
    match = {frozenset(): i, frozenset(mediators): j}
    for r in range(1, len(mediators)):
        for c in combinations(mediators, r):
            X = np.column_stack([zcols[n] for n in c])
            _, nn = cKDTree(X[pre_rows]).query(X[j], k=n_match)
            pick = pre_rows[nn[np.arange(n_pairs), rng.integers(0, n_match, n_pairs)]]
            # within="interventional": the unmoved mediators keep their own
            # pre-approach values (step i), independent of the moved ones.
            match[frozenset(c)] = i if within == "interventional" else pick

    def step_values(shifted):
        """The approach indicator and each mediator column in a step state."""
        S = frozenset(shifted) - {"Direct"}
        return (1.0 if "Direct" in shifted else 0.0,
                {t: cols[t][j if n in S else match[S]] for n, c in col_of.items()
                 for t in c if t in cols})

    def eta_mu(shifted):
        a, x = step_values(shifted)
        eta = (k0 + ka * a)[:, None, None] + u0[..., None] + ua[..., None] * a
        for c in terms:
            xc = x[c][None, None, :]
            eta = eta + (kb[c] + kx[c] * a)[:, None, None] * xc + us[c][..., None] * xc
        return eta, (b_mu + b_mu_a * a)[:, None, None] + v_dir[..., None]

    def jax_state(shifted):
        """``eta_mu``'s terms before they are expanded over the step pairs."""
        a, x = step_values(shifted)
        base = (k0 + ka * a)[:, None] + u0 + ua * a
        slope = np.array([(kb[c] + kx[c] * a)[:, None] + us[c] for c in terms])
        return (base, slope.reshape(len(terms), *u0.shape),
                np.array([x[c] for c in terms]).reshape(len(terms), n_pairs),
                (b_mu + b_mu_a * a)[:, None] + v_dir)

    def R_of(shifted):
        if backend == "jax":
            return _decomposition_jax.level(*jax_state(shifted), stat)
        eta, mu = eta_mu(shifted)
        kap = _kappa_of(eta)
        if stat == "density":
            return _window_density(mu, kap).mean(axis=(1, 2))           # (draws,)
        return (_A_of_kappa(kap) * np.cos(mu)).mean(axis=(1, 2))

    R = {frozenset(c): R_of(frozenset(c)) for r in range(len(names) + 1)
         for c in combinations(names, r)}
    none, block = frozenset(), frozenset(mediators)
    D = frozenset({"Direct"})
    total = R[block | D] - R[none]
    # Two-player Shapley value between the approach and the mediator block.
    phis = {"Direct": 0.5 * ((R[D] - R[none]) + (R[block | D] - R[block]))}
    # Shapley values within the block, averaged over the approach off and on.
    m = len(mediators)
    for f in mediators:
        others = [g for g in mediators if g != f]
        phi = np.zeros(d.size)
        for base in (none, D):
            for r in range(m):
                w = factorial(r) * factorial(m - r - 1) / factorial(m)
                for c in combinations(others, r):
                    S = frozenset(c) | base
                    phi = phi + 0.5 * w * (R[S | {f}] - R[S])
        phis[f] = phi
    rows = []
    for f in names:
        lo, hi = _linear_hdi(phis[f], hdi_prob)
        rows.append({"factor": f, "mean": float(phis[f].mean()), "lo": lo, "hi": hi,
                     "share": float(phis[f].mean() / total.mean())})
    lo, hi = _linear_hdi(total, hdi_prob)
    rows.append({"factor": "Total", "mean": float(total.mean()), "lo": lo, "hi": hi,
                 "share": 1.0})
    # The mediator block's value: the three mediators together.
    indirect = total - phis["Direct"]
    lo, hi = _linear_hdi(indirect, hdi_prob)
    rows.append({"factor": "Indirect", "mean": float(indirect.mean()), "lo": lo, "hi": hi,
                 "share": float(indirect.mean() / total.mean())})

    theta = np.linspace(-np.pi, np.pi, n_theta)
    states = {"pre": frozenset(), "direct": frozenset({"Direct"}),
              "post": frozenset(names)}
    out_R, dens = {}, {}
    for k, c in states.items():
        v = R[c]
        out_R[k] = (float(v.mean()), *_linear_hdi(v, hdi_prob))
        if backend == "jax":
            dens[k] = _decomposition_jax.density(*jax_state(c), theta)
            continue
        eta, mu = eta_mu(c)
        kap = _kappa_of(eta)                                            # (D, Z, P)
        acc = np.zeros(n_theta)
        for t, th in enumerate(theta):
            acc[t] = np.mean(np.exp(kap * (np.cos(th - mu) - 1.0))
                             / (2 * np.pi * i0e(kap)))
        dens[k] = acc
    return {"R": out_R, "contrib": pd.DataFrame(rows), "theta": theta, "density": dens,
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
