"""Shared numerics of the bat homing post-hoc statistics: directions near
the goal and treatment labels. Re-exported by
:mod:`bat_homing.posthoc`. Circular statistics and HDIs come from
:mod:`unwrap.circular`, :mod:`unwrap.vonmises` and :mod:`unwrap.intervals`.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import NamedTuple, Optional

import numpy as np
import pandas as pd

from unwrap.posterior import stack_draws
from unwrap.link import circular_modulo

# ---------------------------------------------------------------------------
# Shared numerics (one copy of the per-cell util families; the cells in the
# annotated notebook redefined them locally before every use).
# ---------------------------------------------------------------------------

#: von Mises concentration proxying a flat uniform circle (1/(2*pi) density).
KAPPA_UNIFORM = 1e-6
#: half-width of the "predictive mass around the destination" statistic, deg.
# Goalward sectors reported in the paper: the von Mises component's probability
# of a bearing within +/-30 deg and +/-90 deg of the goal.
GOALWARD_HALF_WIDTHS_DEG = (30.0, 90.0)


def title_first_alpha(name: str) -> str:
    """Upper-case the first letter of a treatment name, leaving a leading
    marker (the "+ " of the composite's "+ Magnet" / "+ Anosmia") alone."""
    for i, ch in enumerate(name):
        if ch.isalpha():
            return name[:i] + ch.upper() + name[i + 1:]
    return name


def format_treatment_name(name: str) -> str:
    if name is None or (isinstance(name, float) and np.isnan(name)):
        return "Unknown"
    s = str(name).strip().lower()
    parts = [p.strip() for p in s.split(",") if p.strip()]
    if "control" in parts and len(parts) > 1:
        parts = [p for p in parts if p != "control"]
    if not parts:
        parts = ["control"]
    parts = sorted(parts)
    parts = [title_first_alpha(p) for p in parts]
    return ", ".join(parts)


def treat_levels_and_labels(df_fit, treat_col="treatment", treat_name_col="treatmentName"):
    if isinstance(df_fit[treat_col].dtype, pd.CategoricalDtype):
        treat_levels = list(df_fit[treat_col].cat.categories)
    else:
        treat_levels = sorted(df_fit[treat_col].dropna().unique().tolist())

    if treat_name_col in df_fit.columns:
        name_map = df_fit.groupby(treat_col, observed=False)[treat_name_col].first().to_dict()
        labels = [format_treatment_name(name_map.get(t, t)) for t in treat_levels]
    else:
        labels = [format_treatment_name(t) for t in treat_levels]

    return treat_levels, labels


class MixtureTerm(NamedTuple):
    """The variables of one parameter of the vMU mixture (direction,
    concentration or weight), before its inverse link."""

    control: str
    treatment: str
    individual: str
    #: concentration (direction) or SD of the bats' offsets
    spread: str
    #: whether the stored bat offsets are in units of ``spread``
    standardized: bool


#: The mixture in Bambi, as the notebook writes it.
BAMBI_TERMS = {
    "mu": MixtureTerm("Intercept", "treatment", "1|tag", "1|tag_kappa", False),
    "eta_kappa": MixtureTerm("kappa_Intercept", "kappa_treatment", "kappa_1|tag",
                             "kappa_1|tag_sigma", False),
    "logit_p": MixtureTerm("w_Intercept", "w_treatment", "w_1|tag", "w_1|tag_sigma", False),
}
#: The same model in PyMC, as the pinned fits and the checks store it.
PYMC_TERMS = {
    "mu": MixtureTerm("mu0", "mu_treat", "mu_tag", "mu_tag_kappa", False),
    "eta_kappa": MixtureTerm("eta_kappa0", "kappa_treat", "eta_kappa_tag",
                             "sigma_kappa_tag", True),
    "logit_p": MixtureTerm("logit_p0", "beta_treat", "logit_p_tag", "sigma_p_tag", True),
}


def mixture_terms(post):
    """The variable names in the posterior of a vMU fit, from Bambi or PyMC.
    The Bambi mixture with one effect of covered eyes calls it ``eyes``."""
    if "w_Intercept" not in post.data_vars:
        return PYMC_TERMS
    if "eyes" in post.data_vars:
        return {key: term._replace(treatment=term.treatment.replace("treatment", "eyes"))
                for key, term in BAMBI_TERMS.items()}
    return BAMBI_TERMS


def step_parameter(post, name):
    """Posterior of each step's ``"mu"``, ``"kappa"`` or mixture weight ``"w"``,
    with the steps along the dimension ``"step"``."""
    if name == "w" and "w" not in post.data_vars:  # PyMC stores both components' shares
        both = post["p_goal"]
        values = both.isel({both.dims[-1]: 0})
    else:
        values = post[name]
    step, = (d for d in values.dims if d not in ("chain", "draw"))
    return values.rename({step: "step"})


@dataclass(frozen=True)
class MixtureDraws:
    """Posterior draws of the vMU mixture's parameters before the inverse links.

    ``mu``, ``eta_kappa`` and ``logit_p`` are ``(S, n_treat)``, the control in
    the first column, for a bat with its own offsets at zero. The ``individual_*``
    arrays ``(S, n_tag)`` are each bat's offsets from them, or None when they
    were not asked for. ``index`` holds the draws that were kept (None for
    all of them), for ``stack_draws(post[name], index)``.
    """

    mu: np.ndarray
    eta_kappa: np.ndarray
    logit_p: np.ndarray
    individual_mu: Optional[np.ndarray] = None
    individual_eta_kappa: Optional[np.ndarray] = None
    individual_logit_p: Optional[np.ndarray] = None
    index: Optional[np.ndarray] = None

    def of_individual(self, treatment, individual):
        """``(mu, eta_kappa, logit_p)`` of the bats at positions ``individual`` under
        the treatments at positions ``treatment``: two integers, or two arrays
        with one entry per step."""
        return (circular_modulo(self.mu[:, treatment] + self.individual_mu[:, individual]),
                self.eta_kappa[:, treatment] + self.individual_eta_kappa[:, individual],
                self.logit_p[:, treatment] + self.individual_logit_p[:, individual])


def mixture_draws(post, n_treat=None, *, max_draws=None, seed=123, individuals=False):
    """Read :class:`MixtureDraws` from the posterior of a vMU fit.

    A treatment effect that the fit leaves out is zero. ``n_treat`` checks the
    number of treatments, or sets it for a fit with no treatment effects.
    ``max_draws`` keeps that many random draws; ``seed`` is a seed or a
    ``numpy.random.Generator``. ``individuals=True`` also reads the bats' offsets.
    """
    terms = mixture_terms(post)
    needed = [name for term in terms.values()
              for name in ((term.control, term.individual) if individuals else (term.control,))]
    if individuals:
        needed += [term.spread for term in terms.values() if term.standardized]
    missing = [name for name in needed if name not in post.data_vars]
    if missing:
        raise KeyError(f"Missing {missing} in the vMU posterior. "
                       f"Available: {list(post.data_vars)[:80]}")

    S = post.sizes["chain"] * post.sizes["draw"]
    index = None
    if max_draws is not None and S > max_draws:
        index = np.random.default_rng(seed).choice(S, size=max_draws, replace=False)
        S = max_draws

    def read(name):
        return stack_draws(post[name], index).reshape(S, -1)

    if n_treat is None:
        sizes = [read(term.treatment).shape[1] for term in terms.values()
                 if term.treatment in post.data_vars]
        n_treat = 1 + max(sizes, default=0)
    out = {}
    for key, term in terms.items():
        effect = term.treatment
        contrasts = np.zeros((S, n_treat))
        if effect in post.data_vars:
            effects = read(effect)
            if effects.shape[1] != n_treat - 1:
                raise ValueError(f"{effect} has {effects.shape[1]} treatments "
                                 f"besides the control, expected {n_treat - 1}")
            contrasts[:, 1:] = effects
        out[key] = read(term.control) + contrasts
        if individuals:
            out[f"individual_{key}"] = read(term.individual) * (read(term.spread) if term.standardized else 1.0)
    out["mu"] = circular_modulo(out["mu"])
    return MixtureDraws(**out, index=index)
