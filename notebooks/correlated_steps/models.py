"""The models refitted on thinned steps, taken from each study's own package.

Every refit uses the specification of the paper: the same model builder,
priors, sampler settings and seed as the study's pinned fit, applied to a
thinned step table (:func:`data.thin`). Nothing is redefined here except the
bat von Mises--uniform mixture, which ``bat_homing`` keeps inside its
notebook; :func:`bat_vmu_model` is the graph of
``bat_homing.figure_core._vmum_model_graph`` (the notebook's cell 49 model)
without the sampling call.

:data:`REFITS` lists the refits: ``name -> Refit``. The names are the
fit-cache snapshot stems in ``jgraving/unwrap-data`` (``fit_cache/hac_*``).
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Refit:
    #: study key (:data:`data.STUDIES`)
    study: str
    #: model of that study: "final", a candidate right-hand side, "bimodal",
    #: "vmu" or a zebra model name
    model: str
    #: keep every ``every``-th step of each run, starting at ``offset``
    every: int
    offset: int = 0
    #: posterior draws per chain, when the study's own number fails the gates
    #: on the thinned table (see :data:`REFITS`)
    draws: int | None = None
    #: the study's table rediscretized at this step length (zebras only, m)
    #: instead of the study's own
    step_length: float | None = None


#: Density--order candidates in the order of ``locust_marching.models.MODELS``.
DENSITY_ORDER_CANDIDATES = ("", "t_density", "t_order", "t_density + t_order",
                            "t_density * t_order")


def _candidate_tag(rhs):
    return rhs.replace(" ", "").replace("*", "x").replace("+", "p") or "intercept"


def locust_refit(rhs, suffix):
    """Name of a refit of the full locust density--order model."""
    return f"hac_locust_density_own_direction_{_candidate_tag(rhs)}_integrated_{suffix}"


REFITS = {
    # Locust density--order, the full model on each half of the steps. These
    # refits integrate the locusts' mean directions out
    # (``direction_agreement_model(..., integrate=True)``): the same model, and
    # several times faster to sample.
    locust_refit("t_density * t_order", "every2"):
        Refit("locust_marching", "t_density * t_order", 2, 0),
    locust_refit("t_density * t_order", "every2_other"):
        Refit("locust_marching", "t_density * t_order", 2, 1),
    # The five candidates on every third step (leave-one-locust-out ranking).
    **{locust_refit(rhs, "every3"): Refit("locust_marching", rhs, 3, 0)
       for rhs in DENSITY_ORDER_CANDIDATES},
    # Locust direction-choice mixture, bats and zebras on every second step.
    # The mixture with the study's 1,000 draws per chain missed the gates on
    # one locust (35 thinned steps): max R-hat 1.030, min bulk ESS 158 on
    # mu[32,1], kappa[32,0] and weights[32,*], 0 divergences. Only the draws
    # are raised; tune, target_accept and seed are the study's.
    "hac_locust_direction_bimodal_every2": Refit("locust_decision", "bimodal", 2, 0,
                                                 draws=3000),
    # On the bat table that keeps the lake steps whose field ray misses the
    # lake (13,573 steps, bat_homing #376); hac_bats_vmu_every2 in
    # unwrap-data was fit on the earlier 13,406-step table.
    "hac_bats_vmu_h2_every2": Refit("bat_homing", "vmu", 2, 0),
    # The zebra model has group predictors from the 3 nearest neighbors
    # (zebra_group_escape.data.NEIGHBOR_K); the all-neighbor every-second-step
    # refit (hac_zebra_masked5m_M2_every2 in unwrap-data) is superseded.
    # ``_log``: speed, neighbor speed and neighbor distance on the log scale,
    # neighbor speed a shifted geometric mean (zebra_group_escape.data); the
    # fits without ``_log`` used log1p and an arithmetic-mean neighbor speed.
    # ``_lin``: own speed as a straight line (no SpeedSq), as in the study.
    "hac_zebra_masked5m_k3_log_lin_spread_M2_every2": Refit("zebra_group_escape", "+ neighbor alignment",
                                             2, 0),
    # The same model on all steps of the 2 m table (step-length appendix):
    # same formulas, priors, sampler settings and seed as the 5 m fit, with
    # the predictors standardized within the 2 m table.
    "hac_zebra_masked2m_k3_log_lin_spread_M2": Refit("zebra_group_escape", "+ neighbor alignment", 1, 0,
                                      step_length=2.0),
}


def bat_vmu_model(df):
    """The bat von Mises--uniform mixture with treatment effects on the mixture
    weight, mean direction and concentration, and tag random intercepts on all
    three (``bat_homing.ipynb``, ``fit_vmum_model_full``), built on ``df``."""
    from bat_homing import figure_core

    return figure_core._vmum_model_graph(df, sample=False)


def build(refit: Refit, df):
    """The unfitted model of ``refit`` on the (thinned) table ``df``."""
    if refit.study == "locust_marching":
        from locust_marching import models as la_models

        return la_models.direction_agreement_model(df, refit.model, integrate=True)
    if refit.study == "locust_decision":
        from locust_decision import models as ld_models

        return ld_models.build_bimodal(df)
    if refit.study == "bat_homing":
        return bat_vmu_model(df)
    if refit.study == "zebra_group_escape":
        from zebra_group_escape import models as zebra_models

        return zebra_models.build_model(refit.model, df)
    raise KeyError(refit.study)


def refit_table(names=None):
    """What varies between the refits: one row per refit in :data:`REFITS`.

    Each refit is its study's own model (builder, priors, sampler settings and
    seed) on a thinned step table; the table lists the study, the model, the
    thinning (every ``every``-th step from ``offset``) and any change from the
    study's own settings.
    """
    import pandas as pd

    names = list(REFITS) if names is None else list(names)
    rows = []
    for name in names:
        r = REFITS[name]
        rows.append({"refit": name, "study": r.study, "model": r.model or "intercept only",
                     "steps kept": f"every {r.every}" + (f" from {r.offset}" if r.offset else ""),
                     "change": "; ".join(filter(None, [
                         f"{r.draws} draws per chain" if r.draws else "",
                         f"{r.step_length:g} m steps" if r.step_length else ""])) or "-"})
    return pd.DataFrame(rows)
