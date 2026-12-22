"""The models of the zebra group-escape study.

``zebra_group_escape.ipynb``, ``fit.py``, ``posthoc.py`` and ``figures.py``
build the models from here, so they cannot drift apart. They model the step
table from :func:`data.build_zebra_step_table`; every model has the same
response (the step's travel direction), so PSIS-LOO compares them directly.

* :data:`MODELS`: the five nested concentration models, ``name -> (response,
  mu formula rhs, kappa formula rhs, question)``, with their fit-cache codes
  (:data:`CACHE_CODES`) and sampling settings (:data:`MODEL_SAMPLING`);
* :func:`model_priors` and :func:`build_model`: the Bambi model of one of
  them, built but not fitted.
"""
from __future__ import annotations

import numpy as np

#: ``name -> (response, mu formula rhs, kappa formula rhs, question)``.
#: Every model takes the group direction as an offset in the mean (a fixed
#: coefficient of 1, so a zebra's mean direction is the group direction plus
#: a fitted shift) and adjusts the concentration for the approach (0
#: before, 1 after), the flight and the zebra's speed (``SpeedZ``,
#: standardized log of m/s: moving animals travel straighter, and moving
#: groups are aligned, so speed is a likely common cause of both). The
#: second model adds group alignment to the concentration and the third its
#: interaction with the approach. Alignment enters as ``AlignmentZ``, the
#: 0 to 1 score itself, centered and scaled (a straight line on log kappa, as
#: order is a straight line in the locust marching models). Earlier fits used
#: the log of the concentration the alignment implies, which goes to infinity
#: as alignment goes to 1 and so needed an upper bound of 0.99, a bound that
#: 35% of the steps exceeded. That form predicts a held-out zebra better, by
#: 47.9 +/- 16.8 ELPD (39 of 59 zebras), and fits the poorly aligned steps
#: after the approach better: at a mean alignment of 0.49 (130 of 3,271
#: steps) the observed mean resultant length is 0.41, the score predicts 0.14
#: [0.02, 0.22] and the bounded log form 0.39 [0.29, 0.47]. The approach
#: decomposition is nearly the same (total +0.90 against +0.92). The score is
#: kept because it is simpler and has no bound (``alignment_form.py``,
#: ``assets/zebra_alignment_form/``; both fits seed 42, 4 x 2,000 draws, tune
#: 2,000, target_accept 0.95, 0 divergences).
#: The symmetric model set: every predictor of the concentration enters
#: with an approach interaction and a per-zebra slope, so no predictor gets
#: more flexibility than another. "Self" has the zebra's own speed;
#: "+ neighbor speed" adds the group mates' speed; "+ others' motion" adds
#: the neighbor distance too; "+ neighbor alignment" adds the alignment of
#: the others. Each step adds one predictor, so leave-one-zebra-out judges
#: each on its own.
#: Own speed enters as a straight line in SpeedZ (the standardized log of
#: m/s). The models used to add its square (``SpeedSq``, population-level
#: with its approach interaction, no per-zebra slope), so that its effect
#: could level off at flight speeds; with log-scale speed that is not needed
#: (last paragraph), and the quadratic forms remain as MODEL_VARIANTS.
#: Tested on the glitch-masked 5 m steps (seed 42, 4 x 2,000 draws,
#: target_accept 0.95; the "(linear speed)" variants in MODEL_VARIANTS):
#: leave-one-zebra-out prefers the quadratic modestly, by +15.8 +/- 9.0 ELPD
#: for "+ neighbor alignment" (37 of 59 zebras; +8.6 +/- 5.6 without
#: 083-3), +20 +/- 13 for "Self" and +40 +/- 17 for "+ others' motion".
#: (All-neighbor predictors.) The total approach effect on the predictive
#: density at the neighbor direction (heading 0, posthoc.approach_decomposition)
#: is the same under both forms (+0.433 and +0.437 per radian); the quadratic
#: gives a direct effect of -0.261 [-0.437, -0.103] and speed +0.278
#: [0.114, 0.417], the straight line -0.585 [-0.799, -0.348] and speed +0.564
#: [0.341, 0.732] (90% HDIs).
#: With the default 3-nearest-neighbor predictors (data.NEIGHBOR_K; same
#: settings, seed 42), leave-one-zebra-out prefers the quadratic by
#: +24.8 +/- 13.2 ELPD for "+ neighbor alignment" (34 of 59 zebras; +23.3 +/-
#: 13.2 without 066-5, its highest Pareto k), +25.9 +/- 17.0 for "Self" (31 of
#: 59) and +53.7 +/- 19.7 for "+ others' motion" (40 of 59); the total
#: approach effect is again the same (+0.916 quadratic, +0.932 linear), and
#: the direct effect is -0.124 [-0.287, 0.042] with the quadratic against
#: -0.509 [-0.702, -0.318] with the straight line
#: (log1p predictors).
#: With the log-scale predictors (``zebra_masked5m_k3_log_*``; same settings,
#: seed 42) the quadratic no longer helps: quadratic minus straight line is
#: -1.0 +/- 2.4 ELPD for "+ neighbor alignment" (34 of 59 zebras), -3.5 +/-
#: 4.4 for "Self" (38 of 59) and -1.4 +/- 2.2 for "+ others' motion" (31 of
#: 59), kappa_SpeedSq is -0.065 [-0.166, 0.045], and the two forms give the
#: same decomposition: total +0.920 under both, direct -0.135 [-0.265, 0.000]
#: (quadratic) and -0.170 [-0.289, -0.048] (straight line)
#: (first log-scale refits, in jgraving/unwrap-fits-archive 426f921). So own speed
#: now enters as a straight line in every model (fit names ``_log_lin``), and
#: the quadratic is kept as the "(quadratic speed)" sensitivity variants (the
#: step table keeps ``SpeedSq``). Refit that way (``_log_lin_M*`` against
#: ``_log_lin_Q*``), quadratic minus straight line is -1.8 +/- 2.5 ELPD for
#: "+ neighbor alignment", -3.5 +/- 4.4 for "Self" and -1.4 +/- 2.3 for
#: "+ others' motion"; total +0.920 (linear) and +0.921 (quadratic), direct
#: -0.165 [-0.272, -0.045] and -0.129 [-0.274, 0.003]
#: (assets/zebra-group/quadratic_speed_decomposition.json). These speed
#: comparisons were made with the earlier alignment form. The comparisons
#: above used 4 x 2,000 draws, tune 2,000, target_accept 0.95 and seed 42
#: (jgraving/unwrap#485).
_BASE = []
_SELF = ["SpeedZ"]
_NSPEED = ["SpeedZ", "NeighborSpeedZ"]
_OTHERS = ["SpeedZ", "NeighborSpeedZ", "DistanceZ"]
_ALL = ["SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"]
#: Every standardized concentration predictor a model can have.
KAPPA_TERMS = ("SpeedZ", "SpeedSq", "NeighborSpeedZ", "DistanceZ", "AlignmentZ")


def _kappa_rhs(terms, curved_speed=False):
    if not terms:
        return "Approach + (1 + Approach | Track)"
    t = " + ".join(terms)
    fixed = " + ".join((["SpeedSq"] if curved_speed and "SpeedZ" in terms else [])
                       + list(terms))
    return f"Approach * ({fixed}) + (1 + Approach + {t} | Track)"


def speed_sq_of(df, z):
    """``SpeedSq`` at SpeedZ values ``z``, with the standardization read back from ``df``."""
    sq = df["SpeedZ"].to_numpy(float) ** 2
    q = df["SpeedSq"].to_numpy(float)
    sd = float(np.std(sq) / np.std(q))
    mean = float(sq.mean() - sd * q.mean())
    return (np.asarray(z, float) ** 2 - mean) / sd


MODELS = {
    "Approach only": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_BASE),
        "How closely does a zebra follow the neighbor direction, before and after the approach?"),
    "Self": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_SELF),
        "Does a zebra's own speed set how closely it follows the neighbor direction?"),
    "+ neighbor speed": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_NSPEED),
        "Does the neighbors' speed add to the zebra's own speed?"),
    "+ others' motion": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_OTHERS),
        "Does the neighbor distance add to the zebra's and its neighbors' speed?"),
    "+ neighbor alignment": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_ALL),
        "Does the alignment of the neighbors add to their motion and distance?"),
}
#: The models pool every flight (``Observation``), with zebras (``Track``)
#: nested in flights. Compass bearings differ between flights, so every
#: model measures direction from the group (``offset(GroupHeading)``); an
#: approach-only model on compass bearings would mostly measure that the
#: flights fled different ways. The models have no flight terms: zebras
#: are nested in flights, so each zebra's direction offset (``1|Track``)
#: and its concentration intercept and approach effect (``1|Track`` and
#: ``Approach|Track`` in the concentration) also carry its flight's
#: differences, and the four flights give four approach events. ``Intercept`` is the population value over all flights.
#: Earlier pooled models had flight terms. A ``(1 | Observation)`` term
#: traded off against the intercepts in a test fit (bulk ESS about 170 of
#: 1,600 draws on ``Intercept`` and ``1|Observation``; seed 42, 4 x 400
#: draws, tune 600), and fixed flight effects on both submodels gave 0
#: divergences, max R-hat 1.01 and min bulk ESS 377 of 1,600 in the same
#: test ("+ alignment"). :func:`model_priors` still sets priors for
#: ``Observation`` terms when a formula has them.

#: Concentration link of the models (Bambi name) and its inverse.
#: The other studies use softplus. Here it predicts a held-out zebra worse, by
#: 316.7 +/- 29.6 ELPD for "+ neighbor alignment" (better for 3 of 59 zebras,
#: worse in all four flights), and does not fix the misfit at low alignment
#: after the approach (observed 0.41; log 0.14 [0.02, 0.22], softplus 0.13
#: [0.03, 0.21]). The direct effect depends on the link: -0.16 [-0.30, -0.04]
#: with log, +0.09 [0.00, 0.18] with softplus; the total (+0.90, +0.68) and
#: every indirect effect are positive under both. One softplus fit, with
#: priors matched as described in ``link_form.py`` (seed 42, 4 x 2,000 draws,
#: tune 2,000, target_accept 0.95; 0 divergences, max R-hat 1.0024, min bulk
#: ESS 1,556).
KAPPA_LINK = "log"


def _kappa_of(eta):
    """Concentration from its linear predictor (inverse of :data:`KAPPA_LINK`)."""
    return np.exp(np.minimum(eta, 50.0))


#: Short codes for the fit-cache file names (``zebra_masked5m_M0`` ...).
#: "+ neighbor speed" was added after the other three, so it is M3, and
#: the "Approach only" baseline after that, M4.
CACHE_CODES = {"Approach only": "M4", "Self": "M0", "+ neighbor speed": "M3", "+ others' motion": "M1",
               "+ neighbor alignment": "M2"}
#: The concentration predictors of each model (own speed as a straight line).
MODEL_TERMS = {"Approach only": _BASE, "Self": _SELF, "+ neighbor speed": _NSPEED, "+ others' motion": _OTHERS,
               "+ neighbor alignment": _ALL}

#: The same models with own speed as a quadratic (``SpeedSq`` and its
#: approach interaction added): the sensitivity check for the straight
#: line. Not fitted by default; pass their names to :func:`fit.fit_models`
#: and :func:`posthoc.loio_comparison`.
MODEL_VARIANTS = {
    f"{name} (quadratic speed)": (resp, mu, _kappa_rhs(MODEL_TERMS[name], curved_speed=True),
                                  question)
    for name, (resp, mu, _, question) in MODELS.items() if "SpeedZ" in MODEL_TERMS[name]}
CACHE_CODES.update({f"{name} (quadratic speed)": "Q" + code[1:]
                    for name, code in CACHE_CODES.items() if "SpeedZ" in MODEL_TERMS[name]})
ALL_MODELS = {**MODELS, **MODEL_VARIANTS}

#: Sampling settings shared by every model fit (those of the original
#: zebra fit, tune 2,000 and target_accept 0.8) with 2,000 draws per chain.
#: At 4 x 1,000 the pooled "Group direction" fit (identity link, seed 42)
#: had 0 divergences and min bulk ESS 472 but circular R-hat 1.016 on
#: Observation[observation088], 1.014 on Intercept and 1.011 on one zebra
#: offset: each flight's shift trades off against the mean of its zebras'
#: offsets (posterior correlation about -0.87 in a short test), so the
#: chains mix slowly along that ridge. More draws, not new priors or
#: tuning; the 4 x 2,000 result is recorded in the PR.
#: target_accept 0.95 for the symmetric 5 m models: at 0.8 "+ others' motion"
#: had 21 divergences, all in one of four chains, with max R-hat 1.002 and min
#: bulk ESS 1,534 (seed 42, 4 x 2,000, tune 2,000). At 0.95 it had 0
#: divergences, max R-hat 1.004, min ESS 1,122; "+ neighbor alignment" 0, 1.005
#: and 737. The model and priors are unchanged.
MODEL_SAMPLING = {"tune": 2000, "draws": 2000, "chains": 4, "target_accept": 0.95}


def model_priors(mu_rhs, kappa_rhs):
    """Priors for one model, following the original zebra model.

    Mean direction: a circular-uniform intercept, a mild VonMises(0, 2)
    approach shift and per-zebra VonMises offsets whose
    concentration has a LogNormal(log 30, 0.5) hyperprior. Concentration
    (log scale): Normal(log 2, 1) intercept, Normal(0, 2) for the approach,
    Normal(0, 1) for the standardized speed, the alignment slope and the
    interaction, and non-centered per-zebra intercepts with a HalfNormal(2)
    scale.

    Flight terms of the pooled models (fixed effects, differences from
    flight 066): VonMises(0, 2) on the shift from the group direction and
    Normal(0, 2) on the concentration.
    """
    import bambi as bmb

    re_mu = bmb.Prior("VonMises", mu=0,
                      kappa=bmb.Prior("LogNormal", mu=np.log(30.0), sigma=0.5))
    pri = {"Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6)}
    if "Approach" in mu_rhs:
        pri["Approach"] = bmb.Prior("VonMises", mu=0, kappa=2.0)
    if "Observation" in mu_rhs:
        # Flight differences in the shift from the group direction: as mild
        # as the approach shift.
        pri["Observation"] = bmb.Prior("VonMises", mu=0, kappa=2.0)
    pri["1|Track"] = re_mu
    if "Approach | Track" in mu_rhs:
        pri["Approach|Track"] = re_mu

    k = {
        "Intercept": bmb.Prior("Normal", mu=np.log(2.0), sigma=1.0),
        "1|Track": bmb.Prior("Normal", mu=0,
                             sigma=bmb.Prior("HalfNormal", sigma=2.0),
                             noncentered=True),
    }
    if "Approach" in kappa_rhs:
        k["Approach"] = bmb.Prior("Normal", mu=0, sigma=2.0)
    # Standardized slopes and their approach interactions: Normal(0, 1).
    for term in KAPPA_TERMS:
        if term in kappa_rhs:
            k[term] = bmb.Prior("Normal", mu=0, sigma=1.0)
            k[f"Approach:{term}"] = bmb.Prior("Normal", mu=0, sigma=1.0)
    # Per-zebra slopes of the concentration (independent of the intercept:
    # Bambi has no correlated group-level terms), non-centered, HalfNormal(1).
    group_term = kappa_rhs[kappa_rhs.rfind("("):]
    for slope in ("Approach", "SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"):
        if f"+ {slope} " in group_term or f"+ {slope}|" in group_term:
            k[f"{slope}|Track"] = bmb.Prior(
                "Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1.0),
                noncentered=True)
    if "Observation" in kappa_rhs:
        k["Observation"] = bmb.Prior("Normal", mu=0, sigma=2.0)
    pri["kappa"] = k
    return pri


def build_model(name, df):
    """The Bambi model ``name`` from :data:`MODELS` on the step table ``df``."""
    import bambi as bmb
    from unwrap.link.bambi import LINKS

    response, mu_rhs, kappa_rhs, _ = ALL_MODELS[name]
    formula = bmb.Formula(f"{response} ~ {mu_rhs}", f"kappa ~ {kappa_rhs}")
    return bmb.Model(
        formula, df, family="vonmises",
        priors=model_priors(mu_rhs, kappa_rhs),
        # Identity link for the mean direction: the von Mises likelihood is
        # periodic in mu, so the linear predictor needs no wrapping; mu is
        # wrapped only where it is reported (group_summary_stats).
        link={"mu": "identity", "kappa": KAPPA_LINK},
        center_predictors=False, dropna=True, noncentered=False,
    )


#: Readable names of the concentration predictors, for :func:`model_table`.
TERM_LABELS = {"SpeedZ": "own speed", "SpeedSq": "own speed squared",
               "NeighborSpeedZ": "neighbors' speed", "DistanceZ": "neighbor distance",
               "AlignmentZ": "neighbor alignment"}


def model_table(names=None):
    """What varies between the models: one row per model.

    The mean direction is the same in every model (the neighbor direction as
    an offset, the approach and a per-zebra offset), so the table lists the
    concentration predictors (each with its approach interaction and a
    per-zebra slope), the predictor each model adds to the one before it,
    the fit-cache code and the question the model answers.
    """
    import pandas as pd

    names = list(MODELS) if names is None else list(names)
    rows, before = [], []
    for name in names:
        terms = MODEL_TERMS[name]
        added = [t for t in terms if t not in before]
        rows.append({"model": name, "code": CACHE_CODES[name],
                     "concentration predictors": ", ".join(
                         ["approach"] + [TERM_LABELS[t] for t in terms]),
                     "adds": ", ".join(TERM_LABELS[t] for t in added) or "-",
                     "question": MODELS[name][3]})
        before = terms
    return pd.DataFrame(rows)
