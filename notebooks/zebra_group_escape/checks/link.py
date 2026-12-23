"""Do the zebra results depend on the link for the concentration?

Answer: in part, and the log link is much better. Softplus predicts a new zebra
worse (ELPD -326, SE 30, better for only 4 of 59 zebras). The total effect of
the approach and its parts through speed, distance and alignment are positive
with both links, but the direct effect changes sign: -0.16 [-0.28, -0.04] with
the log link and +0.10 [0.00, 0.18] with softplus.

The study's models use a log link on ``kappa`` (:data:`models.KAPPA_LINK`);
the other studies use softplus. This script fits the final model once with
softplus and compares it with the pinned log-link fit on the same steps, with
the same formulas, predictors, seed and sampler settings and the same code:
sampling gate, leave-one-zebra-out ELPD, posterior predictive checks and the
approach decomposition.

Priors. A coefficient means something else on each scale, so the priors are
matched by the ``kappa`` they imply, before any fit. The intercept is centred
where ``kappa`` is 2 under both links, and every other scale of the log-link
priors is multiplied by :data:`PRIOR_SCALE`, 5, on the softplus scale. For the
intercept alone the central 90% of ``kappa`` is then 0.0 to 10.1, against 0.4
to 10.4 with the log link. With every term, for predictors one SD
wide, it is 0 to 36 (quartiles 0 and 14)
against 0 to 1,850 (quartiles 0.2 and 24): the log link multiplies the terms,
so its upper tail is far longer and no softplus prior matches it.

    UNWRAP_PY_FIT_CACHE_DIR=DIR python notebooks/zebra_group_escape/checks/link.py --out OUT
"""
from __future__ import annotations

import argparse
import contextlib
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from zebra_group_escape import (
    data, decomposition, fit, joint_density, model_comparison, models, posthoc, ppc,
    response_curves,
)
from zebra_group_escape.checks.alignment_measure import MODEL, elpd_difference, summarise_fit

LOG, SOFTPLUS = "log", "softplus"
#: Scale of the softplus-link priors relative to the log-link ones.
PRIOR_SCALE = 5.0
CACHE_PREFIX = fit.CACHE_PREFIX + "_softplus"


def _softplus(eta):
    return np.logaddexp(0.0, eta)


def softplus_priors(mu_rhs, kappa_rhs, _log_priors=models.model_priors):
    """:func:`models.model_priors` with the concentration priors for softplus."""
    from unwrap.link import inverse_softplus

    priors = _log_priors(mu_rhs, kappa_rhs)
    for term, prior in priors["kappa"].items():
        sigma = prior.args["sigma"]
        if hasattr(sigma, "args"):  # the scale of a per-zebra term
            sigma.args["sigma"] = sigma.args["sigma"] * PRIOR_SCALE
        else:
            prior.args["sigma"] = sigma * PRIOR_SCALE
        if term == "Intercept":
            prior.args["mu"] = inverse_softplus(2.0)
    return priors


@contextlib.contextmanager
def softplus_link():
    """Build and evaluate the study's models with a softplus concentration link."""
    from unwrap.link.bambi import LINKS

    new = {"KAPPA_LINK": SOFTPLUS, "_kappa_of": _softplus, "model_priors": softplus_priors}
    modules = (models, posthoc, decomposition, joint_density, model_comparison, ppc,
               response_curves)
    saved = [(m, name, getattr(m, name)) for m in modules for name in new if hasattr(m, name)]
    try:
        for m, name, _ in saved:
            setattr(m, name, new[name])
        # Bambi has no softplus link for the von Mises kappa by name; the
        # leave-one-zebra-out code takes the name.
        models.KAPPA_LINK = LINKS[SOFTPLUS]
        yield
    finally:
        for m, name, value in saved:
            setattr(m, name, value)


def main(argv=None):
    from unwrap import fit_cache

    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", required=True)
    p.add_argument("--data-root", default=None)
    a = p.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    df = data.build_zebra_step_table(data_root=None if a.data_root is None else Path(a.data_root))
    log_fit = fit.fit_models(df, [MODEL])[MODEL][1]
    report, elpd = {"steps": len(df), "prior_scale": PRIOR_SCALE, "links": {}}, {}
    report["links"][LOG], elpd[LOG] = summarise_fit(log_fit, df, out, LOG,
                                                       backend="numpy")
    # The decomposition's JAX backend has the log link built in, so both fits
    # use the NumPy one.
    with softplus_link():
        fit_cache.enable_for_refit()
        softplus_fit = fit.fit_models(df, [MODEL], cache_prefix=CACHE_PREFIX)[MODEL][1]
        report["links"][SOFTPLUS], elpd[SOFTPLUS] = summarise_fit(
            softplus_fit, df, out, SOFTPLUS, backend="numpy")
    report["softplus_minus_log"] = elpd_difference(elpd[SOFTPLUS], elpd[LOG], df)
    pd.DataFrame(elpd).to_csv(out / "loio_elpd_i.csv", index_label="Track")
    (out / "link.json").write_text(json.dumps(report, indent=2, default=float))
    print(json.dumps(report, indent=2, default=float))


if __name__ == "__main__":
    main()
