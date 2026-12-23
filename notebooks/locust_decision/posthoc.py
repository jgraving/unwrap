"""Post-hoc computations for the locust decision notebook.

Each function computes what one figure or table shows, and the drawing is in
``plots.py``. The code is split by topic, and this module re-exports every
name, so callers keep using ``posthoc.<name>``:

* ``mixture_density``:    the mixture's density and the summaries shared below;
* ``model_comparison``:   PSIS-LOO of the two models, overall and per locust;
* ``population_density``: three estimates of the population's heading density;
* ``hypothesis_tests``:   density, ELPD and alignment at the directions that the
  two hypotheses predict;
* ``ppc``:                the posterior predictive checks, and the check on the
  unimodal model's chains.

Locusts are indexed from 0: the notebook's data cell renumbers
``df["animal_id"]`` so that this holds.
"""
# ruff: noqa: F401  (this module re-exports every name it had before the split)
from .models import mixture_gate  # the notebook's convergence gate

from .mixture_density import (
    N_POINTS,
    EPS,
    Z,
    PERP_COMBINE,
    HDI_PROB,
    P_UNIFORM,
    pointwise_hdi,
    _norm_w,
    _combine_perp,
    _mixture_logpdf,
)
from .model_comparison import (
    loo_elpd_rows,
    _pointwise_loo_contrib,
    _aggregate_by_individual,
    elpd_by_individual,
)
from .population_density import (
    N_BINS,
    N_BOOTSTRAPS,
    KAPPA_KDE_POP,
    BOOTSTRAP_SEED,
    population_density,
    _hierarchical_bootstrap,
    _bootstrap_summary_stats,
    _histogram,
    bootstrap_histogram_stats,
    bootstrap_von_mises_kde_stats,
    population_validation_stats,
)
from .hypothesis_tests import (
    USE_MEDIAN,
    _population_mixture_logp,
    hypothesis_density_stats,
    hypothesis_elpd_stats,
    _individual_hypothesis_arrays,
    _center_and_hdi_log,
    hypothesis_individual_stats,
    hypothesis_elpd_individual_stats,
    population_alignment_stats,
    individual_alignment_stats,
)
from .ppc import (
    KAPPA_KDE,
    N_BOOT_KDE,
    BASE_SEED,
    N_ANGLES,
    N_PREDICTIVE,
    PRED_SEED,
    N_JOBS,
    _bootstrap_kde_summary,
    _kde_worker,
    individual_ppc_stats,
    _reps_summary,
    _replicate_model,
    both_models_ppc_stats,
    unimodal_chain_gate,
)
