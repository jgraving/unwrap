"""Post-hoc statistics for notebooks/bat_homing/bat_homing.ipynb.

Everything the thin notebook calls in one line. The code lives in topic
modules, and this module re-exports every name, so ``posthoc.<name>``
works as before:

* :mod:`.numerics`: draw stacking, sector probability and labelling helpers;
* :mod:`.loo`: the PSIS-LOO comparison between the von Mises-Uniform (vMU)
  mixture and the von Mises baseline (totals, per-treatment and
  per-individual deltas);
* :mod:`.summaries`: the population- and tag-level parameter summaries
  and the vMU convergence check;
* :mod:`.predictions`: the parameter table, the density of a new bat and the
  convergence checks of any of the four models;
* :mod:`.ppc`: the hierarchical bootstrap posterior predictive checks
  (population, and one panel per tag);
* :mod:`.evidence`: the posterior component probability of each step, the same
  with equal prior odds (directedness) and the candidate onset steps;
* :mod:`.directedness`: the directedness of each bat averaged in bins, and
  its curves over the distance to the destination, and the change point from
  undirected to directed flight.

The heavy implementations are the annotated notebook cells moved here
verbatim. The statistical odd choices of the annotated study (e.g. the
logit-space p_goal summary) are preserved.
"""
# ruff: noqa: F401  (this module re-exports every name it ever had)
from __future__ import annotations

import os

import numpy as np
import pandas as pd
import arviz as az
import matplotlib as mpl
from scipy.special import expit, logit
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Dict, List, Tuple
from scipy.stats import norm


from .numerics import (  # noqa: E402
    KAPPA_UNIFORM,
    GOALWARD_HALF_WIDTHS_DEG,
    mixture_draws,
    stack_draws,
    format_treatment_name,
)
from .loo import (  # noqa: E402
    compute_psisloo_elpd_summary,
    elpd_diff_total_and_by_treatment,
    delta_by_individual_treatment,
)
from .summaries import (  # noqa: E402
    summarize_pop_p_kappa_mu_density0_goalward_alignment0_by_treatment,
    summarize_taglevel_from_model_terms,
    treatment_new_individual_average,
    VMU_CHECK_VARS,
    VMU_ANGULAR_VARS,
    vmu_convergence,
)
from .ppc import (  # noqa: E402
    tqdm,
    directed_component_contrasts,
    GroupData,
    summarize_band,
    format_polar,
    hist_density,
    tqdm_joblib,
    build_groups,
    hier_boot_resample_y,
    one_obs_boot_rep,
    bootstrap_observed,
    extract_simulation_arrays,
    simulate_one_draw,
    one_ppc_rep_for_treatment,
    posterior_predictive_summaries,
    RNG_SEED,
    EDGE_RADIUS,
    AMP,
    THETA_N,
    HDI_PROB,
    KAPPA_KDE,
    N_BOOT,
    MAX_DRAWS,
    N_JOBS,
    PREFER,
    individual_ppc,
    quiet_progress,
    ppc_grid,
)
from .evidence import (  # noqa: E402
    append_pgoal_post_to_df,
    append_evidence_to_df,
    restore_per_obs_deterministics,
)
from .directedness import (  # noqa: E402
    population_curve_kernel_per_tag,
    tag_curves_kernel_by_treatment,
    main_onset,
    onset_peaks,
    onset_probability,
)
from .predictions import (  # noqa: E402
    population_table,
    new_individual_density,
    individual_density,
    observed_density,
    sampling_checks,
)
