"""Post-hoc statistics for notebooks/bat_homing/bat_homing.ipynb.

Everything the thin notebook calls in one line. The code lives in topic
modules, and this module re-exports every name, so ``posthoc.<name>``
works as before:

* :mod:`.numerics`: shared von Mises, HDI and labelling helpers, and the
  descriptive per-tag circular summaries;
* :mod:`.modeling_table`: the full-trajectory modeling table;
* :mod:`.loo`: the PSIS-LOO comparison between the von Mises-Uniform (vMU)
  mixture and the von Mises baseline (totals, per-treatment and
  per-individual deltas);
* :mod:`.summaries`: the population- and tag-level parameter summaries
  and the vMU convergence check;
* :mod:`.ppc`: the hierarchical bootstrap posterior predictive checks
  (population, and one panel per tag);
* :mod:`.evidence`: the per-step posterior responsibility of the goal
  component, the directional evidence and the candidate onset steps;
* :mod:`.directedness`: the recency-weighted directedness smoothing and
  its distance-to-destination curves.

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

from unwrap.circular import sector_probability
from unwrap.link import circular_modulo, softplus
from unwrap.circular import (
    A_of_kappa,
    von_mises_kde,
    vonmises_pdf as vonmises_pdf_scalar,
    wrap_0_2pi,
    wrap_pi as wrap_angle,
)
from unwrap.inference import (
    graph_free_rvs,
    loo_pointwise as _loo_pointwise_elpd,
    pareto_k_report as _pareto_report,
    se_of_sum as _se_sum,
)

from .numerics import (  # noqa: E402
    KAPPA_UNIFORM,
    GOALWARD_HALF_WIDTHS_DEG,
    sigmoid,
    _stack_samples_first,
    hdi_along_samples_2col,
    circ_mean,
    hdi_band,
    vonmises_interval_mass,
    format_treatment_nicely,
    _title_first_alpha,
    _format_treatment_name,
    _treat_levels_and_labels,
    log_i0_stable,
    log_vonmises_pdf,
    LOG2PI,
    mean_resultant_length,
    sigmoid_normal_percentiles,
    hdi_1d,
    hdi_along_samples,
)
from .modeling_table import (  # noqa: E402
    build_modeling_table,
)
from .loo import (  # noqa: E402
    compute_psisloo_elpd_summary,
    elpd_diff_total_and_by_treatment,
    _guess_col,
    delta_by_individual_treatment,
)
from .summaries import (  # noqa: E402
    summarize_pop_p_kappa_mu_density0_goalward_alignment0_by_treatment,
    build_res_treat_from_vonmises_idata,
    summarize_taglevel_from_model_terms,
    treatment_new_bat_average,
    pop_summary_by_treatment_from_model_terms,
    VMU_CHECK_VARS,
    VMU_ANGULAR_VARS,
    vmu_convergence,
)
from .ppc import (  # noqa: E402
    tqdm,
    directed_component_contrasts,
    GroupData,
    summarize_band,
    Circle,
    format_polar,
    hist_density,
    tqdm_joblib,
    build_groups,
    hier_boot_resample_y,
    one_obs_boot_rep,
    bootstrap_observed,
    _stack_posterior,
    extract_simulation_arrays,
    simulate_one_draw,
    one_ppc_rep_for_treatment,
    posterior_predictive_summaries,
    format_treatment_title,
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
    _QuietBar,
    quiet_progress,
    ppc_grid,
)
from .evidence import (  # noqa: E402
    _next_pow_two,
    _fft_convolve_same_1d,
    _fft_convolve_same_rows,
    weighted_gaussian_smooth_draws,
    _posterior_prob_goal_per_step_curves,
    append_pgoal_post_to_df,
    LOG_UNIF_CIRCLE,
    evidence_log_ratio,
    _per_draw_mu_kappa,
    directional_evidence,
    append_evidence_to_df,
    restore_per_obs_deterministics,
    candidate_onset_steps,
)
from .directedness import (  # noqa: E402
    smooth_directedness,
    _finite_mean_axis1,
    _directedness_bin_edges,
    _directedness_curves_impl,
    population_curve_kernel_per_tag,
    tag_curves_kernel_by_treatment,
)
