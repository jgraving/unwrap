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
* :mod:`.predictions`: the parameter table, the population-level density and the
  convergence checks of any of the four models;
* :mod:`.ppc`: the posterior predictive checks (the population level in
  each treatment, and each observed bat);
* :mod:`.evidence`: the posterior component probability of each step, the same
  with equal prior odds (directedness) and the candidate onset steps;
* :mod:`.directedness`: the directedness of each bat over the distance to its
  destination, and the change point from undirected to directed flight.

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
    directed_component_contrasts,
    population_ppc,
    individual_ppc,
)
from .evidence import (  # noqa: E402
    append_pgoal_post_to_df,
    append_evidence_to_df,
    restore_per_obs_deterministics,
)
from .directedness import (  # noqa: E402
    align_to_onset,
    cumulative_probability,
    individual_curves,
    describe_onset,
    evidence_by_flight,
    flight_evidence,
    main_onset,
    mean_over_bats,
    null_directedness,
    null_log_ratios,
    onset_peaks,
    onset_probability,
    onset_summary,
    onset_table,
    sample_onsets,
)
from .predictions import (  # noqa: E402
    population_table,
    new_individual_density,
    individual_density,
    sampling_checks,
)
