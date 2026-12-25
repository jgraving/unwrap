"""Post-hoc computations for the locust marching notebook.

Each function computes what one figure or table shows, and the drawing is in
``plots.py``. The code is split by topic, and this module re-exports every
name, so callers keep using ``posthoc.<name>``:

* ``step_table``:            the table of steps and its scaled predictors;
* ``direction_agreement``:         each locust's own mean direction and concentration;
* ``order_density_effects``: agreement and alignment by order and density;
* ``model_comparison``:      the sampling gates and the leave-one-individual-out
  comparisons;
* ``ppc``:                   the data bootstrap and the posterior predictive
  checks.
"""
# ruff: noqa: F401  (this module re-exports every name it had before the split)
from .step_table import (
    DENS_MIN,
    DENS_MAX,
    normalize,
    log2_scale,
    design_matrix,
    fit_table,
    mean_direction_table,
)
from .direction_agreement import (
    standard_names,
    direction_agreement_eta,
    individual_directions,
    fitted_animals,
    POPULATION_PARAMETERS,
    population_table,
)
from .order_density_effects import (
    population_draws,
    new_animal_alignment,
    new_animal_pdf,
    order_effects,
    effects_table,
    observed_agreement,
    observed_resultant_lengths,
    alignment_stats,
    polar_pdf_stats,
)
from .model_comparison import (
    GATES,
    ANGLES,
    sampling_gates,
    direction_agreement_log_lik,
    compare_versions,
    direction_agreement_group_loo,
    direction_agreement_comparison,
    step_comparison,
)
from .ppc import (
    data_cell_bootstrap,
    model_cell_ppc,
    individual_ppc,
    condition_resultant_lengths,
    resultant_length_ppc,
)
