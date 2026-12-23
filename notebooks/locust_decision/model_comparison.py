"""PSIS-LOO of the bimodal and unimodal models, overall and per locust."""
import arviz as az
import numpy as np


def loo_elpd_rows(models):
    """Per-model PSIS-LOO expected log predictive density.

    ``models`` maps a display name to its fit result (bimodal first,
    unimodal second - the figure fixes that order), and returns
    ``[(name, elpd, se), ...]`` in the same order.

    ArviZ 1.3 reports the estimate as ``loo.elpd`` / ``loo.se`` (the
    pre-1.0 ``elpd_loo`` key is gone); the scale kwarg was removed with the
    log scale now the only output.
    """
    rows = []
    for name, idata in models.items():
        loo = az.loo(idata, pointwise=True)
        rows.append((name, float(loo.elpd), float(loo.se)))
    return rows


def _pointwise_loo_contrib(idata):
    """Pointwise ELPD (and its SE) per observation for one fit result."""
    loo = az.loo(idata, pointwise=True)
    elpd_i = np.asarray(loo.elpd_i)
    # ArviZ no longer reports a per-observation SE (pre-1.0 arviz never did
    # either; the original notebook's defensive fallback was zeros), so the
    # aggregated per-individual error bars are zero-length, as in the
    # original analysis.
    se_i = np.zeros_like(elpd_i, dtype=float)
    return elpd_i.astype(float), se_i.astype(float)


def _aggregate_by_individual(values_i, se_i, individuals, n_ind):
    """Sum within-individual and combine SEs as sqrt(sum(se_i^2))."""
    val_ind = np.zeros(n_ind, dtype=float)
    se_ind = np.zeros(n_ind, dtype=float)
    for k in range(n_ind):
        mask = (individuals == k)
        val_ind[k] = values_i[mask].sum()
        se_ind[k] = np.sqrt(np.sum(se_i[mask] ** 2))
    return val_ind, se_ind


def elpd_by_individual(models, df):
    """Per-individual stratified ELPD contributions for both models, plus
    the pointwise difference (bimodal - unimodal) aggregated per animal.

    ``models`` is the same name->fit dictionary as :func:`loo_elpd_rows`
    (both entries are required); ``df`` provides the observation->animal
    mapping (``df["animal_id"]`` must be dense 0..n-1)."""
    individuals = np.asarray(df["animal_id"].to_numpy(), int)
    n_ind = individuals.max() + 1

    elpd_i_bi, se_i_bi = _pointwise_loo_contrib(models["Bimodal"])
    elpd_i_uni, se_i_uni = _pointwise_loo_contrib(models["Unimodal"])

    if (elpd_i_bi.shape[0] != individuals.shape[0]
            or elpd_i_uni.shape[0] != individuals.shape[0]):
        raise ValueError(
            f"Mismatch: loo_i lengths (bimodal={elpd_i_bi.shape[0]}, "
            f"unimodal={elpd_i_uni.shape[0]}) "
            f"but individuals={individuals.shape[0]}"
        )

    elpd_bi, se_bi = _aggregate_by_individual(
        elpd_i_bi, se_i_bi, individuals, n_ind)
    elpd_uni, se_uni = _aggregate_by_individual(
        elpd_i_uni, se_i_uni, individuals, n_ind)

    # Difference from the POINTWISE contributions (approx SE for the
    # difference assumes independence across models).
    delta_i = elpd_i_bi - elpd_i_uni
    se_delta_i = np.sqrt(se_i_bi ** 2 + se_i_uni ** 2)
    delta, se_delta = _aggregate_by_individual(
        delta_i, se_delta_i, individuals, n_ind)

    return {
        "elpd_bi": elpd_bi, "elpd_uni": elpd_uni,
        "se_bi": se_bi, "se_uni": se_uni,
        "delta": delta, "se_delta": se_delta,
    }
