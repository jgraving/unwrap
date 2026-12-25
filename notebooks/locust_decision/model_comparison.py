"""PSIS-LOO of the bimodal and unimodal models, overall and per locust."""
import arviz as az

from unwrap.loo import compare_elpd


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


def elpd_comparison(models, df):
    """Both models' PSIS-LOO ELPD and their paired difference, with standard
    errors over headings and over locusts (:func:`unwrap.loo.compare_elpd`).
    The headings of a locust are not independent, so use the one over locusts."""
    return compare_elpd(models, group=df["animal_id"], reference="Unimodal")


def elpd_by_individual(models, df):
    """Each animal's share of the ELPD of both models, and the difference
    (bimodal minus unimodal), one row per animal.

    ``models`` is the same name->fit dictionary as :func:`loo_elpd_rows`
    (both entries are required) and ``df`` the table they were fitted to."""
    table = compare_elpd({name: models[name] for name in ("Bimodal", "Unimodal")},
                         by=df["animal_id"], reference="Unimodal")
    return table.pivot(index="animal_id", columns="model", values="elpd").assign(
        difference=lambda t: t["Bimodal"] - t["Unimodal"])
