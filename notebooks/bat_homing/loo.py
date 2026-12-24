"""PSIS-LOO comparison of the von Mises-Uniform (vMU) mixture with the von
Mises baseline: totals, per-treatment and per-individual ELPD differences.
Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import pandas as pd

from unwrap.loo import compare_elpd, loo_pointwise, pareto_k_report

from .numerics import _format_treatment_name


def pointwise_loo(models, df_fit, var_name=None):
    """The PSIS-LOO of each fit in ``models`` (``{name: idata}``), one score per row
    of ``df_fit``, the exact table that every model was fitted to."""
    loo = {name: loo_pointwise(idata, var_name=var_name)[2] for name, idata in models.items()}
    for name, result in loo.items():
        if result.elpd_i.size != len(df_fit):
            raise ValueError(f"{name!r} has {result.elpd_i.size} scores and df_fit {len(df_fit)} "
                             "rows: df_fit must be the table used in all fits")
    return loo


def compute_psisloo_elpd_summary(models, df_fit, *, var_name=None, pareto_thresh=0.7,
                                 order_best_first=True):
    """The ELPD of each model with its SE and Pareto k diagnostics.

    ``models`` is ``{name: idata}``. Returns ``(table, best_name, loo)``,
    with the PSIS-LOO result of each model in ``loo``.
    """
    loo = pointwise_loo(models, df_fit, var_name)
    compared = compare_elpd(loo, threshold=pareto_thresh).set_index("model")
    best_name = compared.index[0]
    names = list(models)
    if order_best_first:
        names = [best_name] + [name for name in names if name != best_name]
    rows = []
    for name in names:
        k = pareto_k_report(loo[name].pareto_k, threshold=pareto_thresh)
        rows.append({
            "model": name,
            "elpd": compared.loc[name, "elpd"],
            "se_elpd": compared.loc[name, "se"],
            "is_best": name == best_name,
            "pareto_n": k["n"],
            f"pareto_n_gt_{pareto_thresh}": k["n_gt"],
            "pareto_max_k": k["max_k"],
            f"pareto_mean_excess_over_{pareto_thresh}": k["mean_excess"],
            f"pareto_max_excess_over_{pareto_thresh}": k["max_excess"],
        })
    return pd.DataFrame(rows), best_name, loo


def vmu_minus_vm(idata_vmu, idata_vm, df_fit, cells=(), var_name=None):
    """The ELPD of the vMU minus the vM model (:func:`unwrap.loo.compare_elpd`),
    in total or for every combination of the columns ``cells``, in the order
    in which they first appear in ``df_fit``."""
    loo = pointwise_loo({"vMU": idata_vmu, "vM": idata_vm}, df_fit, var_name)
    cells = list(cells)
    table = compare_elpd(loo, df_fit[cells] if cells else None, reference="vM")
    k_max = (table.groupby(cells, observed=True)["pareto_k_max"].transform("max") if cells
             else table["pareto_k_max"].max())
    table = table.assign(pareto_k_max=k_max)[table["model"] == "vMU"]
    table = table.rename(columns={"n": "n_obs", "se_delta": "se_delta_elpd"})
    columns = [*cells, "n_obs", "delta_elpd", "se_delta_elpd", "pareto_k_max"]
    if cells:
        table = df_fit[cells].drop_duplicates().merge(table, on=cells)
    return table[columns].reset_index(drop=True)


def treatment_labels(df_fit, treat_col, treat_name_col):
    """The label of each treatment, ``{treatment: label}``."""
    column = treat_name_col if treat_name_col in df_fit.columns else treat_col
    first = df_fit.drop_duplicates(treat_col)
    return {t: _format_treatment_name(str(name)) for t, name in zip(first[treat_col], first[column])}


def elpd_diff_total_and_by_treatment(idata_vmu, idata_vm, df_fit, *, treat_col="treatment",
                                     treat_name_col="treatmentName", var_name=None):
    """ELPD of the vMU minus the vM model, in total and within each treatment."""
    total = vmu_minus_vm(idata_vmu, idata_vm, df_fit, var_name=var_name)
    total = total.assign(row_type="total", treatment=None, label="Total")
    each = vmu_minus_vm(idata_vmu, idata_vm, df_fit, [treat_col], var_name)
    each = each.rename(columns={treat_col: "treatment"}).assign(row_type="treatment")
    labels = treatment_labels(df_fit, treat_col, treat_name_col)
    each["label"] = [labels[t] for t in each["treatment"]]
    columns = ["row_type", "treatment", "label", "n_obs", "delta_elpd", "se_delta_elpd", "pareto_k_max"]
    return pd.DataFrame([*total[columns].to_dict("records"), *each[columns].to_dict("records")])


def delta_by_individual_treatment(idata_vmu, idata_vm, df_fit, *, individual_col="tag",
                                  treat_col="treatment", treat_name_col="treatmentName",
                                  var_name=None):
    """ELPD of the vMU minus the vM model for each individual in each treatment."""
    table = vmu_minus_vm(idata_vmu, idata_vm, df_fit, [treat_col, individual_col], var_name)
    labels = treatment_labels(df_fit, treat_col, treat_name_col)
    table = table.rename(columns={treat_col: "treatment", individual_col: "individual"})
    table.insert(1, "treatment_label", [labels[t] for t in table["treatment"]])
    return table
