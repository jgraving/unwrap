"""PSIS-LOO comparison of the von Mises-Uniform (vMU) mixture with the von
Mises baseline: totals, per-treatment and per-individual ELPD differences.
Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.inference import (
    loo_pointwise as _loo_pointwise_elpd,
    pareto_k_report as _pareto_report,
    se_of_sum as _se_sum,
)

from .numerics import _format_treatment_name


# ---------------------------------------------------------------------------
# PSIS-LOO model comparison (vMU mixture vs the von Mises baseline)
# ---------------------------------------------------------------------------
def compute_psisloo_elpd_summary(
    models,          # dict: {name: idata}  (insertion order matters)
    df_fit,          # EXACT df used in all fits (same rows/order)
    *,
    var_name=None,
    pareto_thresh=0.7,
    order_best_first=True,
):
    """
    Compute PSIS-LOO pointwise ELPD and return a summary table with *absolute* ELPD
    (no deltas).

    Columns:
      - elpd: sum of pointwise elpd (loo_i)
      - se_elpd: rough SE for that sum (based on pointwise variability)
      - is_best: True for max elpd model (optional ordering)
      - pareto diagnostics summary
    """
    if not isinstance(models, dict) or len(models) < 1:
        raise ValueError("models must be a non-empty dict: {name: idata}")

    model_order = list(models.keys())  # preserves insertion order
    n = len(df_fit)

    loo_i_map = {}
    pareto_k_map = {}
    loo_obj_map = {}
    total_elpd = {}
    se_elpd = {}

    for name in model_order:
        idata = models[name]
        loo_i, k, loo = _loo_pointwise_elpd(idata, var_name=var_name)

        if loo_i.size != n:
            raise ValueError(
                f"Row mismatch for model '{name}': df_fit has {n} rows but loo_i has {loo_i.size}. "
                "df_fit MUST be the exact df used in all fits (same rows/order)."
            )

        loo_i_map[name] = loo_i
        pareto_k_map[name] = k
        loo_obj_map[name] = loo

        total_elpd[name] = float(np.sum(loo_i))
        se_elpd[name] = _se_sum(loo_i)

    best_name = max(total_elpd, key=total_elpd.get)

    if order_best_first:
        ordered_names = [best_name] + [m for m in model_order if m != best_name]
    else:
        ordered_names = model_order

    rows = []
    for name in ordered_names:
        rep = _pareto_report(pareto_k_map[name], threshold=pareto_thresh)
        rows.append({
            "model": name,
            "elpd": total_elpd[name],
            "se_elpd": se_elpd[name],
            "is_best": (name == best_name),
            "pareto_n": rep["n"],
            f"pareto_n_gt_{pareto_thresh}": rep["n_gt"],
            "pareto_max_k": rep["max_k"],
            f"pareto_mean_excess_over_{pareto_thresh}": rep["mean_excess"],
            f"pareto_max_excess_over_{pareto_thresh}": rep["max_excess"],
        })

    out = pd.DataFrame(rows)

    cache = {
        "loo_i_map": loo_i_map,
        "pareto_k_map": pareto_k_map,
        "loo_obj_map": loo_obj_map,
        "total_elpd": total_elpd,
        "se_elpd": se_elpd,
        "model_order": model_order,
        "ordered_names": ordered_names,
        "best_name": best_name,
    }
    return out, best_name, cache


def elpd_diff_total_and_by_treatment(
    idata_vmu,
    idata_vm,
    df_fit,
    *,
    treat_col="treatment",
    treat_name_col="treatmentName",
    var_name=None,
):
    """
    Compute ΔELPD = vMU - vM:
      - total across all rows
      - stratified by treatment group
    df_fit MUST be the exact rows/order used in both fits.
    """
    vmu_i, vmu_k, _loo_vmu = _loo_pointwise_elpd(idata_vmu, var_name=var_name)
    vm_i,  vm_k,  _loo_vm  = _loo_pointwise_elpd(idata_vm,  var_name=var_name)

    n = len(df_fit)
    if vmu_i.size != n or vm_i.size != n:
        raise ValueError(
            f"Row mismatch: df_fit has {n} rows but loo_i has "
            f"{vmu_i.size} (vMU) and {vm_i.size} (vM)."
        )

    delta_i = vmu_i - vm_i
    k_max_i = np.maximum(vmu_k, vm_k)

    cols = [treat_col]
    if treat_name_col in df_fit.columns:
        cols.append(treat_name_col)

    tmp = df_fit[cols].copy().reset_index(drop=True)
    tmp["delta_i"] = delta_i
    tmp["k_max_i"] = k_max_i

    rows = []

    # TOTAL row
    rows.append({
        "row_type": "total",
        "treatment": None,
        "label": "Total",
        "n_obs": int(len(tmp)),
        "delta_elpd": float(np.sum(tmp["delta_i"].to_numpy())),
        "se_delta_elpd": _se_sum(tmp["delta_i"].to_numpy()),
        "pareto_k_max": float(np.max(tmp["k_max_i"].to_numpy())) if len(tmp) else np.nan,
    })

    # BY TREATMENT rows
    for treat, sub in tmp.groupby(treat_col, sort=False):
        tname = sub[treat_name_col].iloc[0] if treat_name_col in sub.columns else str(treat)
        rows.append({
            "row_type": "treatment",
            "treatment": treat,
            "label": _format_treatment_name(tname),
            "n_obs": int(len(sub)),
            "delta_elpd": float(np.sum(sub["delta_i"].to_numpy())),
            "se_delta_elpd": _se_sum(sub["delta_i"].to_numpy()),
            "pareto_k_max": float(np.max(sub["k_max_i"].to_numpy())) if len(sub) else np.nan,
        })

    return pd.DataFrame(rows)


def _guess_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None


def delta_by_individual_treatment(
    idata_vmu,
    idata_vm,
    df_fit,
    *,
    individual_col=None,
    treat_col="treatment",
    treat_name_col="treatmentName",
    var_name=None,
):
    """
    Pointwise Δelpd = vMU - vM, aggregated per (individual, treatment).
    df_fit MUST be the exact rows/order used to fit BOTH models.
    """
    if individual_col is None:
        individual_col = _guess_col(df_fit, ["individual", "participant", "subject", "id", "ID"])
        if individual_col is None:
            raise ValueError(
                "Couldn't guess individual column. Pass individual_col='...'. "
                f"Available columns: {list(df_fit.columns)}"
            )

    vmu_i, vmu_k, _loo_vmu = _loo_pointwise_elpd(idata_vmu, var_name=var_name)
    vm_i,  vm_k,  _loo_vm  = _loo_pointwise_elpd(idata_vm,  var_name=var_name)

    n = len(df_fit)
    if vmu_i.size != n or vm_i.size != n:
        raise ValueError(
            f"Row mismatch: df_fit has {n} rows but loo_i has "
            f"{vmu_i.size} (vMU) and {vm_i.size} (vM)."
        )

    delta_i = vmu_i - vm_i
    k_max_i = np.maximum(vmu_k, vm_k)

    cols = [individual_col, treat_col]
    if treat_name_col in df_fit.columns:
        cols.append(treat_name_col)

    tmp = df_fit[cols].copy().reset_index(drop=True)
    tmp["delta_i"] = delta_i
    tmp["k_max_i"] = k_max_i

    out = []
    gb_cols = [treat_col, individual_col]
    for (treat, indiv), sub in tmp.groupby(gb_cols, sort=False):
        v = sub["delta_i"].to_numpy()
        tname = sub[treat_name_col].iloc[0] if treat_name_col in sub.columns else str(treat)
        out.append({
            "treatment": treat,
            "treatment_label": _format_treatment_name(tname),
            "individual": indiv,
            "n_obs": int(v.size),
            "delta_elpd": float(np.sum(v)),
            "se_delta_elpd": _se_sum(v),
            "pareto_k_max": float(np.max(sub["k_max_i"].to_numpy())) if len(sub) else np.nan,
        })

    return pd.DataFrame(out)
