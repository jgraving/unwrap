"""The locust mixture is checked for convergence on its sorted parameters only."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("pymc")
pd = pytest.importorskip("pandas")
az = pytest.importorskip("arviz")

NOTEBOOKS = Path(__file__).resolve().parents[1] / "notebooks"
if str(NOTEBOOKS) not in sys.path:
    sys.path.insert(0, str(NOTEBOOKS))

from locust_decision import models  # noqa: E402

NB = NOTEBOOKS / "locust_decision"
SORTED = {"mu_pop_sorted", "mu_kappa_sorted", "mu_sorted", "kappa_pop_sorted",
          "kappa_sigma_sorted", "kappa_sorted", "weights_pop_sorted", "weights_sorted"}


@pytest.fixture(scope="module")
def model():
    rng = np.random.default_rng(0)
    return models.build_bimodal(pd.DataFrame({
        "animal_id": np.repeat(np.arange(3), 5),
        "direction": rng.uniform(-np.pi, np.pi, 15)}))


def _posterior(names=None, swap_chain=True, seed=0):
    """Four chains of a two-component posterior, one with the components in
    the opposite order in every unsorted parameter."""
    rng = np.random.default_rng(seed)
    noise = lambda *shape: 0.05 * rng.standard_normal((4, 500, *shape))  # noqa: E731
    pair = {"mu_pop": (-1.4, 1.4), "mu_kappa": (27.0, 21.0), "kappa_pop": (2.3, 2.1),
            "kappa_sigma": (1.0, 0.6), "weights_pop": (0.45, 0.55)}
    out = {}
    for name, value in pair.items():
        out[f"{name}_sorted"] = np.array(value) + noise(2)
    for name, value in {"mu": (-1.4, 1.4), "kappa": (2.3, 2.1), "weights": (0.45, 0.55)}.items():
        out[f"{name}_sorted"] = np.array(value) + noise(3, 2)
    for name in ("mu_pop", "mu_kappa", "kappa_sigma"):
        raw = out[f"{name}_sorted"].copy()
        if swap_chain:
            raw[3] = raw[3][..., ::-1]
        out[f"{name}_unsorted"] = raw
    logit = 0.2 + noise()
    if swap_chain:
        logit[3] *= -1
    out["weights_logit_pop_unsorted"] = logit
    out["logit_sigma"] = 1.0 + noise()
    return az.from_dict({"posterior": out,
                         "sample_stats": {"diverging": np.zeros((4, 500), bool)}})


def test_every_model_variable_says_whether_it_is_sorted(model):
    names = {v.name for v in model.free_RVs + model.deterministics}
    assert {n for n in names if n.endswith("_sorted")} == SORTED
    assert names - SORTED - {n for n in names if n.endswith("_unsorted")} == {"logit_sigma"}
    assert {v.name for v in model.deterministics} == SORTED


def test_gate_reads_only_sorted_parameters(model):
    names = {v.name for v in model.free_RVs + model.deterministics}
    empty = az.from_dict({"posterior": {n: np.zeros((2, 5)) for n in names}})
    assert set(models.gated_parameters(empty.posterior)) == SORTED | {"logit_sigma"}


def test_gate_ignores_the_order_a_chain_picked(monkeypatch):
    seen = []
    from unwrap import diagnostics

    check_convergence = diagnostics.check_convergence

    def spy(*args, **kwargs):
        check = check_convergence(*args, **kwargs)
        seen.extend(check.table.index.astype(str))
        return check

    monkeypatch.setattr(diagnostics, "check_convergence", spy)
    assert models.mixture_gate(_posterior()).empty
    assert seen
    assert not [n for n in seen if "_unsorted" in n or n.startswith("weights_logit_pop")]
    assert {n.split("[")[0] for n in seen} == SORTED | {"logit_sigma"}


def test_gate_fails_on_a_sorted_parameter_that_does_not_mix():
    idata = _posterior()
    idata.posterior["mu_sorted"].values[3, :, 1] = idata.posterior["mu_sorted"].values[3, :, 1, ::-1]
    failed = models.mixture_gate(idata)
    assert len(failed) and all(n.startswith("mu_sorted[1") for n in failed.index.astype(str))


@pytest.mark.parametrize("old, new", [("mu_sorted", "mu"), ("weights_logit_pop_unsorted",
                                                          "weights_logit_pop")])
def test_a_parameter_without_its_suffix_stops_the_gate(old, new):
    data = {k: v.values for k, v in _posterior().posterior.data_vars.items()}
    data[new] = data.pop(old)
    with pytest.raises(ValueError, match="suffix"):
        models.mixture_gate(az.from_dict({"posterior": data}))


def test_saved_fits_get_the_sorted_names():
    new = _posterior()
    old = {}
    for name, value in new.posterior.data_vars.items():
        name = name.removesuffix("_sorted") if name.endswith("_sorted") else name
        old["weights_logit_pop" if name == "weights_logit_pop_unsorted" else name] = value.values
    renamed = models.name_sorted(az.from_dict({"posterior": old}))
    assert set(renamed.posterior.data_vars) == set(new.posterior.data_vars)
    assert set(renamed.posterior.dims) == set(new.posterior.dims)
    for name in new.posterior.data_vars:
        np.testing.assert_array_equal(renamed.posterior[name].values, new.posterior[name].values)
    assert models.name_sorted(renamed) is renamed


def test_name_sorted_leaves_the_one_direction_fit_alone():
    fit = az.from_dict({"posterior": {"mu_pop": np.zeros((2, 5)), "mu": np.zeros((2, 5, 3))}})
    assert models.name_sorted(fit) is fit


def test_notebook_model_uses_the_same_names(model):
    cells = json.loads((NB / "locust_decision.ipynb").read_text(encoding="utf-8"))["cells"]
    source = next(s for s in ("".join(c["source"]) for c in cells)
                  if "as hierarchical_directional_model_bimodal:" in s)
    for v in model.free_RVs + model.deterministics:
        assert f'"{v.name}"' in source


def test_notebook_gate_is_the_tested_one():
    source = (NB / "posthoc.py").read_text(encoding="utf-8")
    assert "from .models import mixture_gate" in source
    assert "def mixture_gate" not in source


def test_r_twin_checks_only_sorted_quantities():
    source = (NOTEBOOKS.parent / "notebooks_r" / "locust_decision" / "posthoc.R").read_text(encoding="utf-8")
    mixture = source[source.index("quantities <- list(logit_sigma"):source.index("chain_matrix <-")]
    names = re.findall(r'quantities\[\[paste0\("([a-z_]+)\[', mixture)
    assert set(names) == SORTED - {"weights_pop_sorted"}
    assert "weights_pop_sorted = wp)" in mixture
    gate = source[source.index("diagnose_state <-"):]
    assert gate.splitlines()[1].strip() == "check_sorted_names(state)"
