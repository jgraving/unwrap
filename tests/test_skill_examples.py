"""The Python code of the analysis skill runs with the current package.

Agents copy this code into other people's analyses, so an example that no longer
matches the package fails here. Nothing is fitted: draws from the prior stand in
for the posterior, which is enough to run the functions that read a fit.
"""

import importlib
import pathlib
import re

import numpy as np
import pandas as pd
import pytest
import xarray as xr

SKILL = pathlib.Path(__file__).resolve().parents[1] / "skills" / "unwrap-circular-analysis"
N_ANIMALS, N_PER_ANIMAL = 6, 20


def code_blocks(name):
    """The Python code blocks of a reference page, by the heading above them."""
    blocks = {}
    heading = None
    text = (SKILL / "references" / name).read_text(encoding="utf-8")
    for match in re.finditer(r"^## ([^\n]+)$|^```python\n(.*?)^```", text, re.MULTILINE | re.DOTALL):
        if match[1]:
            heading = match[1]
        else:
            blocks[heading] = blocks.get(heading, "") + match[2]
    return blocks


BLOCKS = code_blocks("python.md")


def without_fit(code):
    """The code without the line that samples."""
    kept = [line for line in code.splitlines() if "model.fit(" not in line]
    assert len(kept) == len(code.splitlines()) - 1, "expected one model.fit line"
    return "\n".join(kept)


@pytest.fixture
def headings():
    rng = np.random.default_rng(1)
    n = N_ANIMALS * N_PER_ANIMAL
    treat = np.tile([0, 1], n // 2)
    return pd.DataFrame({
        "heading_deg": rng.uniform(0, 360, n),
        "x": rng.normal(size=n),
        "treat": treat,
        "treatment": np.where(treat, "light", "dark"),
        "animal": np.repeat([f"a{i}" for i in range(N_ANIMALS)], N_PER_ANIMAL)})


@pytest.fixture
def names(headings):
    """What the code can use: the table, the seed and the first block's imports."""
    names = {"df": headings, "SEED": 1}
    exec(BLOCKS["Prepare angles"], names)
    return names


def prior_as_posterior(model):
    """Two chains of prior draws, in the form of a fit."""
    model.build()
    prior = model.prior_predictive(draws=40, random_seed=1)
    draws = prior["prior"].to_dataset()
    chains = [draws.isel(chain=0, draw=slice(i * 20, (i + 1) * 20)).drop_vars("draw")
              for i in range(2)]
    posterior = xr.concat(chains, dim="chain").transpose("chain", "draw", ...)
    posterior = posterior.assign_coords(chain=[0, 1], draw=np.arange(20))
    stats = xr.Dataset({"diverging": (("chain", "draw"), np.zeros((2, 20), dtype=bool))})
    return xr.DataTree.from_dict({"posterior": posterior, "sample_stats": stats,
                                  "observed_data": prior["observed_data"].to_dataset()})


def test_headings_from_positions(names):
    pytest.importorskip("numba")
    pytest.importorskip("shapely")
    names["positions"] = pd.DataFrame({
        "trajectory": np.repeat(["one", "two"], 30), "animal": np.repeat(["a", "b"], 30),
        "treatment": np.repeat(["dark", "light"], 30),
        "x": np.tile(np.linspace(0, 6, 30), 2), "y": 0.0})
    exec(BLOCKS["Headings from tracked positions"], names)
    # Both animals walk along the x axis toward the goal at (10, 0).
    assert names["steps"]["animal"].nunique() == 2
    np.testing.assert_allclose(names["steps"]["rel"], 0, atol=1e-6)


def test_circular_glm(names):
    exec(without_fit(BLOCKS["Circular GLM"]), names)
    names["model"].build()


def test_multilevel_glm_and_what_reads_its_fit(names, headings):
    exec(without_fit(BLOCKS["Circular GLM"]), names)
    exec(without_fit(BLOCKS["Multilevel circular GLM (repeated measures)"]), names)
    names["idata"] = prior_as_posterior(names["model"])
    diagnostics = BLOCKS["Diagnostics and summaries"]
    assert "assert check.passed\n" in diagnostics
    exec(diagnostics.replace("assert check.passed\n", ""), names)  # prior draws are no fit
    exec(BLOCKS["Per-observation mu and kappa, and the log-likelihood"], names)
    assert names["mu_draws"].shape == names["kappa_draws"].shape == (2, 20, len(headings))
    assert "log_likelihood" in names["idata"].children


def test_functions_named_in_the_skill_exist():
    """Every ``unwrap.module.name`` in the skill can be imported."""
    missing = []
    for page in sorted(SKILL.rglob("*.md")):
        text = page.read_text(encoding="utf-8")
        for path in sorted(set(re.findall(r"\bunwrap(?:\.[A-Za-z_]\w*)+", text))):
            file = SKILL.parents[1].joinpath(*path.split("."))
            module, name = path.rsplit(".", 1)
            if not (file.is_dir() or file.with_suffix(".py").is_file()
                    or hasattr(importlib.import_module(module), name)):
                missing.append(f"{page.name}: {path}")
    assert not missing, missing


def test_example_folders_named_in_the_skill_exist():
    text = (SKILL / "SKILL.md").read_text(encoding="utf-8")
    examples = text[text.index("Pick the closest worked example"):text.index("Python notebooks are in")]
    listed = set(re.findall(r"`([a-z]+(?:_[a-z]+)+)`", examples))
    folders = {path.name for path in (SKILL.parents[1] / "notebooks").iterdir()
               if (path / f"{path.name}.ipynb").is_file()}
    assert listed == folders
