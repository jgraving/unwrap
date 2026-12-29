"""Model comparison by ELPD: totals, cells, individuals and references."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from numpy.testing import assert_allclose

from unwrap.cells import label_cells
from unwrap.loo import GroupLOO, compare_elpd, loo_pointwise

N = 60
rng = np.random.default_rng(0)
ANIMAL = np.repeat(list("abcdef"), 10)
TREATMENT = np.tile(["treated", "control"], N // 2)
A = rng.normal(-1.0, 0.3, N)
B = A - 0.2 + rng.normal(0, 0.1, N)
C = A - 0.5


def row(table, model, **cell):
    for name, value in cell.items():
        table = table[table[name] == value]
    return table[table["model"] == model].iloc[0]


def test_ranking_with_paired_differences():
    table = compare_elpd({"C": C, "A": A, "B": B})
    assert table["model"].tolist() == ["A", "B", "C"]
    b, d = row(table, "B"), B - A
    assert_allclose(b["delta_elpd"], d.sum())
    assert_allclose(b["se_delta"], np.sqrt(N * d.var(ddof=1)))
    assert_allclose(b["se"], np.sqrt(N * B.var(ddof=1)))
    assert b["n_better"] == (d > 0).sum()
    best = row(table, "A")
    assert best["delta_elpd"] == best["se_delta"] == best["n_better"] == 0


def test_standard_error_over_individuals():
    """An advantage that varies between individuals is less certain than its steps suggest."""
    shift = dict(zip("abcdef", [0.5, -0.4, 0.6, -0.3, 0.4, 0.1]))
    D = A + np.array([shift[a] for a in ANIMAL])
    r = row(compare_elpd({"A": A, "D": D}, group=ANIMAL, reference="A"), "D")
    per_animal = 10 * np.array(list(shift.values()))
    assert_allclose(r["se_delta_group"], np.sqrt(6 * per_animal.var(ddof=1)))
    assert r["n_groups"] == 6 and r["n_better"] == 4
    assert r["se_delta_group"] > 2.5 * r["se_delta"]


def test_cells_add_up_and_keep_the_reference():
    scores = {"A": A, "B": B}
    total = row(compare_elpd(scores), "B")
    cells = compare_elpd(scores, {"treatment": TREATMENT, "animal": ANIMAL})
    assert len(cells) == 2 * 12
    b = cells[cells["model"] == "B"]
    assert_allclose(b["delta_elpd"].sum(), total["delta_elpd"])
    keep = (TREATMENT == "control") & (ANIMAL == "c")
    assert_allclose(row(cells, "B", treatment="control", animal="c")["elpd"], B[keep].sum())


def test_ladder_of_models():
    table = compare_elpd({"C": C, "B": B, "A": A}, reference="previous")
    assert table["model"].tolist() == ["C", "B", "A"]
    assert np.isnan(table["delta_elpd"][0]) and np.isnan(table["se_delta"][0])
    assert_allclose(table["delta_elpd"][1:], [(B - C).sum(), (A - B).sum()])


def test_labelled_scores_are_matched_by_label():
    a = pd.DataFrame({"elpd_i": [1.0, 2.0, 3.0], "pareto_k": [0.1, 0.9, 0.2]}, index=list("xyz"))
    b = a.iloc[::-1].assign(elpd_i=[3.5, 2.5, 1.5])
    table = compare_elpd({"a": a, "b": b}, by=pd.Series(["u", "u", "v"], index=list("xyz")),
                         reference="a")
    assert_allclose(table[table["model"] == "b"]["delta_elpd"], [1.0, 0.5])
    for model in "ab":
        assert row(table, model, cell="u")["pareto_k_max"] == 0.9
        assert row(table, model, cell="u")["n_k_over_threshold"] == 1
        assert row(table, model, cell="v")["n_k_over_threshold"] == 0
    with pytest.raises(ValueError, match="different orders"):
        compare_elpd({"a": a, "b": b}, by=["u", "u", "v"])
    with pytest.raises(ValueError, match="different groups"):
        compare_elpd({"a": a, "b": b.rename(index={"x": "w"})})


def test_fits_and_loo_results():
    def fit(seed):
        g = np.random.default_rng(seed)
        coords = {"chain": [0, 1], "draw": range(200)}
        return xr.DataTree.from_dict({
            "posterior": xr.Dataset({"x": (("chain", "draw"), g.normal(size=(2, 200)))}, coords=coords),
            "log_likelihood": xr.Dataset({"y": (("chain", "draw", "obs"),
                                                A + 0.1 * seed * g.normal(size=(2, 200, N)))}, coords=coords)})

    fits = {"one": fit(1), "two": fit(2)}
    from_fits = compare_elpd(fits, group=ANIMAL)
    from_loo = compare_elpd({name: loo_pointwise(f)[2] for name, f in fits.items()}, group=ANIMAL)
    pd.testing.assert_frame_equal(from_fits, from_loo)
    assert_allclose(row(from_fits, "one")["elpd"], loo_pointwise(fits["one"])[0].sum())


def test_wrong_input_is_refused():
    with pytest.raises(ValueError, match="no results"):
        compare_elpd({})
    with pytest.raises(ValueError, match="scores"):
        compare_elpd({"A": A, "B": B[:-1]})
    with pytest.raises(ValueError, match="unknown reference"):
        compare_elpd({"A": A}, reference="Z")


def test_label_cells():
    assert label_cells(None, 3)[0][0] == {}
    groups = label_cells(pd.Series([2, 1, 2], name="bin", index=[7, 8, 9]), 3)
    assert [labels for labels, _ in groups] == [{"bin": 1}, {"bin": 2}]
    assert groups[1][1].tolist() == [0, 2]
    with pytest.raises(ValueError, match="one label"):
        label_cells(["a"], 3)


def test_unusable_labels_and_scores_are_refused():
    scores = {"A": A, "B": B}
    with pytest.raises(ValueError, match="1 missing"):
        compare_elpd({"A": A, "B": np.r_[np.nan, B[1:]]})
    with pytest.raises(ValueError, match="group has shape"):
        compare_elpd(scores, group=ANIMAL[1:])
    with pytest.raises(ValueError, match="1 of 60 scores have no group"):
        compare_elpd(scores, group=np.r_[[None], ANIMAL[1:]])
    with pytest.raises(ValueError, match="1 of 60 observations have no label"):
        compare_elpd(scores, by=np.r_[[None], TREATMENT[1:]])
    with pytest.raises(ValueError, match="rename"):
        compare_elpd(scores, {"model": TREATMENT})


def test_repeated_labels_and_infinite_scores_are_refused():
    repeated = pd.Series([-1.0, -2.0, -3.0], index=["a", "b", "b"])
    unique = pd.Series([-1.0, -2.0, -100.0], index=["a", "b", "c"])
    for scores in ({"A": repeated, "B": unique}, {"A": unique, "B": repeated},
                   {"A": repeated, "B": repeated}):
        with pytest.raises(ValueError, match="more than once, such as 'b'"):
            compare_elpd(scores)
    for value in (np.inf, -np.inf):
        with pytest.raises(ValueError, match="1 infinite"):
            compare_elpd({"A": A, "B": np.r_[value, B[1:]]})


def test_threshold_of_a_group_score():
    def score(threshold):
        return GroupLOO(np.zeros(3), np.array([0.1, 0.6, 0.8]), list("xyz"), None, None, threshold)

    scores = {"loose": score(0.7), "strict": score(0.5)}
    table = compare_elpd(scores)
    assert row(table, "loose")["n_k_over_threshold"] == 1
    assert row(table, "strict")["n_k_over_threshold"] == 2
    assert (compare_elpd(scores, threshold=0.05)["n_k_over_threshold"] == 3).all()


def test_missing_and_infinite_pareto_k_count_as_unreliable():
    score = GroupLOO(np.zeros(4), np.array([0.1, 0.8, np.inf, np.nan]), list("wxyz"), None, None, 0.7)
    assert score.needs_refit.tolist() == ["x", "y", "z"]
    assert row(compare_elpd({"A": score}), "A")["n_k_over_threshold"] == 3
