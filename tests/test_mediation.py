"""Splitting a treatment's effect: exact cases, and a Bambi model end to end."""
import bambi as bmb
import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose

from unwrap.mediation import DIRECT, CounterfactualPairs, split_effect
from unwrap.population import SimulatedGroups

B = np.linspace(0.5, 1.5, 20)        # draws of a coefficient


def observations(n=400, seed=0):
    rng = np.random.default_rng(seed)
    treated = np.arange(n) % 2
    speed = rng.normal(size=n) + 1.5 * treated
    return pd.DataFrame({"treated": treated, "speed": speed,
                         "twin": speed + 0.1 * rng.normal(size=n),
                         "distance": rng.normal(size=n) - treated,
                         "size": rng.normal(size=n)})


MEDIATORS = {"Speed": "speed", "Distance": "distance"}


def additive(table):
    return (0.7 * table["treated"].to_numpy() + B[:, None] * table["speed"].to_numpy()
            - 0.4 * table["distance"].to_numpy() + 3.0 * table["size"].to_numpy())


@pytest.mark.parametrize("within", ["interventional", "conditional"])
def test_parts_add_up_to_the_total(within):
    split = split_effect(additive, observations(), "treated", MEDIATORS, within=within)
    assert list(split.contributions) == [DIRECT, "Speed", "Distance"]
    assert_allclose(sum(split.contributions.values()), split.total)
    assert_allclose(split.indirect, split.contributions["Speed"] + split.contributions["Distance"])


def test_additive_model_gives_each_term_its_own_change():
    data = observations()
    split = split_effect(additive, data, "treated", MEDIATORS)
    pre, post = (data.iloc[rows] for rows in (split.pairs.control, split.pairs.treated))
    assert_allclose(split.direct, 0.7)
    assert_allclose(split.contributions["Speed"], B * (post["speed"].mean() - pre["speed"].mean()))
    assert_allclose(split.contributions["Distance"],
                    -0.4 * (post["distance"].mean() - pre["distance"].mean()))


def test_correlated_mediator_without_an_effect():
    """It gets nothing when the others are held, and shares credit when not."""
    data, mediators = observations(), {"Speed": "speed", "Twin": "twin"}
    held = split_effect(additive, data, "treated", mediators)
    assert_allclose(held.contributions["Twin"], 0.0, atol=1e-12)
    shared = split_effect(additive, data, "treated", mediators, within="conditional")
    assert shared.contributions["Twin"].mean() > 0.2
    for name in ("direct", "indirect", "total"):
        assert_allclose(getattr(shared, name), getattr(held, name), atol=1e-12)


def test_interaction_is_shared_equally():
    """treated * speed: half of the interaction goes to each."""
    data = observations()
    split = split_effect(lambda t: B * float((t["treated"] * t["speed"]).mean()),
                         data, "treated", {"Speed": "speed"})
    pre, post = (data["speed"].iloc[rows].mean()
                 for rows in (split.pairs.control, split.pairs.treated))
    assert_allclose(split.direct, B * (pre + post) / 2)
    assert_allclose(split.contributions["Speed"], B * (post - pre) / 2)


def test_tables_move_only_what_was_asked():
    data = observations().assign(group=lambda d: pd.Categorical(np.where(d.treated, "drug", "sham")))
    pairs = CounterfactualPairs(data, "group", {"Motion": ["speed", "twin"], "Distance": "distance"},
                                levels=("sham", "drug"), n_pairs=50)
    pre, post = (data.iloc[rows].reset_index(drop=True) for rows in (pairs.control, pairs.treated))
    pd.testing.assert_frame_equal(pairs.table(), pre)
    moved = pairs.table({"Motion"})
    assert_allclose(moved[["speed", "twin"]], post[["speed", "twin"]])
    assert_allclose(moved[["distance", "size"]], pre[["distance", "size"]])
    assert (moved["group"] == "sham").all()
    direct = pairs.table({DIRECT})
    assert (direct["group"] == "drug").all() and direct["group"].dtype == data["group"].dtype


def test_table_of_the_split():
    table = split_effect(additive, observations(), "treated", MEDIATORS).table().set_index("factor")
    assert list(table.index) == [DIRECT, "Speed", "Distance", "Total", "Indirect"]
    assert table.loc["Total", "share"] == 1.0
    assert (table["lo"] <= table["mean"] + 1e-12).all() and (table["mean"] <= table["hi"] + 1e-12).all()


def test_wrong_input_is_refused():
    data = observations()
    with pytest.raises(KeyError, match="height"):
        split_effect(additive, data, "treated", {"Height": "height"})
    with pytest.raises(ValueError, match="both levels"):
        split_effect(additive, data, "treated", MEDIATORS, levels=(0, 2))
    with pytest.raises(ValueError, match="within"):
        split_effect(additive, data, "treated", MEDIATORS, within="all")
    with pytest.raises(ValueError, match="rename"):
        split_effect(additive, data, "treated", {DIRECT: "speed"})


def test_bambi_model_with_simulated_groups():
    data = observations(120)
    rng = np.random.default_rng(1)
    data["heading"] = rng.vonmises(0.0, np.exp(0.5 + 0.6 * data["speed"].clip(-2, 2)))
    data["animal"] = np.repeat(list("abcdef"), 20)
    model = bmb.Model(bmb.Formula("heading ~ 1", "kappa ~ treated + speed + distance + (1 | animal)"),
                      data, family="vonmises", link={"mu": "identity", "kappa": "log"})
    idata = model.fit(draws=100, tune=200, chains=2, cores=1, random_seed=1, progressbar=False)
    groups = SimulatedGroups(model, idata, 10, n_draws=50)
    split = split_effect(groups.alignment, data, "treated", MEDIATORS, n_pairs=100)
    assert split.total.shape == (50,)
    assert_allclose(sum(split.contributions.values()), split.total)
    table = split.table().set_index("factor")
    assert table.loc["Speed", "lo"] > 0          # the data were simulated with this effect alone


def test_response_with_chains():
    data = observations()
    slopes = np.random.default_rng(1).normal(1, 0.1, (2, 5, 1))

    def response(table):
        return slopes * additive(table)[0]

    split = split_effect(response, data, "treated", MEDIATORS)
    flat = split_effect(lambda table: response(table).reshape(10, -1), data, "treated", MEDIATORS)
    for moved, draws in split.responses.items():
        assert_allclose(draws, flat.responses[moved])
    with pytest.raises(ValueError, match="returned shape"):
        split_effect(lambda table: response(table)[..., :-1], data, "treated", MEDIATORS)
    with pytest.raises(ValueError, match="n_match"):
        split_effect(additive, data, "treated", MEDIATORS, within="conditional", n_match=10 ** 6)
