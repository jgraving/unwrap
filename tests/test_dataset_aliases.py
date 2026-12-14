"""The former loader names stay as aliases that warn (removed after 1.0)."""

import pytest

from unwrap import datasets

# old name -> current name
ALIASES = {
    "load_directional": "load_locust_decision",
    "load_density_order": "load_locust_marching",
    "load_locust_alignment": "load_locust_marching",
    "load_beetle_security_light": "load_beetle_light_pollution",
    "load_zebra_bearings": "load_zebra_group_escape",
    "load_zebra_bearings_raw": "load_zebra_group_escape_raw",
    "load_zebra_postures": "load_zebra_group_escape_postures",
    "load_zebra_mosaic": "load_zebra_group_escape_mosaic",
    "load_bats_tracks": "load_bat_homing_tracks",
    "load_bats_info": "load_bat_homing_info",
    "load_bats_lake_outline": "load_bat_homing_lake_outline",
    "bats_lake_outline_path": "bat_homing_lake_outline_path",
}


@pytest.mark.parametrize("old,new", sorted(ALIASES.items()))
def test_alias_warns_and_forwards(old, new, tmp_path):
    alias, target = getattr(datasets, old), getattr(datasets, new)
    assert alias.__name__ == old and new in alias.__doc__
    assert alias.__wrapped__ is target
    missing = tmp_path / "no-such-unwrap-data"
    with pytest.raises(Exception) as direct:
        target(missing)
    with pytest.warns(DeprecationWarning, match=f"{old} is deprecated; use {new}"):
        with pytest.raises(type(direct.value)):
            alias(missing)
