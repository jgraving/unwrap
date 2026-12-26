"""``beetle_light_pollution.posthoc.ppc_summary``, the table that
``beetle_light_pollution.plots.draw_ppc_panels`` draws."""
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from beetle_light_pollution.plots import draw_ppc_individual_panel  # noqa: E402
from beetle_light_pollution.posthoc import ppc_summary  # noqa: E402


def test_one_row_per_beetle_condition_and_source():
    rng = np.random.default_rng(0)

    def around(center, size=400):
        return center + rng.normal(0, 0.1, size)

    beetles, nothing = ["1", "2"], np.array([])
    ppc = {"indivs": beetles, "bootG": {}}
    for condition in ("off", "on"):
        ppc["bootG"] |= {f"mu_{condition}": np.append(around(np.pi), np.nan),
                         f"R_{condition}": np.append(around(0.5), np.nan)}
        ppc |= {f"mu_pop_{condition}_draw": around(0), f"R_group_{condition}_draw": around(0.5),
                f"boot_mu_{condition}": {b: around(0) for b in beetles},
                f"boot_R_{condition}": {b: around(0.5) for b in beetles},
                f"mu_{condition}_draw": around(0, (400, 2)), f"R_{condition}_draw": around(0.5, (400, 2))}
    ppc["boot_mu_off"]["2"] = ppc["boot_R_off"]["2"] = nothing
    table = ppc_summary(ppc).set_index(["beetle", "condition", "source"])
    assert len(table) == 2 * 3 * 2 - 1 and ("2", "off", "bootstrap") not in table.index
    group = table.loc[("", "off", "bootstrap")]
    np.testing.assert_allclose([abs(group["mu_mean"]), group["R_mean"]], [np.pi, 0.5], atol=0.03)
    assert group["mu_low"] > 0 > group["mu_high"]        # the interval crosses 180 degrees
    fig, ax = plt.subplots()
    draw_ppc_individual_panel(ax, table.reset_index(), "mu", "off", beetles)
    assert len(ax.get_yticks()) == 2 and ax.lines
    plt.close(fig)
