"""``beetle_light_pollution.plots.draw_ppc_panels``, the figure of the beetle checks."""
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from beetle_light_pollution.plots import draw_ppc_panels  # noqa: E402


def test_the_checks_are_drawn_for_every_beetle_and_condition():
    values = {"mu_observed": 3.1, "mu_mean": -3.1, "mu_low": 2.9, "mu_high": 3.4,
              "mu_inside": True, "R_observed": 0.5, "R_mean": 0.6, "R_low": 0.4,
              "R_high": 0.8, "R_inside": True}
    between = pd.DataFrame([{"condition": c, **values} for c in ("off", "on")])
    within = pd.DataFrame([{"condition": c, "beetle": b, **values}
                           for c in ("off", "on") for b in ("1", "2", "10")])
    fig = draw_ppc_panels(between, within)
    beetles = [t.get_text() for t in fig.axes[2].get_yticklabels()]
    assert beetles == ["1", "2", "10"] and all(ax.lines for ax in fig.axes)
    plt.close(fig)
