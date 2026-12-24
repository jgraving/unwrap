"""Settings and summaries shared by the post-hoc code."""
import numpy as np

N_POINTS = 360        # population density / KDE evaluation grid
EPS = 1e-12
Z = 1.96
PERP_COMBINE = "avg"  # combine p(+/-pi/2) by averaging (log scale)
HDI_PROB = 0.90       # interval level for every summary in the figures
P_UNIFORM = 1.0 / (2.0 * np.pi)


def _combine_perp(logp_L, logp_R):
    """Combine the perpendicular-direction log densities.

    ``PERP_COMBINE = "avg"``: log(0.5 p(pi/2) + 0.5 p(-pi/2)) on the log
    scale (``"sum"`` would keep the unnormalized total mass)."""
    if PERP_COMBINE == "sum":
        return np.logaddexp(logp_L, logp_R)
    elif PERP_COMBINE == "avg":
        return np.logaddexp(logp_L, logp_R) - np.log(2.0)
    else:
        raise ValueError("PERP_COMBINE must be 'avg' or 'sum'")
