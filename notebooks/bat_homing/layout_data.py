"""Load verified bat tracks and posterior summaries for the revised layout."""

import numpy as np
import pandas as pd

from . import figure_core as core
from .numerics import mixture_draws, step_parameter
from unwrap import datasets
from unwrap.intervals import linear_hdi
from unwrap.vonmises import sector_probability, vonmises_pdf
from unwrap.link.numpy import softplus


PANEL_C_HDI_PROB = 0.90
PANEL_C_CLOSE_HALF_WIDTH_DEG = 30
PANEL_C_GOAL_HALF_WIDTH_DEG = 90


def read_context(data_root):
    from . import plots, posthoc

    ctx = core.build_context(data_root)
    lake_path = datasets.bat_homing_lake_outline_path(data_root=data_root)
    return ctx, posthoc, plots, lake_path


def population_parameters(posterior, levels):
    """Return the pinned draws of the vMU's von Mises component with individual offsets set to zero."""
    if levels != [1, 2, 3, 4]:
        raise ValueError(f"Unexpected treatment order for the bat fit: {levels}")

    draws = mixture_draws(posterior, len(levels))
    mu, kappa = draws.mu, softplus(draws.eta_kappa)
    return mu, kappa


# Panel c shows the von Mises component only. The uniform component
# and the mixture weight are left out, so each density integrates to one over
# the circle and each sector probability is conditional on the directed state.
def goal_window_probability(mu, kappa, half_width_degrees):
    """Integrate the von Mises component over the goal sector in each draw."""
    return sector_probability(mu, kappa, np.deg2rad(half_width_degrees))


def directed_density_draws(bearings, mu, kappa):
    """Evaluate the directed von Mises PDF for each joint posterior draw."""
    return vonmises_pdf(bearings, mu[:, None], kappa[:, None])


def density_profile(density):
    lo, hi = linear_hdi(density, PANEL_C_HDI_PROB, axis=0)
    return {"mean": density.mean(axis=0), "lo": lo, "hi": hi}


def individual_predictions(posterior, observed, posthoc, bearings):
    """Return each bat's sector probability and ranked example PDFs for each treatment."""
    tags, first, inverse = np.unique(observed["tag"], return_index=True, return_inverse=True)
    treatments = observed["treatment"].to_numpy()
    if not np.array_equal(treatments, treatments[first][inverse]):
        raise ValueError("A modeled bat has more than one treatment")

    # The fitted parameters are constant within an individual. Subset before stacking
    # so only one column per bat is read, including for lazily restored observations.
    mu = posthoc.stack_draws(step_parameter(posterior, "mu").isel(step=first))
    kappa = posthoc.stack_draws(step_parameter(posterior, "kappa").isel(step=first))
    probabilities = goal_window_probability(mu, kappa, PANEL_C_GOAL_HALF_WIDTH_DEG)
    if not np.isfinite(probabilities).all():
        raise ValueError("Non-finite posterior goal-sector probability for a fitted bat")
    rows = []
    for tag, level, draws in zip(tags, treatments[first], probabilities.T, strict=True):
        lo, hi = linear_hdi(draws, PANEL_C_HDI_PROB)
        rows.append({"tag": str(tag), "treatment": int(level), "mean": float(draws.mean()),
                     "lo": float(lo), "hi": float(hi)})
    # Use the dot plot's ordering. With an even count, use the lower of the
    # two middle ranks so every curve belongs to one actual fitted bat.
    profiles = {}
    for level in np.unique(treatments):
        group = sorted((i for i, row in enumerate(rows) if row["treatment"] == level),
                       key=lambda i: (rows[i]["mean"], rows[i]["tag"]))
        profiles[int(level)] = {}
        for i in dict.fromkeys((group[0], group[(len(group) - 1) // 2], group[-1])):
            density = directed_density_draws(bearings, mu[:, i], kappa[:, i])
            profiles[int(level)][rows[i]["tag"]] = density_profile(density)
    return {"goal_window_by_bat": rows, "individual_density_profiles": profiles}


def mixture_predictions(posterior, levels, counts, posthoc):
    """Summarize the pinned population-level densities of the von Mises component."""
    mu, kappa = population_parameters(posterior, levels)

    def summary(draws):
        return (float(np.mean(draws)), *linear_hdi(draws, PANEL_C_HDI_PROB))

    bearings = np.deg2rad(np.arange(-180, 181))
    goal_index = bearings.size // 2
    density_at_goal = np.empty(kappa.shape)
    density_profiles = {}
    for i, level in enumerate(levels):
        density = directed_density_draws(bearings, mu[:, i], kappa[:, i])
        density_at_goal[:, i] = density[:, goal_index]
        density_profiles[level] = density_profile(density)

    window_summaries = {}
    treatment_counts = [counts[level] for level in levels[1:]]
    for half_width in (PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG):
        mass = goal_window_probability(mu, kappa, half_width)
        by_treatment = mass - mass[:, :1]
        pooled = np.average(by_treatment[:, 1:], axis=1, weights=treatment_counts)
        window_summaries[half_width] = {
            "goal_window_groups": {
                level: summary(draws) for level, draws in zip(levels, mass.T, strict=True)
            },
            "goal_window_contrasts": {
                level: summary(draws) for level, draws in zip(levels[1:], by_treatment[:, 1:].T, strict=True)
            },
            "pooled_goal_window_contrast": summary(pooled),
        }
    return {
        "density_bearings": bearings,
        "density_profiles": density_profiles,
        "density_at_zero_by_treatment": {
            level: summary(draws) for level, draws in zip(levels, density_at_goal.T, strict=True)
        },
        "full_contrasts": {
            level: summary(density_at_goal[:, i] - density_at_goal[:, 0])
            for i, level in enumerate(levels[1:], 1)
        },
        "goal_window_half_width_degrees": PANEL_C_GOAL_HALF_WIDTH_DEG,
        **window_summaries[PANEL_C_GOAL_HALF_WIDTH_DEG],
        "goal_window_summaries_by_half_width_degrees": window_summaries,
    }


def pooled_model_predictions(posterior, bearings):
    """The population densities and goalward contrasts of the mixture in which the
    three treatments with covered eyes share one effect (``bats_vmu_h2_pooled``).

    ``density_profiles`` has the ``"control"`` and ``"covered"`` densities at
    ``bearings``, in radians. ``goal_window_contrasts`` has the goalward probability
    with covered eyes minus that model's own control, ``(mean, lower, upper)`` for each
    half width in degrees. Both are computed like those of :func:`mixture_predictions`."""
    draws = mixture_draws(posterior, 2)
    kappa = softplus(draws.eta_kappa)
    contrasts = {}
    for half_width in (PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG):
        control, covered = goal_window_probability(draws.mu, kappa, half_width).T
        difference = covered - control
        contrasts[half_width] = (float(difference.mean()), *linear_hdi(difference, PANEL_C_HDI_PROB))
    return {"goal_window_contrasts": contrasts,
            "density_profiles": {
                name: density_profile(directed_density_draws(bearings, draws.mu[:, i], kappa[:, i]))
                for i, name in enumerate(("control", "covered"))}}


def assemble_layout_data(ctx, posthoc, plots, lake_path):
    """Build the composite's panel data from the restored notebook context."""
    import geopandas as gpd
    from pyproj import Transformer

    observed = ctx["df_track"]
    tracks = ctx["track_w_treat"]
    if not (observed.index.is_unique and tracks.index.is_unique and observed.index.isin(tracks.index).all()):
        raise ValueError("Modeling rows do not have unique source track identifiers")
    coordinates = ["x_m", "y_m"]
    source_rows = tracks.loc[observed.index]
    if (not np.array_equal(observed["tag"].to_numpy(), source_rows["tag"].to_numpy()) or
            not np.array_equal(observed[coordinates].to_numpy(), source_rows[coordinates].to_numpy())):
        raise ValueError("Modeling rows disagree with source track tags or coordinates")

    levels = [int(code) for code in ctx["treatment_order"]]
    counts = {int(code): int(count) for code, count in
              observed.groupby("treatment", observed=True)["tag"].nunique().items()}
    if counts != {1: 29, 2: 14, 3: 15, 4: 9}:
        raise ValueError(f"Unexpected modeled bat counts: {counts}")

    model_keys = {"von Mises": "vm", "von Mises-Uniform": "vmu"}
    scores = {model_keys[row.model]: {"elpd": float(row.elpd), "se": float(row.se_elpd)}
              for row in ctx["res_total"].itertuples()}
    lake = gpd.read_file(lake_path).to_crs(core.METRIC_EPSG).union_all()
    transform = Transformer.from_crs(4326, core.METRIC_EPSG, always_xy=True)
    sites = [transform.transform(lon, lat) for lat, lon in plots.TRANS_POINTS]
    roost = transform.transform(core.ROOST_LON, core.ROOST_LAT)
    posterior = ctx["idata_vmu"].posterior
    population = mixture_predictions(posterior, levels, counts, posthoc)
    return {
        "tracks": tracks[["tag", "treatment", "dest", *coordinates, "gap_before",
                          "step_bearing_deg", "bearing_to_dest_deg"]],
        "evidence": observed["evi_post_mean"],
        "levels": levels,
        "lake": lake,
        "sites": sites,
        "roost": roost,
        "counts": counts,
        "scores": scores,
        **population,
        **individual_predictions(posterior, observed, posthoc, population["density_bearings"]),
    }


def flight_log_ratios(data_root):
    """:func:`bat_homing.directedness.flight_evidence` for the pinned mixture fit
    and data in ``data_root``."""
    from . import posthoc

    tracks, observed, _ = core.model_table(data_root)
    idata = core.load_snapshot(data_root, core.FIELD_FITS["harmonic"]["vmu"],
                               core.VMU_SNAPSHOT_META, core.fit_data(observed))
    # One direction and concentration per bat, in the order of the fit.
    tags, first = np.unique(observed["tag"].to_numpy(), return_index=True)
    treatments = pd.Categorical(observed["treatment"]).codes[first]
    idata = posthoc.restore_per_obs_deterministics(idata, np.arange(len(tags)), treatments)
    mu, kappa = (posthoc.stack_draws(step_parameter(idata.posterior, name)) for name in ("mu", "kappa"))
    yield from posthoc.evidence_by_flight(tracks, observed, tags, mu, kappa)
