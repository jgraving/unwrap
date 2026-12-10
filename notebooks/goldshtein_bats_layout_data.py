"""Load verified bat tracks and posterior summaries for the revised layout."""
from functools import partial
from unittest.mock import patch

import numpy as np
from scipy.special import expit
from scipy.stats import vonmises

import goldshtein_bats_figure_core as core
from unwrap import datasets
from unwrap.link.numpy import circular_modulo, softplus


PANEL_C_HDI_PROB = 0.90
PANEL_C_CLOSE_HALF_WIDTH_DEG = 30
PANEL_C_GOAL_HALF_WIDTH_DEG = 90
#: Example bats in panel c are drawn from bats whose posterior mean direction
#: lies within this many degrees of the goal, so each example density reads
#: against the goal axis.
PANEL_C_EXAMPLE_MAX_OFFSET_DEG = 20


def _read_context(data_root):
    # The notebook helpers resolve a lake path at import time. Supply the
    # pinned path to those imports so a figure build does not need a checkout
    # in the default dataset cache.
    configured_lake_path = partial(datasets.bats_lake_outline_path, data_root=data_root)
    with patch.object(datasets, "bats_lake_outline_path", configured_lake_path):
        import goldshtein_bats_posthoc as posthoc
        import goldshtein_bats_preprocess as preprocess
        import goldshtein_bats_plots as plots

    lake_path = configured_lake_path()
    with (patch.object(core, "_import_notebook_modules",
                       return_value=(preprocess, posthoc, plots)),
          patch.object(plots, "LAKE_GEOJSON", str(lake_path))):
        ctx = core.build_context(data_root)
    return ctx, posthoc, plots, lake_path


def _population_parameters(posterior, levels, posthoc):
    """Return the pinned vMU draws with individual offsets set to zero."""
    if levels != [1, 2, 3, 4]:
        raise ValueError(f"Unexpected treatment order for the bat fit: {levels}")

    def population_draws(intercept, effect):
        base = posthoc._stack_samples_first(posterior[intercept])
        offsets = posthoc._stack_samples_first(posterior[effect])
        if base.shape != (8000,) or offsets.shape != (8000, len(levels) - 1):
            raise ValueError(f"Unexpected shape for {intercept} or {effect} in the pinned fit")
        return base[:, None] + np.column_stack([np.zeros(base.size), offsets])

    mu = circular_modulo(population_draws("mu0", "mu_treat"))
    kappa = softplus(population_draws("eta_kappa0", "kappa_treat"))
    weight = expit(population_draws("logit_p0", "beta_treat"))
    return mu, kappa, weight


def _goal_window_probability(mu, kappa, weight, half_width_degrees):
    """Integrate both fitted mixture components over the goal sector in each draw."""
    tolerance = np.deg2rad(half_width_degrees)
    directed_mass = (vonmises.cdf(tolerance, kappa, loc=mu)
                     - vonmises.cdf(-tolerance, kappa, loc=mu))
    return np.clip(weight * directed_mass + (1 - weight) * tolerance / np.pi, 0, 1)


def _mixture_density_draws(bearings, mu, kappa, weight, posthoc):
    """Evaluate the full circular PDF for each joint posterior draw."""
    directed = posthoc.vonmises_pdf_scalar(bearings, mu[:, None], kappa[:, None])
    return weight[:, None] * directed + (1 - weight[:, None]) * (1 / (2 * np.pi))


def _density_profile(density, posthoc):
    lo, hi = posthoc.hdi_along_samples(density, prob=PANEL_C_HDI_PROB)
    return {"mean": density.mean(axis=0), "lo": lo, "hi": hi}


def _individual_predictions(posterior, observed, posthoc, bearings):
    """Return each bat's sector probability and ranked example PDFs for each treatment."""
    tags, first, inverse = np.unique(observed["tag"], return_index=True, return_inverse=True)
    treatments = observed["treatment"].to_numpy()
    if not np.array_equal(treatments, treatments[first][inverse]):
        raise ValueError("A modeled bat has more than one treatment")

    # The fitted parameters are constant within a bat. Subset before stacking
    # so only one column per bat is read, including for lazily restored observations.
    mu = posthoc._stack_samples_first(posterior["mu"].isel(mu_dim_0=first))
    kappa = posthoc._stack_samples_first(posterior["kappa"].isel(kappa_dim_0=first))
    weight = posthoc._stack_samples_first(posterior["p_goal"].isel(p_goal_dim_0=first, p_goal_dim_1=0))
    probabilities = _goal_window_probability(mu, kappa, weight, PANEL_C_GOAL_HALF_WIDTH_DEG)
    if not np.isfinite(probabilities).all():
        raise ValueError("Non-finite posterior goal-sector probability for a fitted bat")
    rows = []
    for tag, level, draws in zip(tags, treatments[first], probabilities.T, strict=True):
        lo, hi = posthoc.hdi_1d(draws, prob=PANEL_C_HDI_PROB)
        rows.append({"tag": str(tag), "treatment": int(level), "mean": float(draws.mean()),
                     "lo": float(lo), "hi": float(hi)})
    offsets = np.degrees(np.abs(np.angle(np.exp(1j * mu).mean(axis=0))))
    for row, offset in zip(rows, offsets, strict=True):
        row["mean_direction_offset_deg"] = float(offset)
    # Use the dot plot's ordering. Target the lowest, middle (lower of the two
    # middle ranks for an even count) and highest ranks, and take the bat
    # nearest each target rank whose mean direction is within
    # PANEL_C_EXAMPLE_MAX_OFFSET_DEG of the goal (ties go to the rank nearer
    # the middle; the lowest and highest are chosen first and the middle is a
    # different bat), so every curve belongs to one actual fitted bat.
    profiles = {}
    for level in np.unique(treatments):
        group = sorted((i for i, row in enumerate(rows) if row["treatment"] == level),
                       key=lambda i: (rows[i]["mean"], rows[i]["tag"]))
        eligible = [r for r, i in enumerate(group) if offsets[i] <= PANEL_C_EXAMPLE_MAX_OFFSET_DEG]
        eligible = eligible or list(range(len(group)))
        middle = (len(group) - 1) / 2
        chosen = {}
        for target in (0, len(group) - 1, (len(group) - 1) // 2):
            free = ([r for r in eligible if r not in chosen.values()]
                    or [r for r in range(len(group)) if r not in chosen.values()]
                    or eligible)
            chosen[target] = min(free, key=lambda r: (abs(r - target), abs(r - middle)))
        picks = [group[chosen[target]] for target in sorted(chosen)]
        profiles[int(level)] = {}
        for i in dict.fromkeys(picks):
            density = _mixture_density_draws(bearings, mu[:, i], kappa[:, i], weight[:, i], posthoc)
            profiles[int(level)][rows[i]["tag"]] = _density_profile(density, posthoc)
    return {"goal_window_by_bat": rows, "individual_density_profiles": profiles}


def _mixture_predictions(posterior, levels, counts, posthoc):
    """Summarize the pinned population-level vMU predictive densities."""
    mu, kappa, weight = _population_parameters(posterior, levels, posthoc)

    def summary(draws):
        return (float(np.mean(draws)), *map(float, posthoc.hdi_1d(draws, prob=PANEL_C_HDI_PROB)))

    bearings = np.deg2rad(np.arange(-180, 181))
    goal_index = bearings.size // 2
    density_at_goal = np.empty_like(weight)
    density_profiles = {}
    for i, level in enumerate(levels):
        density = _mixture_density_draws(bearings, mu[:, i], kappa[:, i], weight[:, i], posthoc)
        density_at_goal[:, i] = density[:, goal_index]
        density_profiles[level] = _density_profile(density, posthoc)

    window_summaries = {}
    treatment_counts = [counts[level] for level in levels[1:]]
    for half_width in (PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG):
        mass = _goal_window_probability(mu, kappa, weight, half_width)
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


def load_layout_data(data_root):
    """Validate the input pins and assemble the map, model, and heading panels."""
    root = core.prepare_inputs(data_root)
    return assemble_layout_data(*_read_context(root))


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
    population = _mixture_predictions(posterior, levels, counts, posthoc)
    return {
        "tracks": tracks[["tag", "treatment", "dest", *coordinates, "gap_before",
                          "step_bearing_deg", "bearing_to_dest_deg"]],
        "evidence": observed["evi_post_mean"],
        "levels": levels,
        "curves": ctx["out_steps_k"],
        "lake": lake,
        "sites": sites,
        "roost": roost,
        "counts": counts,
        "scores": scores,
        **population,
        **_individual_predictions(posterior, observed, posthoc, population["density_bearings"]),
    }
