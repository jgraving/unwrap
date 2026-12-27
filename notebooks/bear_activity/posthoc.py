"""Predictions, summaries and checks of the black bear models.

The notebook ``bear_activity.ipynb`` defines and fits the models. This
module predicts the detections over the day from any of them.
"""
import numpy as np
import pandas as pd
from scipy.special import expit, logit

from bear_activity.data import SEASON_NAMES, hour_predictors
from unwrap.intervals import circ_hdi_centered, linear_hdi

SEASONS = ("Spring", "Fall")
#: Hours in a day, and radians per hour.
DAY = 24
RADIANS = 2 * np.pi / DAY


def observed_activity(occasions):
    """Hours with a detection per 1,000 camera-hours, for each season and hour,
    over all sites."""
    table = occasions.groupby(["Season", "Time"], observed=True)[["success", "trials"]].sum()
    table["rate"] = 1000 * table["success"] / table["trials"]
    return table.reset_index()


def site_effects(idata):
    """The effect of each site, draws by sites, and the names of the sites."""
    effects = idata.posterior["1|Site"].stack(sample=("chain", "draw")).transpose("sample", ...)
    return effects.values, [str(site) for site in effects["Site__factor_dim"].values]


def activity_draws(model, idata, occasions, hours=None):
    """Posterior draws of the detections per 1,000 camera-hours over the day.

    Averages over the sites of the study, weighted by their camera-hours, so
    the values can be compared with :func:`observed_activity`. Returns ``hours``
    and ``{season: draws by hours}``.
    """
    hours = np.linspace(0, DAY, 97) if hours is None else np.asarray(hours, float)
    grid = pd.DataFrame({"Time": np.tile(hours, len(SEASONS)),
                         "Season": pd.Categorical(np.repeat(SEASONS, len(hours)),
                                                  categories=SEASONS), "trials": 1})
    grid = grid.assign(**hour_predictors(grid["Time"]))
    p = model.predict(idata, data=grid, kind="response_params", include_group_specific=False,
                      inplace=False).posterior["p"]
    log_odds = logit(np.asarray(p).reshape(-1, len(grid)))   # draws by rows, site effect 0
    effects, sites = site_effects(idata)
    weights = occasions.groupby(["Season", "Site"], observed=True)["trials"].sum()
    draws = {}
    for i, season in enumerate(SEASONS):
        w = weights[season].reindex(sites).to_numpy()
        part = log_odds[:, i * len(hours):(i + 1) * len(hours)]
        total = sum(w_j * expit(part + effects[:, [j]]) for j, w_j in enumerate(w))
        draws[season] = 1000 * total / w.sum()
    return hours, draws


def activity_curves(model, idata, occasions, hours=None, prob=0.90):
    """Mean and HDI of :func:`activity_draws`, one row per season and hour."""
    hours, draws = activity_draws(model, idata, occasions, hours)
    parts = []
    for season, d in draws.items():
        low, high = linear_hdi(d, prob, axis=0)
        parts.append(pd.DataFrame({"Season": season, "Time": hours, "mean": d.mean(axis=0),
                                   "low": low, "high": high}))
    return pd.concat(parts, ignore_index=True)


def season_coefficient(idata, name, season):
    """Draws of a coefficient in one season: the reference season has the main
    effect, and the other one also its interaction with the season."""
    posterior = idata.posterior.to_dataset().stack(sample=("chain", "draw"))
    value = posterior[name].values
    difference = "Season" if name == "Intercept" else f"{name}:Season"
    dim = f"{difference}_dim"
    if season in posterior[dim].values:
        value = value + posterior[difference].sel({dim: season}).values
    return value


def interval_text(mean, low, high, form):
    return f"{form(mean)} [{form(low)}, {form(high)}]"


def clock(hour):
    """``7.75`` as ``07:45``, for any hour, also below 0 or above 24."""
    minutes = int(round((hour % DAY) * 60)) % (DAY * 60)
    return f"{minutes // 60:02d}:{minutes % 60:02d}"


def number_text(draws, prob):
    return interval_text(draws.mean(), *linear_hdi(draws, prob), "{:.2f}".format)


def time_text(hours, prob, period=DAY):
    """Mean and HDI of a time of day, on the circle."""
    angle = 2 * np.pi * np.asarray(hours) / period
    return interval_text(*circ_hdi_centered(angle, prob),
                 lambda a: clock((a * period / (2 * np.pi)) % period))


def estimate_table(idata, prob=0.90):
    """The estimates of a model in words, for each season (mean and HDI)."""
    rows = []
    for season in SEASONS:
        def coefficient(name):
            return season_coefficient(idata, name, season)

        columns = {"Detections per 1,000 hours, average log-odds":
                   number_text(1000 * expit(coefficient("Intercept")), prob)}
        if "hour" in idata.posterior:
            columns["Hour"] = number_text(coefficient("hour"), prob)
            columns["Hour squared"] = number_text(coefficient("hour_squared"), prob)
        for period in (24, 12):
            if f"cos{period}" in idata.posterior:
                a, b = coefficient(f"cos{period}"), coefficient(f"sin{period}")
                columns[f"{period}-hour cycle: amplitude"] = number_text(np.hypot(a, b), prob)
                peak = time_text(np.arctan2(b, a) * period / (2 * np.pi), prob, period)
                columns[f"{period}-hour cycle: time of the peak"] = peak
        rows.append(pd.Series(columns, name=SEASON_NAMES[season]))
    table = pd.DataFrame(rows).T
    table.loc["Differences between sites (SD)"] = number_text(
        idata.posterior["1|Site_sigma"].values.ravel(), prob)
    return table


#: Hours in which :func:`peak_table` looks for the highest value.
PEAK_WINDOWS = {"morning": (3, 13), "evening": (13, 27)}


def peak_table(model, idata, occasions, prob=0.90):
    """Time and height of the morning and the evening peak in each season, and the
    height relative to the lowest value between them (mean and HDI)."""
    hours, draws = activity_draws(model, idata, occasions, np.arange(0, DAY, 0.1))
    rows = []
    for season, d in draws.items():
        inside = {name: (hours - start) % DAY < end - start
                  for name, (start, end) in PEAK_WINDOWS.items()}
        best = {name: np.where(keep, d, -np.inf).argmax(axis=1) for name, keep in inside.items()}
        height = {name: d[np.arange(len(d)), index] for name, index in best.items()}
        between = np.where((hours[None] > hours[best["morning"]][:, None])
                           & (hours[None] < hours[best["evening"]][:, None]), d, np.inf).min(axis=1)
        for name in PEAK_WINDOWS:
            rows.append({"Season": SEASON_NAMES[season], "highest value in the": name,
                         "time": time_text(hours[best[name]], prob),
                         "detections per 1,000 hours": number_text(height[name], prob),
                         "relative to the lowest value between them":
                             number_text(height[name] / between, prob)})
    return pd.DataFrame(rows).set_index(["Season", "highest value in the"])


def simulated_detections(model, idata, occasions, prob=0.90, seed=42):
    """Detections in every season and hour, observed and simulated from the model for
    the same sites and camera-hours (mean and interval of the simulated totals)."""
    p = model.predict(idata, kind="response_params", inplace=False).posterior["p"]
    p = np.asarray(p).reshape(-1, len(occasions))
    rng = np.random.default_rng(seed)
    groups = occasions.groupby(["Season", "Time"], observed=True).indices
    rows = []
    for (season, hour), index in groups.items():
        total = rng.binomial(occasions["trials"].to_numpy()[index], p[:, index]).sum(axis=1)
        low, high = np.quantile(total, [(1 - prob) / 2, (1 + prob) / 2])
        rows.append({"Season": season, "Time": hour, "mean": total.mean(), "low": low,
                     "high": high,
                     "observed": occasions["success"].to_numpy()[index].sum()})
    return pd.DataFrame(rows)
