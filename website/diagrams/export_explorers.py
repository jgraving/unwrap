"""Write the data of the interactive example studies (docs/javascripts/lab/studies.js).

Reads the saved posterior of each study from a copy of jgraving/unwrap-fits
and its data through the loaders of the study, and writes one small JSON file
per study to ``docs/assets/explorers/``. No model is fitted. Every mean and
interval is calculated from all posterior draws, with the functions that the
example pages use. Run it again after a study is refitted::

    python website/diagrams/export_explorers.py --fits ../unwrap-fits [STUDY ...]

It needs the ``notebook`` extra. ``tests/test_docs_studies.py`` checks the
files against the numbers on the example pages.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import arviz as az
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "notebooks"))

from unwrap.circular import resultant_length  # noqa: E402
from unwrap.intervals import circ_hdi_centered, linear_hdi  # noqa: E402

OUT = ROOT / "docs" / "assets" / "explorers"
PROB = 0.90
TAU = 2 * np.pi

#: The saved fit of each study, and its SHA-256.
FITS = {
    "beetles_light_fit": "f3efe31f9af4bf16b76e3a85df815736ff89166a4bb59f4776d7f7638397bd1d",
    "bats_vmu_h2": "da09b33f21ef2e5285a6f1d54827507d4ab8f2482788775c45c76a792c884999",
    "locust_density_own_direction_t_densityxt_order_integrated":
        "fa0ae0c5e5d1455db91d96f77d5fa4294044edf16fd40addd9fa40b77a09339c",
    "periodic_black_bear_hour_fit":
        "22e238ead0bb3fce34b10042e694bb83818829a4e1e205efb84d2744d496baa3",
    "periodic_black_bear_one_cycle_fit":
        "9e2a7146e3991e23b034da4c636a99a591116c0a8ff1dcc9aec720a27efc3708",
    "periodic_black_bear_fit":
        "2ef11d6e49d419657e69b45834d967c662eac09581ab0b59beee666b2c594aca",
}


def load_fit(root, name):
    path = Path(root) / "fit_cache" / f"{name}.nc"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != FITS[name]:
        raise ValueError(f"{path.name} has SHA-256 {digest}, expected {FITS[name]}")
    return az.from_netcdf(path)


def softplus(x):
    return np.logaddexp(0, x)


def numbers(values, decimals):
    """A list of rounded numbers, with whole numbers written without a point."""
    out = np.round(np.asarray(values, float), decimals) + 0.0
    return [int(v) if v == int(v) else float(v) for v in out.ravel()]


def linear(draws, decimals=3):
    """``[mean, low, high]`` of draws of a quantity on a line."""
    draws = np.asarray(draws).ravel()
    return numbers([draws.mean(), *linear_hdi(draws, PROB)], decimals)


def direction(draws):
    """``[mean, low, high]`` in degrees of draws of an angle."""
    return numbers(np.degrees(circ_hdi_centered(np.asarray(draws).ravel(), PROB)), 2)


def curve(draws, decimals=3):
    """Mean and interval of a density, for draws by angles."""
    low, high = linear_hdi(draws, PROB, axis=0)
    return {"mean": numbers(draws.mean(axis=0), decimals), "low": numbers(low, decimals),
            "high": numbers(high, decimals)}


def ring(n):
    """``n`` even angles from -180 degrees on."""
    return -np.pi + TAU * np.arange(n) / n


def vonmises(theta, mu, kappa):
    """Density for draws of ``mu`` and ``kappa`` (rows) at ``theta`` (columns)."""
    from unwrap.vonmises import vonmises_pdf

    return vonmises_pdf(theta[None, :], np.asarray(mu)[:, None], np.asarray(kappa)[:, None])


def beetles(fits):
    """Ten beetles, each with its own direction, with the light off and on."""
    from beetle_light_pollution import data, posthoc
    from unwrap.vonmises import resultant_length_from_concentration, vonmises_pdf

    post = load_fit(fits, "beetles_light_fit").posterior
    df = data.load_model_table()
    theta = ring(180)
    names = [str(v) for v in post["kappa_1|Individual"][post["kappa_1|Individual"].dims[-1]].values]

    def flat(name):
        values = posthoc.individual_values(post, name)
        return values.reshape(-1, values.shape[-1])

    def one(name):
        return posthoc.population_draws(post, name).ravel()

    mu = [d.reshape(-1, len(names)) for d in posthoc.individual_directions(post)]
    a0, a1 = one("kappa_Intercept"), one("kappa_Light")
    base = a0[:, None] + flat("kappa_1|Individual")
    kappa = [softplus(base), softplus(base + a1[:, None] + flat("kappa_Light|Individual"))]
    individuals = []
    for i, name in enumerate(names):
        entry = {"name": name, "rotation": direction(mu[1][:, i] - mu[0][:, i])}
        for c, light in enumerate(("off", "on")):
            seen = df.loc[(df["Light"] == c) & (df["Individual"].astype(str) == name),
                          "HeadingRadians"].to_numpy()
            entry[light] = {
                "headings": numbers(np.degrees(seen), 0),
                "direction": direction(mu[c][:, i]),
                "concentration": linear(kappa[c][:, i]),
                "length": linear(resultant_length_from_concentration(kappa[c][:, i])),
                "density": curve(vonmises(theta, mu[c][:, i], kappa[c][:, i])),
            }
        individuals.append(entry)
    typical = [softplus(a0), softplus(a0 + a1)]
    between = one(posthoc.KAPPA_ON)
    centre = posthoc.population_directions(post)[1].ravel()
    new = posthoc.new_individual_density(post, theta)
    agree = curve(vonmises_pdf(theta[None, :], centre[:, None], between[:, None]))
    flat_ring = {k: numbers(np.full(len(theta), 1 / TAU), 3) for k in ("mean", "low", "high")}
    return {
        "floodlight": 202.5,
        "individuals": individuals,
        "population": {
            light: {"direction": direction(centre) if c else None,
                    "within": linear(resultant_length_from_concentration(typical[c])),
                    "between": linear(resultant_length_from_concentration(between)) if c else [0, 0, 0],
                    "concentration": linear(typical[c]),
                    "directions": agree if c else flat_ring,
                    "density": curve(new[c])}
            for c, light in enumerate(("off", "on"))},
    }


def outline(points, tolerance):
    """The points of a closed outline that are needed to keep its shape."""
    from shapely.geometry import Polygon

    return np.asarray(Polygon(points).simplify(tolerance).exterior.coords)


def steps_between(points):
    """Positions in meters as the first one and the change to each next one."""
    whole = np.round(points).astype(int)
    return np.diff(whole, axis=0, prepend=np.zeros((1, 2), int)).ravel().tolist()


def bats(fits):
    """Every flight, with the directedness of each step and the onset."""
    import geopandas as gpd
    import pandas as pd
    from bat_homing import data, posthoc
    from scipy.special import expit
    from unwrap.datasets import (bat_homing_lake_outline_path, load_bat_homing_info,
                                 load_bat_homing_tracks)
    from unwrap.mixture import directed_log_ratio, directed_probability

    post = load_fit(fits, "bats_vmu_h2").posterior.to_dataset().stack(sample=("chain", "draw"))
    info = load_bat_homing_info()
    names = ["Control", "Eye cover", "+ Magnet", "+ Anosmia"]
    info["treatmentName"] = info["treatment"].map(dict(enumerate(names, start=1)))
    roost = (33.112373, 35.584135)
    tracks = data.add_dist_and_angle_to_destination(
        data.merge_tag_metadata(data.homing_steps(load_bat_homing_tracks()), info),
        LAKE_GEOJSON=bat_homing_lake_outline_path(), METRIC_EPSG=32636,
        ROOST_LAT=roost[0], ROOST_LON=roost[1],
        lake_field="harmonic", lake_grid_res_m=20.0, lake_domain_margin_m=None)
    table = data.build_modeling_table(tracks)
    home = gpd.GeoSeries.from_xy([roost[1]], [roost[0]], crs=4326).to_crs(32636).iloc[0]
    lake = gpd.read_file(bat_homing_lake_outline_path()).to_crs(32636).union_all()
    lake = max(getattr(lake, "geoms", [lake]), key=lambda g: g.area)

    def draws(name):
        return np.asarray(post[name].transpose("sample", ...).values)

    tags = np.unique(table["tag"].astype(str))
    code = table.drop_duplicates("tag").assign(tag=lambda d: d["tag"].astype(str)).set_index("tag")
    treatment = code.loc[tags, "treatment"].astype(int).to_numpy() - 1

    def effect(name):
        """Draws by treatment. The control is the reference, with no effect."""
        value = draws(name)
        value = value.reshape(len(value), -1)
        return np.column_stack([np.zeros(len(value)), value]) if value.shape[1] == 3 else value

    mu0, k0, w0 = draws("mu0").ravel(), draws("eta_kappa0").ravel(), draws("logit_p0").ravel()
    mu_t, k_t, w_t = effect("mu_treat"), effect("kappa_treat"), effect("beta_treat")
    mu = mu0[:, None] + mu_t[:, treatment] + draws("mu_tag")
    kappa = softplus(k0[:, None] + k_t[:, treatment]
                     + draws("sigma_kappa_tag").reshape(-1, 1) * draws("eta_kappa_tag"))
    weight = expit(w0[:, None] + w_t[:, treatment]
                   + draws("sigma_p_tag").reshape(-1, 1) * draws("logit_p_tag"))
    theta, thin = ring(120), np.linspace(0, len(mu0) - 1, 2000).round().astype(int)
    observed = table.assign(tag=table["tag"].astype(str)).sort_values(["tag", "time"])
    flights = tracks.assign(tag=tracks["tag"].astype(str)).sort_values(["tag", "time"])
    individuals = []
    for i, tag in enumerate(tags):
        flight = flights[flights["tag"] == tag]
        y = np.radians(flight["flightAngDiffDest_deg"].to_numpy())
        usable = np.isfinite(y)
        seen = observed.loc[observed["tag"] == tag, "HeadingRadians"].to_numpy()
        assert usable.sum() == len(seen), tag
        m, k, w = mu[thin, i], kappa[thin, i], weight[thin, i]
        ratio = np.zeros((len(flight), len(thin)))
        ratio[usable] = directed_log_ratio(y[usable][:, None], m, k)
        gap = flight["gap_before"].to_numpy() == 1
        onset = posthoc.onset_probability(ratio, usable)
        # Mean, low and high end of the interval of each step, in percent.
        directed = np.full((3, len(flight)), np.nan)
        probability = directed_probability(y[usable][:, None], m, k)
        directed[0, usable] = probability.mean(axis=1)
        directed[1:, usable] = linear_hdi(probability.T, PROB, axis=0)
        directed = [[None if not np.isfinite(v) else int(round(100 * v)) for v in row]
                    for row in directed]
        density = w[:, None] * vonmises(theta, m, k) + (1 - w[:, None]) / TAU
        likely = np.flatnonzero(onset[:-1] >= 0.0005)
        xy = flight[["x_m", "y_m"]].to_numpy() - [home.x, home.y]
        individuals.append({
            "name": tag, "treatment": int(treatment[i]),
            "goal": "roost" if code.loc[tag, "dest"] == "Home" else "lake",
            "steps": int(usable.sum()),
            "direction": direction(mu[:, i]), "concentration": linear(kappa[:, i]),
            "weight": linear(weight[:, i]),
            "density": curve(density),
            "track": steps_between(xy),
            "gaps": np.flatnonzero(gap).tolist(),
            "heading": [None if not np.isfinite(v) else int(round(np.degrees(v))) for v in y],
            "directed": directed[0], "directedLow": directed[1], "directedHigh": directed[2],
            "evidence": curve(np.cumsum(ratio, axis=0).T, 1),
            "onset": [[int(j), round(float(onset[j]), 3)] for j in likely],
            "never": round(float(onset[-1]), 3),
        })
    def typical_density(t):
        """Posterior mean density of the headings of a typical bat of treatment ``t``."""
        m, k = (mu0 + mu_t[:, t])[thin], softplus(k0 + k_t[:, t])[thin]
        w = expit(w0 + w_t[:, t])[thin, None]
        return numbers((w * vonmises(theta, m, k) + (1 - w) / TAU).mean(axis=0), 3)

    typical = [{"name": name, "density": typical_density(t), "direction": direction(mu0 + mu_t[:, t]),
                "concentration": linear(softplus(k0 + k_t[:, t])),
                "weight": linear(expit(w0 + w_t[:, t]))} for t, name in enumerate(names)]
    assert pd.Series(treatment).value_counts().sort_index().tolist() == [29, 14, 15, 9]
    return {"stepLength": data.STEP_LENGTH_M, "treatments": typical, "individuals": individuals,
            "lake": steps_between(outline(np.asarray(lake.exterior.coords) - [home.x, home.y], 25))}


def locusts(fits):
    """Draws of the population-level parameters, and each locust's mean direction."""
    import gzip

    import pandas as pd
    from locust_marching import data
    from locust_marching.models import TERMS

    name = "locust_density_own_direction_t_densityxt_order_integrated"
    post = load_fit(fits, name).posterior.to_dataset().stack(sample=("chain", "draw"))
    n = post.sizes["sample"]
    keep = np.linspace(0, n - 1, 1000).round().astype(int)
    rows = json.loads(gzip.decompress((Path(fits) / "fit_cache" / f"{name}.rows.json.gz").read_bytes()))
    table = {}
    for column in rows["columns"]:
        table[column["name"]] = column.get("values", column.get("codes"))
    df = pd.DataFrame(table)
    product = df["t_density"] * df["t_order"]
    centres = {"t_density": df["t_density"].mean(), "t_order": df["t_order"].mean(),
               "t_density:t_order": product.mean()}
    order = ["t_density", "t_order", "t_density:t_order"]
    assert set(order) <= set(TERMS)
    parameters = [np.asarray(post["mu"])]
    for prefix in ("kappa", "kmu"):
        parameters.append(np.asarray(post[f"{prefix}_intercept"]))
        slope = post[f"{prefix}_slope"].transpose("term", "sample")
        parameters += [np.asarray(slope.sel(term=t)) for t in order]
    parameters.append(np.asarray(post["sigma"]))
    means = data.mean_direction_table(df)
    group = df.groupby("animal_id")["y"]
    length = group.apply(lambda y: float(resultant_length(y.to_numpy())))
    count = group.size()
    return {
        "parameters": ["mu"] + [f"{p}_{t}" for p in ("kappa", "kmu")
                                for t in ("intercept", *order)] + ["sigma"],
        "centres": numbers([centres[t] for t in order], 6),
        "draws": numbers(np.column_stack(parameters)[keep], 3),
        "individuals": [
            [round(float((o + 1) / 2), 1), int(round(2 ** (3 * (d + 1)))),
             int(round(np.degrees(y))), round(float(length[a]), 2), int(count[a])]
            for a, y, d, o in zip(means["animal_id"], means["y"], means["t_density"], means["t_order"])],
    }


def bears(fits):
    """The detection rate over the day, under each of the three models."""
    from scipy.special import expit
    from bear_activity import data, posthoc

    occasions = data.load_black_bear_occasions()
    hours = np.arange(0, 24.01, 0.25)
    predictors = data.hour_predictors(hours)
    weights = occasions.groupby(["Season", "Site"], observed=True)["trials"].sum()
    out = {"hours": numbers(hours, 2), "models": {}, "observed": {}}
    for key, name, terms in (
            ("hour", "periodic_black_bear_hour_fit", ("hour", "hour_squared")),
            ("one", "periodic_black_bear_one_cycle_fit", ("cos24", "sin24")),
            ("two", "periodic_black_bear_fit", ("cos24", "sin24", "cos12", "sin12"))):
        idata = load_fit(fits, name)
        effects, sites = posthoc.site_effects(idata)
        rate = {}
        for season in posthoc.SEASONS:
            eta = posthoc.season_coefficient(idata, "Intercept", season)[:, None] + sum(
                posthoc.season_coefficient(idata, term, season)[:, None] * predictors[term]
                for term in terms)
            w = weights[season].reindex(sites).to_numpy()
            total = sum(w_j * expit(eta + effects[:, [j]]) for j, w_j in enumerate(w))
            rate[season] = 1000 * total / w.sum()
        out["models"][key] = {data.SEASON_NAMES[s]: curve(r, 3) for s, r in rate.items()}
        if key == "two":
            out["ratio"] = curve(rate["Spring"] / rate["Fall"], 2)
    seen = posthoc.observed_activity(occasions)
    for season in posthoc.SEASONS:
        one = seen[seen["Season"] == season]
        out["observed"][data.SEASON_NAMES[season]] = {
            "count": one["success"].astype(int).tolist(), "trials": one["trials"].astype(int).tolist()}
    return out


STUDIES = {"beetles": beetles, "bats": bats, "locusts": locusts, "bears": bears}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("studies", nargs="*", metavar="STUDY", help=", ".join(STUDIES))
    parser.add_argument("--fits", type=Path, required=True, help="a copy of jgraving/unwrap-fits")
    args = parser.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    for name in args.studies or STUDIES:
        path = OUT / f"{name}.json"
        path.write_text(json.dumps(STUDIES[name](args.fits), separators=(",", ":")) + "\n",
                        encoding="utf-8")
        print(f"{path.relative_to(ROOT)}: {path.stat().st_size / 1000:.0f} kB")


if __name__ == "__main__":
    main()
