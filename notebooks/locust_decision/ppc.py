"""Posterior predictive checks: kernel densities of the observed and of simulated headings.

``population_ppc`` simulates locusts drawn from the population, and
``individual_ppc`` simulates headings of the observed locusts. Both simulate as many headings for each
locust as were observed.
"""
import numpy as np

from unwrap.circular import wrap_pi
from unwrap.intervals import linear_hdi
from unwrap.link.numpy import inverse_softplus, softplus
from unwrap.vonmises import kde_concentration, vonmises_kde

from .settings import HDI_PROB, N_POINTS

KAPPA_KDE_POPULATION = 15.0  #: Concentration of the kernels of the population's density, from leave-one-individual-out cross-validation.
N_DRAWS = 4000               #: Posterior draws with one simulated dataset each.
SEED = 42                    #: Seed of the posterior draws and the simulated headings.


def pick_draws(trace, n_draws, rng):
    """Parameters of ``n_draws`` random posterior draws as a dict of arrays, draws first."""
    posterior = trace["posterior"]
    total = posterior.sizes["chain"] * posterior.sizes["draw"]
    picked = rng.choice(total, min(n_draws, total), replace=False)
    return {name: np.asarray(posterior[name].values, float).reshape(
                total, *posterior[name].shape[2:])[picked]
            for name in posterior.data_vars}


def observed_individuals(trace, n_draws=N_DRAWS, seed=SEED):
    """Mean directions, concentrations and mixture weights of the observed locusts.

    Three arrays of the shape (draws, locusts, components). The model with one
    direction has one component."""
    draws = pick_draws(trace, n_draws, np.random.default_rng(seed))
    if "mu_sorted" in draws:
        return draws["mu_sorted"], draws["kappa_sorted"], draws["weights_sorted"]
    mu, kappa = draws["mu"][..., None], draws["kappa"][..., None]
    return mu, kappa, np.ones_like(mu)


def new_individuals(trace, n_individuals, n_draws=N_DRAWS, seed=SEED):
    """The parameters of ``observed_individuals`` for locusts drawn from the
    population's distribution of each posterior draw."""
    rng = np.random.default_rng(seed)
    draws = pick_draws(trace, n_draws, rng)
    two = "mu_pop_sorted" in draws
    if two:
        mu, mu_kappa = draws["mu_pop_sorted"], draws["mu_kappa_sorted"]
        kappa_link = inverse_softplus(draws["kappa_pop_sorted"])
        kappa_sd = draws["kappa_sigma_sorted"]
    else:
        mu, mu_kappa, kappa_link, kappa_sd = (
            draws[name][:, None] for name in ("mu_pop", "mu_kappa", "kappa_log_pop", "kappa_sigma"))
    shape = (len(mu), n_individuals, mu.shape[1])
    new_mu = rng.vonmises(wrap_pi(mu)[:, None], mu_kappa[:, None], shape)
    new_kappa = softplus(rng.normal(kappa_link[:, None], kappa_sd[:, None], shape))
    if not two:
        return new_mu, new_kappa, np.ones(shape)
    weight = draws["weights_pop_sorted"]
    logit = np.log(weight[:, :1] / weight[:, 1:])
    first = 1 / (1 + np.exp(-rng.normal(logit, draws["logit_sigma"][:, None], shape[:2])))
    return new_mu, new_kappa, np.stack([first, 1 - first], axis=-1)


def simulate_headings(mu, kappa, weights, individual, seed=SEED):
    """One simulated heading per posterior draw (rows) and observed heading (columns).

    ``individual`` holds the number of the locust of each heading."""
    rng = np.random.default_rng(seed)
    second = rng.random((len(mu), len(individual))) >= weights[:, individual, 0]
    row = np.arange(len(mu))[:, None]
    component = second.astype(int)
    return wrap_pi(rng.vonmises(wrap_pi(mu[row, individual, component]),
                                kappa[row, individual, component]))


def by_individual(headings, individual):
    """The headings of each locust, a list of arrays. ``headings`` has one column per
    heading, with or without rows for posterior draws."""
    return [headings[..., individual == i] for i in range(individual.max() + 1)]


def compare(observed, simulated):
    """The observed density with the median and 90% HDI of the simulated ones."""
    lower, upper = linear_hdi(simulated, HDI_PROB, axis=0)
    return {"observed": observed, "median": np.median(simulated, axis=0),
            "lower": lower, "upper": upper}


def population_ppc(trace, df, n_draws=N_DRAWS, seed=SEED):
    """Density of all headings, observed and simulated at the population level.

    Every locust has the same weight in the density. Returns the grid ``angles`` with
    ``observed`` and the ``median``, ``lower`` and ``upper`` bound (90% HDI) of the
    simulated densities."""
    individual = df["animal_id"].to_numpy(int)
    observed = df["direction"].to_numpy(float)
    angles = np.linspace(-np.pi, np.pi, N_POINTS)

    def density(headings):
        return np.mean([vonmises_kde(y, angles, KAPPA_KDE_POPULATION)
                        for y in by_individual(headings, individual)], axis=0)

    new = new_individuals(trace, individual.max() + 1, n_draws, seed)
    return {"angles": angles,
            **compare(density(observed),
                      density(simulate_headings(*new, individual, seed)))}


def individual_ppc(trace, df, n_draws=N_DRAWS, seed=SEED):
    """Density of each locust's headings, observed and simulated for the same locust.

    The keys of ``population_ppc`` with one row per locust, and ``headings``, a list
    of each locust's observed headings. The concentration of the kernel depends on the
    number of headings (:func:`unwrap.vonmises.kde_concentration`)."""
    individual = df["animal_id"].to_numpy(int)
    angles = np.linspace(-np.pi, np.pi, N_POINTS)
    headings = by_individual(df["direction"].to_numpy(float), individual)
    simulated = by_individual(simulate_headings(*observed_individuals(trace, n_draws, seed),
                                                individual, seed), individual)
    checks = []
    for y, new in zip(headings, simulated):
        kernel = kde_concentration(len(y))
        checks.append(compare(vonmises_kde(y, angles, kernel),
                              vonmises_kde(new, angles, kernel)))
    return {"angles": angles, "headings": headings,
            **{name: np.array([check[name] for check in checks]) for name in checks[0]}}
