# Individual-level screening model: mu and kappa both depend on the
# interaction of the two predictors (uncentered, no random effects); links
# and priors from unwrap.
formula = bmb.Formula("y ~ t_density * t_order",
                      "kappa ~ t_density * t_order")

priors = {
    # mu parameters (circular)
    "Intercept":  bmb.Prior("VonMises", mu=0.0, kappa=1e-6),                      # U(-pi, pi]
    "t_density": bmb.Prior("Normal", mu=0.0, sigma=0.5*pi),   # slope priors on mu
    "t_order":   bmb.Prior("Normal", mu=0.0, sigma=0.5*pi),
    "t_density:t_order": bmb.Prior("Normal", mu=0.0, sigma=0.5*pi),

    # kappa parameters (on pre-link scale)
    "kappa": {
        "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=1.0),  # baseline kappa=1
        "t_density": bmb.Prior("Normal", mu=0.0, sigma=1.0),
        "t_order":   bmb.Prior("Normal", mu=0.0, sigma=1.0),
        "t_density:t_order":   bmb.Prior("Normal", mu=0.0, sigma=1.0),
    },
}

model = bmb.Model(
    formula=formula,
    data=screen_df,
    family="vonmises",
    priors=priors,
    link={"mu": "identity", "kappa": softplus},
    center_predictors=False,
)

# Fit
def _fit_screen():
    return model.fit(draws=1000, chains=4, target_accept=0.9,
                     random_seed=SEED, progressbar=False)


idata = fit_cache.load_or_fit(
    "locust_density_screen",
    _fit_screen,
    meta={
        "model": "locust_density_screen",
        "seed": int(SEED),
        "tune": 1000,
        "draws": 1000,
        "target_accept": 0.9,
        "chains": 4,
    },
    label="density screen fit (locust_density_screen)",
)
if fit_cache.enabled():
    model.build()  # hit: make the built PyMC graph available without sampling

# Store the per-observation log-likelihood (the PyMC 6 / bambi 0.21
# replacement for idata_kwargs={"log_likelihood": True}).
idata = pm.compute_log_likelihood(idata, model=model.backend.model,
                                  progressbar=False)

# Report the divergence count first: R-hat is only meaningful when it is 0.
print("Divergences:", int(idata.sample_stats.diverging.sum()))