# The final fit: the Density x Order candidate with the settings of the
# published fit (Bambi's default sampler, 2000 tuning steps).
# Pooled-mu component + kappa random intercept per animal.
# Each animal was observed under exactly ONE order-density condition,
# so order/density vary between animals only and no random slope is
# identifiable. Even the per-animal DIRECTION (mu) intercept offsets are
# weakly identifiable on this design (6% of recordings have <= 5 steps,
# and the offsets lie on a flat circular coordinate): with them in the
# model the sampler failed to mix (rhat up to 1.75 on the mu fixed
# effects, ESS in the single digits, 0 divergences). The
# mean-direction effect is therefore estimated at population level (the
# design holds the mean heading at the march direction, 0 deg), and
# between-animal heterogeneity enters through the kappa random intercept.
# Formula and priors: posthoc.hierarchical_model (as in the candidates).
model = posthoc.hierarchical_model(df, "t_density * t_order")

print(model)

# Optional: seed numpy for any downstream randomness you might add
np.random.seed(SEED)

def _fit_hier():
    return model.fit(
        draws=1000, tune=2000, chains=4, cores=4,
        target_accept=0.9,
        init="jitter+adapt_diag",
        random_seed=SEED,
        omit_offsets=False,
        progressbar=False,
    )


idata_hierarchical = fit_cache.load_or_fit(
    "locust_density_hier",
    _fit_hier,
    meta={
        "model": "locust_density_hier",
        "seed": int(SEED),
        "tune": 2000,
        "draws": 1000,
        "target_accept": 0.9,
        "chains": 4,
        "init": "jitter+adapt_diag",
        "omit_offsets": False,
    },
    label="density hierarchical fit (locust_density_hier)",
)