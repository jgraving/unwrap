# Fit the five candidates in Bambi, sampled with nutpie (low-rank mass
# matrix; posthoc.SAMPLER), and check every free parameter of every fit
# against the hard gates (posthoc.GATES: R-hat <= 1.01, bulk and tail
# ESS >= 400, 0 divergences). A fit that fails a gate stops the notebook.
# Each fit takes about 10 minutes on 4 cores.
fits, gates_df = posthoc.fit_candidates(df, seed=SEED, cache=fit_cache)