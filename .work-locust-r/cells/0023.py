# The final model is the Density x Order candidate fitted above.
form_vonmises <- hier_formula("t_density * t_order")
prior_vonmises <- hier_priors("t_density * t_order")
# SD EQUIVALENCE NOTE (framework exception, random-effect
# parameterization): Python places Normal(mu = inverse_softplus(1), sigma
# = 0.3) on a FREE real coordinate and maps it to the positive scale with
# a softplus link (sigma = softplus(eta)). brms has no link machinery for
# a random-effect sd: its sd is a plain positive parameter, so the same
# Normal(mu, sigma) applies directly on the positive scale (truncated at
# 0). Location and scale are identical on both sides; the difference is
# confined to the 0-truncation of a Normal whose mode is at
# softplus(exp(1) - 1) = 1, far from 0 - an admitted framework-forced
# random-effect difference, not a fitted-quantity discrepancy.
# EQUIVALENCE NOTE: brms and Bambi internally center design columns while
# returning ordinary-scale intercept draws. posterior_linpred handles that
# conversion. Do not reuse the Python posthoc helper's manually centered
# interaction grid here; check fitted predictions against the PyMC graph.
prior_vonmises