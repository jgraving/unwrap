# Posterior summaries. The one angle here, the mu intercept, is summarized
# on the circle, R-hat and ESS included; the density and order slopes are
# continuous, not angles, and keep the ordinary diagnostics.
circular_summary(idata, circ_var_names=["Intercept"], circ_diag="circular")