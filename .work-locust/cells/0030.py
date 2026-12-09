# Posterior summaries of the final fit. The one angle, the mu intercept,
# is summarized on the circle, R-hat and ESS included; the slopes are
# continuous, not angles.
summary_df = circular_summary(idata_hierarchical, circ_var_names=["Intercept"],
                              circ_diag="circular")