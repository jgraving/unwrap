# Step-level modelling table of the hierarchical fits.
data <- merged_df
data$y <- mod_circular(data$direction)
data$t_order <- 2 * data$order - 1
data$t_density <- 2 * log2(data$density) / log2(64) - 1
# Fit the five candidates (hier_formula / hier_priors in
# locust_density_order_posthoc.R) with the final fit's sampling budget
# (ITER, WARMUP, ADAPT_DELTA), and gate every b_, sd_ and r_ parameter of
# every fit: R-hat <= 1.01, bulk and tail ESS >= 400, 0 divergences. A fit
# that fails a gate stops the notebook. The Density x Order candidate is
# the final fit (fit cache "locust_d_final").
candidates <- fit_candidates(data, SEED, ITER, WARMUP, ADAPT_DELTA, CHAINS)
candidates$gates