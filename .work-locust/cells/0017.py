# One circular observation per animal: the mean resultant step vector per
# (order, density, fname), its angle/magnitude and the wrapped response
# with the scaled predictors (the mean-vector table is folded into the
# screening table; locust_density_posthoc).
screen_df = posthoc.screening_table(merged_df)
screen_df.head()