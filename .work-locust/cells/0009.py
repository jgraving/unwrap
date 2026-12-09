# Rediscretize every raw trajectory to equal arc length (one step every 6
# body lengths) and build the step-level merged_df; the per-animal pipeline
# lives in notebooks/locust_density_preprocess.py on top of the shared arc
# length primitives of unwrap.preprocess.
merged_df = rediscretize_density_order(dfXY)