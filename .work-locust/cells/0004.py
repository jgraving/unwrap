# The raw per-animal tracking parts (one-time ~870 MB download with a
# progress bar on first use; later runs reuse the cached clone). `data_root`
# may be None (default), a local path to an existing unwrap-data checkout,
# or a path to a directory that already contains the parquet parts.
dfXY = load_density_order()