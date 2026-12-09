# Fast von Mises LOIO (experiment, not package code)

Benchmarks for `unwrap.inference.loo_group_marginal` on the pinned
`locust_density_hier` fit (unwrap-data `fit_cache/locust_density_hier.nc`,
sha256 `fcea4676…`; 4 chains x 1000 draws, 444 animals, 23,740 steps).
Nothing here changes the package.

## Run

Use a fresh venv, never the pinned project environment.

```bash
uv venv ~/venv-fastvm --python 3.12
uv pip install --python ~/venv-fastvm -e ".[figure]" numba jax pyarrow
cd scratch/fast_vm
export UNWRAP_DATA_ROOT=/path/to/unwrap-data
~/venv-fastvm/bin/python setup_data.py      # df + mu/kappa/sigma arrays (arrays.npz)
~/venv-fastvm/bin/python baseline.py        # current code, timing + profile (baseline.npz)
~/venv-fastvm/bin/python ref_subset.py      # brute-force trapezoid reference, 400 draws
~/venv-fastvm/bin/python full_compare.py    # ELPD / Pareto k table vs reference (ref_full.npz)
~/venv-fastvm/bin/python bench_general.py   # per-step path (zebra-like cost)
~/venv-fastvm/bin/python bench_jax.py       # JAX, constant-within-animal path
~/venv-fastvm/bin/python bench_jax_general.py
```

`JAX_X64=0` runs JAX in float32. `JAX_CHUNK` sets draws per JAX call
(defaults 500 and 8).

## Files

- `fast.py`: numba kernels. Cephes log I0 (same coefficients as
  `scipy.special.i0e`), fused Gauss-Hermite kernels, and the mode-centred
  sinh-mapped trapezoid (`*_sinh`).
- `fast_jax.py`: the same in JAX.
- `const_results.csv`, `general_results.csv`: results from a 4-core cloud
  container with no GPU.
