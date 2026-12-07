# Locust leave-one-individual-out

These scripts reproduce the leave-one-individual-out (LOIO) model selection
behind Figure 5f of the locust density × order example
(`notebooks/locust_density_order.ipynb`). The five specifications are
Density × Order, Density + Order, Order, Density and Intercept-only, with
the same terms in the mean direction and the concentration. Each is scored
two ways:

- **PSIS-LOIO** uses one full-data fit per specification and the package
  function `unwrap.inference.loo_group_marginal`. Each held-out individual's
  concentration random intercept is integrated over `Normal(0, sigma)`, and
  Pareto smoothed importance sampling reweights the posterior. This is what
  the figure shows.
- **Exact LOIO** refits each specification 444 times, once without each
  individual. It validates PSIS-LOIO and scores the individuals whose
  Pareto k is above 0.7.

## Why a Rust fitter

Exact LOIO needs 5 × 444 = 2,220 gated fits of a model with 453 parameters.
On the Bambi graph with PyMC or nutpie, a fit takes about 150 s. That is
about 4 days of sampling on 4 cores before any gate retries.
`fitter/` is a hand-written log density and gradient for this one model,
sampled with nuts-rs, the NUTS engine inside nutpie. Every individual was
recorded under one condition, so the likelihood reduces exactly to
per-individual sufficient statistics (count, Σ cos y, Σ sin y). A fit then
takes about 10 s on 4 cores. The published run took about 5 h on 16 cores,
including gate retries and diagnostics.

The fitter is not part of the package. It encodes this model's formula and
priors by hand, so a change to the notebook's model has to be made here too
and checked again with `validate`. The general tool is
`loo_group_marginal`, which works on any fit. Use the fitter only to rerun
this check.

## Steps

```bash
# Python environment as in AGENTS.md; Rust from https://rustup.rs
cargo build --release --manifest-path tools/locust_loio/fitter/Cargo.toml

# 1. Data (444 individuals, 23,740 headings) and the log-density check
python tools/locust_loio/prepare.py
#   logp rust -38267.3885302823 pymc -38267.3885302823 |dlogp|=0.00e0 max rel grad err=1.46e-14
#   ... (five points; |dlogp| <= 1e-9, gradient relative error <= 3e-14)

# 2. PSIS-LOIO: five full fits (seed 7) and per-individual scores, about 1 min each
python tools/locust_loio/psis_loio.py

# 3. Exact LOIO: 2,220 gated refits (hours; resumable). Optional, because the
#    published per-individual results are in jgraving/unwrap-data
#    loio/locust_density_order/loio_<spec>.csv
python tools/locust_loio/exact_loio.py --workers 4

# 4. Figure 5f inputs: PSIS-LOIO with exact refits where k > 0.7
python tools/locust_loio/selection.py \
    --exact-dir ~/.cache/unwrap-data/unwrap-data/loio/locust_density_order
```

Intermediate files go to `tools/locust_loio/work/` (gitignored, or
`$LOCUST_LOIO_WORK`). `selection.py` writes `selection_methods.csv`,
`psis_loio_selection.json` and `psis_vs_exact.csv` to
`notebooks/assets/locust_density_order/`, or to `--out`.

## Settings and checks

- **Sampler.** 4 chains × (1000 tune + 1000 draws), target_accept 0.9,
  low-rank mass matrix. A diagonal mass matrix mixed `kappa_Intercept` and
  `kappa_t_density` too slowly. Full fits use seed 7. Fold *i* uses seed
  1000 + *i*, and on a gate failure it is refit once with seed 50000 + *i*
  and 2000 draws.
- **Gate.** Every fit is checked over all 453 parameters: R-hat ≤ 1.01,
  bulk ESS ≥ 400, tail ESS ≥ 400 (the smaller of the 5% and 95% quantile
  ESS) and 0 divergences. All 5 full fits and all 2,220 folds pass. Five
  folds needed the second attempt.
- **Held-out score.** The held-out individual's concentration offset is
  integrated by 60-node Gauss–Hermite quadrature, then log-mean-exp is taken
  over the 4,000 draws (`group_marginal_log_likelihood` and `heldout_elpd`).
- **Agreement.** On every individual with k ≤ 0.7, PSIS-LOIO is within
  0.9 ELPD of its exact refit (`psis_vs_exact.csv`). With exact refits
  swapped in for the 1 to 5 individuals per specification above 0.7, the
  PSIS-LOIO ranking matches exact LOIO.

| Specification | PSIS-LOIO Δ (SE) | Exact LOIO Δ (SE) |
| --- | ---: | ---: |
| Density × Order | 0 | 0 |
| Density + Order | −36.0 (56.7) | −34.3 (56.6) |
| Order | −36.0 (63.0) | −33.2 (62.7) |
| Density | −125.6 (53.3) | −114.3 (53.1) |
| Intercept-only | −122.5 (58.9) | −113.1 (58.5) |

The code here replaces the `scratch/rust_loio/` experiment of PR #196. That
PR's Rust fitter, after this cleanup, gives bit-identical draws for the same
seed. The package function reproduces its per-individual PSIS scores and
Pareto k to 1e-12, and its exact held-out scores to 1e-14.
