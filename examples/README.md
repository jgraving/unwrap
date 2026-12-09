# Paper-figure example notebooks

The two notebooks here reproduce the worked-example figures from the
*unwrap* paper (jgraving/circstats, eLife supplement). They live in
`examples/` rather than `notebooks/` on purpose: they document the paper,
not the library API, so they are not synced to the docs site.

| Notebook | Reproduces |
|---|---|
| [`periwinkles_rotation_example.ipynb`](periwinkles_rotation_example.ipynb) | the Blue Periwinkles rotation example, `periwinkles_multipanel.pdf` (supplement figure, panels a–d) |
| [`von_mises_gaussian_comparison.ipynb`](von_mises_gaussian_comparison.ipynb) | `vonmises_gaussian.pdf` (von Mises vs Normal density) and `link-functions-and-gradients.pdf` |

The authoritative PDFs live in the paper repository. Running a notebook
regenerates them into `examples/figures/`, which is gitignored (see the root
`.gitignore`); treat those files as scratch output, not as artifacts.

## Running

Any environment with the Python dependencies these cells touch (bambi,
pymc, arviz, xarray, seaborn, matplotlib, scipy; plus `unwrap` itself for
the periwinkles notebook) and [Jupyter](https://jupyter.org/) to run them:

```sh
jupyter notebook examples/periwinkles_rotation_example.ipynb
jupyter notebook examples/von_mises_gaussian_comparison.ipynb
```

Run the cells in order; each notebook is self-contained from its first
code cell onwards.

- `von_mises_gaussian_comparison.ipynb` is pure plotting (numpy / scipy /
  matplotlib, no fits) and fully deterministic: seconds to rerun.
- `periwinkles_rotation_example.ipynb` fits 6 models (3 link/likelihood
  specs × 2 angular frames). The 6 fits take tens of seconds in total on a
  4-core machine; a full end-to-end rerun is a few minutes.

## Fit specification and reproducibility (periwinkles notebook)

Per the model-spec policy in [`AGENTS.md`](../AGENTS.md), the periwinkles
fits run with a fixed seed (`SEED = 42`, set in the fit cell) so the baked
posteriors — and the figures drawn from them — are reproducible. Everything
else in the specification is unchanged from the original figure code:
bambi's default draw budget (`tune=1000`, `draws=1000`), 4 chains × 4
cores, pymc's default target acceptance rate, the formula
`{response_col} ~ log_distance` (log1p of distance), the family-default log link on concentration,
and a circular-uniform intercept prior on the identity-link von Mises model only
(all other priors are bambi defaults).

The seed is fixed for reproducibility only. It is not chosen to make any fit
pass.

**The rotated-frame 2·arctan fit is expected not to converge.** Rotating the
headings by π/2 puts the mean directions next to the ±π bound of the
2·arctan link, and the sampler can only reach them by sending the intercept
towards ±∞. Earlier bakes pinned seed 42 because it was the only tested seed
(0, 1, 2, 42, 123, 1000) at which this fit passed. On the current PyMC/Bambi
stack, seed 42 fails as well, and it fails again on the log1p(distance)
predictor (rhat_max 1.17 on `log_distance`, bulk ESS 16), so that pass was
luck. It was never a property of the model. A bounded link
that can't be fitted at all once the angular origin moves is the strongest
form of what this example shows. The notebook now reports it that way:

- The fit cell's gate expects this one fit to fail
  (`EXPECTED_NOT_CONVERGED`), prints `did not converge (expected)` for it,
  and asserts that the other five pass (R-hat ≤ 1.01, bulk ESS ≥ 400, zero
  divergences). The identity-link intercept is an angle, so it is gated with
  the circular R-hat and ESS.
- The multi-panel figure labels the rotated 2·arctan panel in (b) "did not
  converge" with its R-hat and ESS. Panels (c) and (d) fade that fit and mark
  it "not converged", so its band, residuals and ELPD are not read as a
  posterior.

The gate lines from the current bake are printed by the fit cell. They are
recorded here once the notebook has been rerun on the identity link:

```
[gate] original vm_identity  rhat_max=1.0030 @kappa ess_bulk_min=3827 divergences=0  pass
[gate] original vm_tan2      rhat_max=1.0031 @log_distance ess_bulk_min=1747 divergences=0  pass
[gate] original gaussian     rhat_max=1.0007 @sigma ess_bulk_min=3981 divergences=0  pass
[gate] rotated  vm_identity  rhat_max=1.0003 @kappa ess_bulk_min=3616 divergences=0  pass
[gate] rotated  vm_tan2      rhat_max=1.1686 @log_distance ess_bulk_min=16 divergences=0  did not converge (expected)
[gate] rotated  gaussian     rhat_max=1.0017 @Intercept ess_bulk_min=4198 divergences=0  pass
```

The authoritative PDFs live in the paper repository, and
`examples/figures/` is scratch output.

The arviz PSIS-LOO `k̂ > 0.70` `UserWarning` (emitted by the pointwise ELPD
cell and again by the multi-panel figure cell) is a statistical diagnostic
about the LOO approximation on this n = 31 dataset, not a cosmetic warning,
and is kept in the output on purpose.
