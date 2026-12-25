# Simulation recovery check

[PDF](simulation_recovery.pdf) · [PNG](simulation_recovery.png) · [Summary](simulation_recovery.json) · [Per-dataset results](runs/results.tar.gz)

Supplement figure for the paper. Headings are simulated with known parameters from two of
the paper's model forms, fitted with the same model forms, and checked for (a, b) recovery
of the parameters and (c) whether PSIS leave-one-individual-out (LOIO) cross-validation
ranks the data-generating model first.

**Hierarchical von Mises GLM** (the locust model form, fitted in Bambi): 40 individuals
with 15 headings each, a covariate `x` that is constant within an individual
(evenly spaced on [-1, 1]), identity mean link `mu = b0 + b1 x`, softplus concentration
link `kappa = softplus(g0 + g1 x + u_i)`, `u_i ~ N(0, sigma^2)`. True values:
`b0 = 2.8` rad (160°, so the headings cross the ±180° seam), `b1 = 0.6`, `g0 = 1.5`,
`g1 = 1.0`, `sigma = 0.6`. Four candidates (`x` on neither, the mean, the concentration,
or both); 30 datasets are simulated from each candidate and all four candidates are
fitted to every dataset (480 fits). LOIO integrates each held-out individual's
concentration intercept out (`unwrap.inference.loo_group_marginal`).

**von Mises-Uniform mixture** (the bat model form, fitted in PyMC): 30 individuals with
20 headings each, `mu = -2.5` rad, `kappa = 4`, directed weight `omega = 0.6`, against a
single von Mises. 100 datasets are simulated from each model and both are fitted to every
dataset (400 fits). LOIO sums each individual's pointwise log-likelihoods.

Priors: circular-uniform mean intercept, `Normal(0, pi/2)` mean slope, `Normal(0, 1.5)`
concentration intercept (pre-softplus), `Normal(0, 1)` concentration slope,
`HalfNormal(1)` for `sigma`, `Beta(2, 2)` for `omega`. Sampling: nutpie, 4 chains of
1,000 tuning and 1,000 retained draws, target acceptance 0.9, a seed per fit.

## Gates

Each fit is checked against the case studies' gates: R-hat ≤ 1.01 and bulk and tail ESS
≥ 400 on every free parameter (circular versions for angles), and no divergences.
Recovery uses the datasets whose data-generating-model fit passes; LOIO uses the datasets
on which every candidate passes. Failed fits are counted, not refitted.

- Mixture: all 400 fits pass.
- GLM: 53 of 480 fits fail. 45 have R-hat 1.53 to 2.42, all in candidates with a mean
  slope (45 of 240 such fits): one chain sits in a spurious mode with the intercept about
  π away, a slope near 4 rad and a very small `kappa`. That mode's log density is about
  170 units below the main mode (checked on one dataset), and the R-hat gate flags every
  case. The other 8 miss the gates narrowly (tail ESS 214 to 380, or R-hat 1.011).
  106 of 120 datasets enter recovery and 73 of 120 enter LOIO.

## Results

| Parameter | Datasets | 90% HDI coverage | Mean bias |
| --- | --- | --- | --- |
| GLM mean intercept `b0` | 106 | 88% | +0.52° |
| GLM mean slope `b1` | 49 | 88% | −0.59° |
| GLM concentration intercept `g0` | 106 | 91% | −0.05 |
| GLM concentration slope `g1` | 55 | 95% | −0.06 |
| GLM individual SD `sigma` | 106 | 88% | −0.05 |
| GLM individual intercepts `u_i` (pooled) | 106 × 40 | 85% | |
| Mixture `mu` | 100 | 87% | +0.06° |
| Mixture `kappa` | 100 | 85% | −0.28 |
| Mixture `omega` | 100 | 89% | +0.01 |

With 100 datasets, a coverage estimate near 90% has a binomial SE of about 3 percentage
points. The mixture `kappa` is pulled down by about 7% (SE of the mean bias 0.04), and
`omega` up by 0.014: the `Normal(0, 1.5)` prior on the pre-softplus concentration puts
`kappa = 4` 2.7 SD above its mean, and the two parameters trade off in the mixture.

LOIO ranks the data-generating model first in 59 of the 73 GLM datasets and 189 of the
200 mixture datasets. Every misranking picks a larger candidate that contains the true
model, and the data-generating model is within two
standard errors of the top-ranked model's ELPD in every dataset. A candidate that lacks
a term of the true model is never ranked first. 118 of the 19,200 GLM individual scores
(0.6%) have Pareto k > 0.7; no mixture score does.

## Rendering

```bash
uv pip install -e '.[test]' nutpie
cd notebooks
# about 1 h for the GLM and 30 min for the mixture on 4 cores; resumable
python simulation_recovery/fit.py run --study glmm --reps 30 --out RUNS/glmm
python simulation_recovery/fit.py run --study mixture --reps 100 --out RUNS/mixture
python simulation_recovery/figures.py --runs RUNS --font-dir /path/to/arial-fonts
```

`runs/results.tar.gz` holds the per-dataset JSON files of the run shown here, so the
figure can be redrawn without refitting (`tar xzf runs/results.tar.gz -C RUNS`).
