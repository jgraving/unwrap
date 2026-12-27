# Simulation checks

Two sets of simulations with known parameters:

- [Simulation recovery check](#simulation-recovery-check): do the two basic model forms
  recover their parameters in a favorable design?
- [Harder conditions](#harder-conditions): what happens with individual mean directions, few
  individuals, two directions, partly directed headings and correlated steps?

## Simulation recovery check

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
concentration intercept out (`unwrap.loo.loo_group_marginal`).

**von Mises-Uniform mixture** (the bat model form, fitted in PyMC): 30 individuals with
20 headings each, `mu = -2.5` rad, `kappa = 4`, mixture weight of the von Mises
component `omega = 0.6`, against a
single von Mises. 100 datasets are simulated from each model and both are fitted to every
dataset (400 fits). LOIO sums each individual's pointwise log-likelihoods.

Priors: circular-uniform mean intercept, `Normal(0, pi/2)` mean slope, `Normal(0, 1.5)`
concentration intercept (pre-softplus), `Normal(0, 1)` concentration slope,
`HalfNormal(1)` for `sigma`, `Beta(2, 2)` for `omega`. Sampling: nutpie, 4 chains of
1,000 tuning and 1,000 retained draws, target acceptance 0.9, a seed per fit.

### Gates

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

### Results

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

### Rendering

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

## Harder conditions

[Per-dataset results](runs/scenarios.tar.xz) ·
Figures: [individuals](simulation_individuals.pdf), [mixtures](simulation_mixtures.pdf),
[correlated steps](simulation_correlated_steps.pdf) ·
Tables, one row per condition: [convergence](scenario_checks.csv),
[coverage, bias and errors](scenario_parameters.csv), [model comparison](scenario_selection.csv)

Five studies change the design, one feature at a time. They cover 65 conditions with 100
datasets each (50 in one of them), 6,450 datasets and 22,500 fits.
`python notebooks/simulation_recovery/scenarios.py --list` prints every condition.

| Study | What varies | Conditions |
| --- | --- | --- |
| `individual_directions` | Every individual has its own mean direction. A covariate affects κ, κ_μ, both or neither, with 20 or 60 individuals | 8 |
| `few_individuals` | 5, 10, 20 or 40 individuals, κ_μ of 3 or 30, with and without a treatment effect, under a narrow and a wide prior on κ_μ | 16 |
| `two_directions` | Two directions 60°, 90°, 120° or 180° apart with equal or unequal weights, and one direction with correlated steps | 15 |
| `part_directed` | κ of 1, 2 or 4 and a mixture weight of the von Mises component of 0.3, 0.6 or 0.9, and headings that are all directed with correlated steps | 16 |
| `correlated_steps` | Correlation of successive steps from 0 to 0.82, with and without a step-level effect, fitted to every, every second and every fourth step | 10 |

κ is the within-individual concentration and κ_μ the between-individual concentration of
the mean directions. The correlated headings come from a Gaussian copula, so their marginal
distribution is exactly the one of the fitted model. They check the uncertainty, not the
distribution.

**Sampling.** nutpie, 4 chains of 1,000 tuning and 1,500 retained draws, target acceptance
0.9, low-rank mass matrix. On one dataset each of three studies, the low-rank matrix raised
the lowest bulk ESS from 537 to 976 (`few_individuals`), 423 to 1,160 (`correlated_steps`)
and 368 to 573 (`two_directions`).

**Checks of each fit.** R-hat ≤ 1.01, bulk and tail ESS ≥ 400, no divergences. Coverage and
errors use the fits that pass. Model comparisons use every dataset, and the figure of the
mixtures shows the share of converged fits below the gains, after two refits.

**Leave-one-out.** The runs used the PSIS calculation of `unwrap.loo` that treats the
posterior draws as independent. The current calculation uses the effective sample size of
each individual's likelihood. Scoring 69 datasets from 34 conditions with both changed no
ranking in 100 comparisons, and changed the ELPD differences by 0.001 typically and 0.08 at
most.

### Results: individuals

![Individual mean directions and few individuals](simulation_individuals.png)

- **Individual mean directions.** The 90% intervals cover the true values in 89 to 93% of
  the datasets. A model with one direction for all individuals is about 130 ELPD behind the
  true model with 20 individuals and 400 with 60. It underestimates κ and overestimates how much κ differs between individuals, and it shows an
  effect on κ when the covariate only affects κ_μ.
- **Model comparison.** A model with an additional effect that is absent is typically about 1 ELPD
  behind the true model, so either can rank first. The true model ranks first in 45 to 71% of the
  datasets with 20 individuals and in 66 to 86% with 60, and is more than two standard errors behind
  the first model in 24 of 400 and 1 of 400. The first model lacks a simulated effect in 37% of the
  datasets with 20 individuals and 7% with 60: 20 individuals can be too few for effects of this size.
- **Few individuals.** The treatment effects are estimated with little bias. On direction it is below
  0.5° at every size. On κ it is −0.14 to −0.17 with 5 individuals and at most 0.09 with 10 or more. The 90% intervals cover
  the truth in 85 to 93% of the datasets. The ELPD gain from the treatment grows from 22 with 5
  individuals to 174 with 40 when it has an effect, and is about −1 when it has none.
- **Prior on κ_μ.** A narrow prior around 30 dominates the data when the true κ_μ is 3: its
  intervals cover the truth in 8% of the datasets with 5 individuals and 50% with 40. With
  the wide prior, whose median is 10, they cover it in 90 to 98%, and in 82 to 92% when the
  true κ_μ is 30. The mean estimate of a κ_μ of 3 is 13.6 (narrow) and 6.5 (wide) with 5 individuals,
  and 4.3 and 3.4 with 40.

### Results: mixtures

![Mixtures of two directions and of directed and undirected headings](simulation_mixtures.png)

- **Two directions.** The intervals cover the true values in 93% of the datasets. The
  separation and the weight are recovered from 60° on, less precisely at 60°.
- **Partly directed headings.** The intervals cover the true values in 92%. ELPD cannot
  separate the mixture from a von Mises at κ = 1, and separates them clearly at κ = 4.
- **One direction or all directed, with independent steps.** The mixture is never ahead by more
  than two standard errors.

The figure shows independent steps only. The tables also hold headings around one direction with
correlated steps. An individual that keeps to another heading for a while then adds a cluster of
headings, which the mixture describes as a second direction. With the size and correlation of the
locust decision data, the mixture gains a median ELPD of 10 and at most 76, and 13% of the gains
exceed two standard errors over individuals. None of these mixture fits converges. The gain in the
real data is 142, and that fit converges. With κ = 3 and a copula correlation of 0.9, 55% of the
gains exceed two standard errors. With the size and correlation of the bat data, the median gain is
−1 and the largest 20, never more than two standard errors. The gain in the real data is 189.

### Results: correlated steps

![Correlated steps](simulation_correlated_steps.png)

The marks show the residual autocorrelation of the examples with an effect of that kind: only the
zebra model has predictors that change from step to step, and those of the locusts (density and
order) and the bats (treatment) differ between individuals.

- **Step-level effects.** The figure shows the correlations around that of the zebra data (0.42). At 0.38,
  the estimates are 8.5° on average for a true effect of 8.6° on direction, and 0.39 for a true effect of 0.40
  on κ. The intervals of an effect on κ cover the truth in 86% of the datasets, as without correlation,
  and those of an effect on direction in 78% (88% without correlation). The step-level predictors
  of the zebra model affect κ only. The tables also hold the correlations of 0.70 and 0.82, which are above
  those of any example with step-level effects. There, the effect on κ is overestimated by 0.05 and 0.12,
  and the intervals of step-level effects are too narrow (62 and 42% on direction, 67 and 58% on κ).
- **Between-individual effects** are close to the true values on average at every correlation: 16 to 17° for a
  true effect of 17° on direction, and 0.72 to 0.77 for a true effect of 0.80 on κ. The intervals cover the
  truth in about 90% of the datasets, and in 80 to 85% for an effect on direction at the two highest
  correlations.
- **κ, κ_μ and the SD of κ between individuals** (panels e to g) are shown for simulations matched to
  the size, individual differences and residual autocorrelation of the locust decision and bat data.
  κ is overestimated by 31% and 12% on average, κ_μ differs by +10% and −9%, and the SD of κ is
  overestimated by 21% and 11%. The 90% intervals cover the truth in 30% and 58% (κ), 88% and 68%
  (κ_μ) and 57% and 72% (SD of κ) of the datasets. In the conditions of panels a to d, whose
  individuals are nearly identical, the bias of the last two is larger (see the tables).
- **Model comparison.** A step-level effect raises the ELPD by about 50 when it is simulated. When it is absent,
  90% of the differences are between −2 and 5 at correlations up to 0.58. An absent effect is never ahead by more than two standard errors when they
  are computed across individuals. With standard errors across steps, this happens in 0, 1, 1, 4 and
  17% of the datasets. By any margin, an absent effect ranks first in up to 72% of the datasets when
  one step is left out and in 20 to 32% when one individual is left out.

### Fits that do not converge

The true model fails the checks in 24% of the two-direction datasets, mostly at 60°, and in
15% of the partly directed ones. The other three studies have very few such fits.
We refitted these datasets twice with new seeds and otherwise the same settings.

| Study | Failed at first | After one refit | After two refits |
| --- | --- | --- | --- |
| `two_directions` (800 datasets) | 24% | 10% | 7.5% |
| `part_directed` (900 datasets) | 15% | 7% | 5% |

The refits are a separate analysis, because keeping the first attempt that passes selects
fits by their convergence. The conclusions do not depend on them. The average coverage is
93.2% for `two_directions` with the fits that pass at first, 93.9% with all first fits and
93.4% after the refits, and 92.4, 92.8 and 92.6% for `part_directed`. The tables
hold all three (column `fits`: `passed`, `all`, `refitted`).

### Rendering the harder conditions

```bash
# 2 to 6 minutes per dataset on one core (median), up to an hour; resumable, and --start
# splits a study
python notebooks/simulation_recovery/scenarios.py --study two_directions \
    --reps 100 --workers 16 --out RUNS/first
tar xJf assets/simulation-recovery/runs/scenarios.tar.xz -C RUNS   # or use the saved results
python notebooks/simulation_recovery/scenario_figures.py --runs RUNS/first \
    --refits RUNS/refit_1 RUNS/refit_2 --font-dir /path/to/arial-fonts --output-dir OUT
```

`python tools/reproduce_paper.py --only simulation-scenarios` does the last two steps. The
script of the figures also writes `scenario_checks.csv` (convergence), `scenario_parameters.csv`
(coverage, bias and errors) and `scenario_selection.csv` (model comparison).
