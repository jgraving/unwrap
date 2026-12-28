# Simulation checks

Two sets of simulations with known parameters:

- [Simulation recovery check](#simulation-recovery-check): do the two basic model forms
  recover their parameters in a favorable design?
- [Harder conditions](#harder-conditions): what happens with individual mean directions, few
  individuals, two directions, partly directed headings and correlated steps, and are the
  effects of density and order in the locust study recovered?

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
cd paper_figures
# about 1 h for the GLM and 30 min for the mixture on 4 cores; resumable
python simulation_recovery/fit.py run --study glmm --reps 30 --out RUNS/glmm
python simulation_recovery/fit.py run --study mixture --reps 100 --out RUNS/mixture
python simulation_recovery/figures.py --runs RUNS --font-dir /path/to/arial-fonts
```

`runs/results.tar.gz` holds the per-dataset JSON files of the run shown here, so the
figure can be redrawn without refitting (`tar xzf runs/results.tar.gz -C RUNS`).

## Harder conditions

Per-dataset results: [five studies](runs/scenarios.tar.xz),
[locust design](runs/scenarios_locust_directions.tar.xz) ·
Figures: [individuals](simulation_individuals.pdf), [mixtures](simulation_mixtures.pdf),
[correlated steps](simulation_correlated_steps.pdf),
[locust design](simulation_locust_directions.pdf),
[steps of simulated and real locusts](simulation_locust_steps.pdf) ·
Tables, one row per condition: [convergence](scenario_checks.csv),
[coverage, bias and errors](scenario_parameters.csv), [model comparison](scenario_selection.csv)

Five studies change the design, one feature at a time, and a sixth uses the design of the
locust order-density study. They cover 73 conditions with 100 datasets each (50 in one of
them), 7,250 datasets and 23,300 fits.
`python paper_figures/simulation_recovery/scenarios.py --list` prints every condition.

| Study | What varies | Conditions |
| --- | --- | --- |
| `individual_directions` | Every individual has its own mean direction. A covariate affects κ, κ_μ, both or neither, with 20 or 60 individuals | 8 |
| `few_individuals` | 5, 10, 20 or 40 individuals, κ_μ of 3 or 30, with and without a treatment effect, under a narrow and a wide prior on κ_μ | 16 |
| `two_directions` | Two directions 60°, 90°, 120° or 180° apart with equal or unequal weights, and one direction with correlated steps | 15 |
| `part_directed` | κ of 1, 2 or 4 and a mixture weight of the von Mises component of 0.3, 0.6 or 0.9, and headings that are all directed with correlated steps | 16 |
| `correlated_steps` | Correlation of successive steps from 0 to 0.82, with and without a step-level effect, fitted to every, every second and every fourth step | 10 |
| `locust_directions` | Effects of density, order and their interaction on κ, κ_μ, both or neither, with independent and with correlated steps | 8 |

κ is the within-individual concentration and κ_μ the between-individual concentration of
the mean directions. The correlated headings come from a Gaussian copula, and in
`locust_directions` from a Langevin process, so their marginal distribution is exactly the one of
the fitted model. They check the uncertainty, not the
distribution.

**Sampling.** nutpie, 4 chains of 1,000 tuning and 1,500 retained draws, target acceptance
0.9, low-rank mass matrix. On one dataset each of three studies, the low-rank matrix raised
the lowest bulk ESS from 537 to 976 (`few_individuals`), 423 to 1,160 (`correlated_steps`)
and 368 to 573 (`two_directions`). `locust_directions` uses a diagonal mass matrix and centred
offsets, because each locust has a median of 34 headings. On one test dataset with a median of
40, this gave a lowest bulk ESS of about 3,650 and R-hat of at most 1.005, against 185 and 1.028
with the parameterization of the study. The lowest bulk ESS of the 800 fits is 1,228.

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

### Results: density and order in the locust design

![Effects of density and order in the locust design](simulation_locust_directions.png)

The simulated locusts have the density, order and number of headings of the 454 real ones (19,015
headings), and each locust keeps one mean direction for its whole walk. The figure shows the change
of the mean resultant length from the lowest to the highest order: the estimate and 90% interval of
every dataset, sorted by the estimate.

![Steps of simulated and real locusts](simulation_locust_steps.png)

Correlated steps come from locusts that turn smoothly and drift around their mean direction
(`wandering_headings` in `scenarios.py`). `locust_steps.py fit` finds how they turn and how
concentrated their headings are by comparing them with the data at every order and every density:
the residual autocorrelation 1 to 3 steps apart (a, b) and its SD between locusts, the turning-angle
correlation (c), and the observed mean resultant length of each locust's headings (e). The true κ_μ is
the one estimated from the data. The difference between the halves of a walk (d) and the observed
mean directions (f) are not fitted, and are also close to the data. The headings of the real locusts
stay correlated slightly longer, up to six steps apart.

The true effect of order on κ is larger than the model's estimate from the data (a change of 0.64
instead of 0.56), because a short walk with correlated steps looks more concentrated than the locust
is. In a first run, the true values of κ were the model's estimates. Those locusts looked more
concentrated than the real ones at the lowest order (observed mean resultant length of 0.51 instead
of 0.43), so that run is not used. Its false effect on κ_μ was 0.17 on average and at most 0.34.

- **Independent steps.** The model separates effects on κ from effects on κ_μ. The estimated changes
  are within about 0.01 of the true ones on average.
- **Effects on both concentrations, correlated steps.** The estimates are close to those from the real
  locusts. The mean resultant length rises by 0.56 on average for a typical locust's headings (0.56 in
  the data, true increase 0.64) and by 0.79 for the locusts' mean directions (0.76 in the data, true
  increase 0.77). The increase for a typical locust is too small in every dataset, by 0.02 to 0.15,
  mainly because headings at the lowest order look more concentrated than they are (0.28 instead of
  0.19). Its intervals do not account for this error, so they are too narrow.
- **An effect on κ alone, correlated steps,** also gives an increase of the mean resultant length of
  the mean directions: 0.26 on average and at most 0.46. An increase of this size can therefore come
  from an effect on κ. The increase estimated from the locust data is 0.76.
- **An effect on κ_μ alone, correlated steps,** is estimated slightly too small: the mean directions'
  mean resultant length rises by 0.71 instead of 0.77. The estimated effect on κ is close to zero (−0.03).
- **κ, κ_μ and the SD of κ, correlated steps.** κ is overestimated (by 18% at the mean predictors) and
  so is the SD of log κ between individuals (0.57, with a true value of 0.46). κ_μ is underestimated,
  by 20% at the mean predictors.

The tables also hold the coverage of the 90% intervals of every parameter.

The simulations do not cover locusts that change their mean direction during a walk.

### Fits that do not converge

The true model fails the checks in 24% of the two-direction datasets, mostly at 60°, and in
15% of the partly directed ones. Three other studies have very few such fits, and
`locust_directions` has none.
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
python paper_figures/simulation_recovery/scenarios.py --study two_directions \
    --reps 100 --workers 16 --out RUNS/first
# or use the saved results
tar xJf assets/paper_figures/simulation_recovery/runs/scenarios.tar.xz -C RUNS
tar xJf assets/paper_figures/simulation_recovery/runs/scenarios_locust_directions.tar.xz -C RUNS
python paper_figures/simulation_recovery/scenario_figures.py --runs RUNS/first \
    --refits RUNS/refit_1 RUNS/refit_2 --font-dir /path/to/arial-fonts --output-dir OUT
# the comparison of simulated and real steps, about a minute
python paper_figures/simulation_recovery/locust_steps.py figure --font-dir /path/to/arial-fonts \
    --output-dir OUT
```

`python tools/reproduce_paper.py --only simulation-scenarios simulation-locust-steps` does the last
three steps. The
script of the figures also writes `scenario_checks.csv` (convergence), `scenario_parameters.csv`
(coverage, bias and errors) and `scenario_selection.csv` (model comparison).
