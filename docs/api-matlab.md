# MATLAB guide

The MATLAB code in
[`Matlab/`](https://github.com/jgraving/unwrap/tree/main/Matlab) fits the
same circular models as the Python and R examples: a von Mises likelihood
with the identity link for the mean direction (the likelihood is periodic,
so no wrapping link is needed) and the softplus link for the concentration.
None of it needs Python or R. The scripts are worked examples, and MATLAB has no
package like the Python and R ones. Start with the first three, which need
neither a toolbox nor Stan.

| Route | Files | Needs |
| --- | --- | --- |
| Our own sampler | `PeriwinkleRegression.m`, `BeetleLightPollution.m`, `BearActivity.m` ([three studies](#three-studies-without-a-toolbox)) | Nothing else. Runs in MATLAB and GNU Octave |
| Native MATLAB sampling | `MatlabOnly.m`, `CircularDatasetStructures.m`, [helper functions](#helper-functions) | Statistics and Machine Learning Toolbox (`hmcSampler`) |
| MATLAB with Stan | `UnwrapStan.m` | MatlabStan, MatlabProcessManager and CmdStan |

All angles are in radians unless a name or argument says degrees.

## If you use CircStat

The [CircStat toolbox](https://github.com/circstat/circstat-matlab) tests one
hypothesis at a time. A model answers the same questions with estimates and
intervals, and can include repeated measurements of the same animal. Find the
test that you use now, and start from the script beside it:

| In CircStat | Question | Example |
| --- | --- | --- |
| `circ_corrcl` | Does the heading change with a continuous variable? | [`PeriwinkleRegression.m`](#periwinkleregressionm-a-heading-and-a-continuous-predictor) |
| `circ_wwtest`, `circ_ktest` | Do two treatments differ in mean direction, or in concentration? | [`BeetleLightPollution.m`](#beetlelightpollutionm-two-treatments-and-repeated-measurements), for individuals that were measured several times in both |
| `circ_rtest` on one mean direction per animal | Do animals agree on a direction? | [`BeetleLightPollution.m`](#beetlelightpollutionm-two-treatments-and-repeated-measurements), the between-individual concentration |
| `circ_rtest` on times of day | At what time do events happen? | [`BearActivity.m`](#bearactivitym-events-over-the-day), also for more than one peak per day |

[Coming from classical circular tests](classical-tests.md) explains which part
of a model answers the question of each test.

## Three studies without a toolbox

Each script fits the same model to the same data as the Python and R versions
of the example. It downloads the data, draws four chains, checks their
convergence, prints the estimates and draws a figure. Download the
[folder](https://github.com/jgraving/unwrap/tree/main/Matlab), open a script
and run it, or set these variables first:

```matlab
quickTest = true;     % short chains, only to check that the script runs
saveFigures = true;   % write the figure to Matlab/figures_circular/
run('Matlab/PeriwinkleRegression.m')
```

Test chains are too short to pass the convergence check, so expect its warning.

We tested the scripts in GNU Octave. We have not yet run them in MATLAB. In
Octave the figures need a display: without one, Octave draws them with gnuplot,
which misplaces labels.

### `PeriwinkleRegression.m`: a heading and a continuous predictor

[`PeriwinkleRegression.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/PeriwinkleRegression.m)
fits the regression of the
[periwinkle example](notebooks/periwinkle_rotation.ipynb): does the heading of a
snail change with the distance that it moves? It has three parameters, so it is
the simplest script to change for your own data. It fits the model twice, to the
recorded headings and to the same headings rotated by 90°, and gives the same
answer. The full run takes less than a minute, with no divergences and a largest
R-hat of 1.003. Posterior means and 90% HDIs for the recorded headings:

| Parameter | Octave | Python |
| --- | --- | --- |
| Mean direction at 5 cm | 137° [104°, 168°] | 137° [107°, 170°] |
| Mean direction at 20 cm | 109° [93°, 125°] | 109° [93°, 125°] |
| Mean direction at 100 cm | 74° [58°, 92°] | 74° [58°, 91°] |
| Slope, radians | −0.39 [−0.65, −0.14] | −0.39 [−0.65, −0.15] |
| Concentration | 2.65 [1.66, 3.60] | 2.64 [1.68, 3.59] |

### `BeetleLightPollution.m`: two treatments and repeated measurements

[`BeetleLightPollution.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/BeetleLightPollution.m)
fits the main model of the
[beetle example](notebooks/beetle_light_pollution.ipynb): ten beetles leave an
arena about ten times each with a floodlight off and on. The full run took ten
minutes in Octave on one processor core, with no divergences and a largest R-hat
of 1.003. Posterior means and 90% HDIs:

| Parameter | Octave | Python |
| --- | --- | --- |
| Mean direction of the population, light on | 208° [198°, 217°] | 207° [198°, 217°] |
| Between-individual concentration, light on | 14.9 [6.8, 22.5] | 14.9 [6.7, 22.8] |
| Within-individual concentration, light off | 5.0 [4.0, 6.0] | 5.0 [4.0, 6.0] |
| Within-individual concentration, light on | 6.6 [5.1, 8.1] | 6.6 [5.1, 8.0] |

### `BearActivity.m`: events over the day

[`BearActivity.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/BearActivity.m)
fits the model with two daily cycles of the
[bear example](notebooks/bear_activity.ipynb): at what time of day do camera
traps at 100 sites record black bears? Here the time of day is a predictor, and
the outcome is a number of detections, so the likelihood is binomial. The full
run took five minutes in Octave, with no divergences and a largest R-hat of
1.004. Posterior means and 90% HDIs:

| Parameter | Octave | Python |
| --- | --- | --- |
| Spring, time of the morning peak | 07:52 [07:42, 08:06] | 07:52 [07:42, 08:06] |
| Spring, time of the evening peak | 19:11 [19:00, 19:24] | 19:11 [18:54, 19:18] |
| Autumn, time of the evening peak | 19:48 [19:06, 20:18] | 19:47 [19:12, 20:30] |
| Spring, amplitude of the 12-hour cycle (log-odds) | 0.87 [0.77, 0.96] | 0.87 [0.77, 0.97] |
| Autumn, amplitude of the 24-hour cycle (log-odds) | 0.73 [0.56, 0.89] | 0.73 [0.55, 0.88] |

### Functions of these scripts

To fit your own model, write a function that returns its log posterior and
gradient, as `periwinkleLogPosterior` does, and pass it to `sampleNUTS`. The
convergence checks work with the draws of any sampler.

| Function | Use |
| --- | --- |
| `sampleNUTS(logPosterior, start, opts)` | No-U-Turn Sampler for any log posterior that returns its value and gradient. `start` is a parameters × chains matrix, and `opts` has the fields `numWarmup`, `numSamples`, `targetAccept` and `maxDepth`. Returns a draws × parameters × chains array, and the divergences, tree depths and step sizes |
| `checkConvergence(draws, stats, isDirection)` | R-hat, bulk and tail ESS of every parameter, on the circle for directions, with a warning if the chains have not converged |
| `rankRhat(x)`, `effectiveSampleSize(x, kind)` | Rank-normalized split R-hat and bulk, tail or mean ESS of a draws × chains matrix. The values equal those of ArviZ |
| `circularRhat(x)`, `circularESS(x, kind)` | The same for a direction in radians. The values equal those of [`circular_rhat` and `circular_ess`](reference/python/diagnostics.md) in Python |
| `printEstimates(rows)` | Table of posterior means and 90% HDIs of numbers, directions and times of day |
| `shortestInterval(x, mass)` | Highest density interval of draws |
| `periwinkleLogPosterior(theta, y, xc)` | The periwinkle model: its log posterior and gradient |
| `beetleLogPosterior(theta, d)`, `beetleParameters(J)` | The beetle model, and the position of each parameter in `theta` |
| `bearLogPosterior(theta, d, Xc)`, `dailyCycles(hour, spring)` | The bear model, and its sine and cosine predictors |
| `beetleData(dataFile)`, `bearData(dataFile)`, `fetchStudyData(dataFile, source)` | Read the data, and download them if the file is missing |
| `plotPeriwinkles`, `plotBeetles`, `plotBears`, `saveExampleFigure` | The figures |

## Native MATLAB sampling

Both scripts write out the log posterior explicitly and sample it with
Hamiltonian Monte Carlo (`hmcSampler`). No Stan installation is needed.

### `MatlabOnly.m`: a single circular regression

[`MatlabOnly.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/MatlabOnly.m)
fits `mu ~ x` and `kappa ~ x` to 21 headings defined in the script. The
predictor is centred, gradients are finite differences, and four chains
of 2,000 draws are drawn one tuned sampler at a time. It prints a
summary table (mean, SD, R-hat, ESS and a 95% HDI per parameter) and the
acceptance ratio of each chain, then draws trace plots and the
predicted mean direction against `x`. Its local functions are:

| Function | Use |
| --- | --- |
| `vonMisesLogPosterior(params, data)` | Log posterior and its finite-difference gradient, the target passed to `hmcSampler` |
| `log_besseli0_stable(x)` | Stable `log(I0(x))` |
| `mcmcSummaries(sampleArray)` | Mean, SD, R-hat, ESS and HDI per parameter from a draws × parameters × chains array |
| `estimateESS(x)`, `highestDensityInterval(x, credMass)` | ESS from autocorrelations, and the shortest interval |

### `CircularDatasetStructures.m`: effects on direction, concentration and individuals

[`CircularDatasetStructures.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/CircularDatasetStructures.m)
works through simulated datasets that show a shift in mean direction, a
change in direction between conditions, a change in concentration,
correlated and uncorrelated individual differences, variable individuals,
and a heading-change comparison. It reads the
[CSV files](https://github.com/jgraving/unwrap/tree/main/Matlab/circular_datasets) that
[`docs/Export Circular Datasets.R`](https://github.com/jgraving/unwrap/blob/main/docs/Export%20Circular%20Datasets.R)
exports so that every language fits identical data. Gradients are
analytic, model comparison uses PSIS-LOO with exact refits for
observations with Pareto `k > 0.7`, and R-hat is reported before and
after unwrapping circular parameters.

The script finds its data and helpers from its own location, so run it as
is. Two variables change its behaviour if set before it runs:

```matlab
quickTest = true;     % short chains (200 warm-up, 200 draws) to check that it runs
saveFigures = true;   % write PNGs to Matlab/figures_circular/
run('Matlab/CircularDatasetStructures.m')
```

Short test chains only check that the code runs. They are not long
enough to judge convergence or support conclusions.

## Helper functions

`CircularDatasetStructures.m` adds the
[folder of helper functions](https://github.com/jgraving/unwrap/tree/main/Matlab/unwrap_functions) to the path. Add it
yourself to use the helpers elsewhere:

```matlab
addpath('Matlab/unwrap_functions')
```

### Building and fitting models

A model is a struct that holds the data, design matrices and priors.
`fitUnwrapModel` samples it and returns a fit struct.

| Function | Use |
| --- | --- |
| `makeModel(Y, Name, Value, ...)` | General model: `mu = Xmu*b_mu + Zb*b_i` (identity link) and `kappa = softplus(Xk*b_kappa + individual effects)`. Name-value pairs set the fields below |
| `makeIndividualModel(y, ID, Name, Value, ...)` | Multilevel model with a population mean direction, a von Mises bias per individual, and individual effects on `kappa`. Options: `x`, `muTreatment`, `kappaTreatment`, `beta0Prior`, `kappaPrior`, `sdScale`, `betaiKappa` (`NaN` to estimate the concentration of the biases) |
| `fitUnwrapModel(m, opts, name)` | Run `opts.numChains` chains of `hmcSampler` with dual-averaging step-size tuning, checking the analytic gradient once. Returns a struct with `chains`, `pooled` draws, named `draws`, `names`, `isCirc` and `acceptance` |
| `indexModel(m)` | Add parameter counts and indices to a model struct (called by `fitUnwrapModel`) |
| `unwrapLogPosterior(theta, m)` | Log posterior and analytic gradient |
| `unwrapLogLik(theta, m)`, `pointwiseLogLik(th, m)` | Pointwise log-likelihood for one parameter vector, or a draws × observations matrix for many |
| `priorLogPdf(x, pr)` | Prior log density and gradient. `pr = [1 mean sd]` is Normal, `[2 mu kappa]` is von Mises |
| `randomEffects(theta, m)` | Individual effects on `kappa` from the non-centred parameters |
| `derivedDraws(th, m)` | Named draws on the scale brms reports, with a flag for circular parameters |
| `subsetModel(m, keep)`, `setY(m, y)` | Drop observations (for exact LOO refits) or replace the response |
| `readData(dataDir, file)` | Read a CSV dataset, with individual IDs as numbers |

`makeModel` fields: `Xmu`, `muNames`, `muPrior` (one `[type a b]` row per
column of `Xmu`), `Xk`, `kNames`, `kPrior` (one `[mean sd]` row per
column of `Xk`, Normal on the pre-softplus scale), `Zb` and `bNames` for
individual direction biases, `groups` and `skmPrior` for the von Mises
priors on those biases, and `g`, `Zr`, `reNames`, `sdScale` for
individual effects on `kappa`.

```matlab
opts = struct('numChains', 4, 'numSamples', 1000, 'burnin', 1000, ...
              'targetAccept', 0.65, 'reloo', true, 'maxRefits', 10);
m = makeModel(y, ...
    'Xmu', ones(numel(y), 1), 'muNames', {'b_Intercept'}, 'muPrior', [1 0 2*pi], ...
    'Xk', ones(numel(y), 1), 'kNames', {'b_kappa_Intercept'}, 'kPrior', [3 3]);
fit = fitUnwrapModel(m, opts, 'intercept_only');
printSummary(fit);
```

### Summaries and model comparison

| Function | Use |
| --- | --- |
| `printSummary(fit, show)` | Table of mean, SD, 2.5% and 97.5% quantiles, R-hat (after and before unwrapping circular parameters) and ESS |
| `getDraw(fit, name)` | Draws of one named parameter |
| `rhatClassic(X)` | Classic R-hat of a draws × chains matrix |
| `estimateESS(x)` | ESS of a draws × 1 × chains array |
| `looUnwrap(fit, opts)` | PSIS-LOO, refitting without each observation with `k > 0.7` when `opts.reloo` is true and there are at most `opts.maxRefits` of them |
| `psisLoo(LL)` | Pointwise ELPD and Pareto `k` from a draws × observations log-likelihood matrix |
| `gpdFit(x)`, `gpdQuantile(p, k, sigma)` | Generalised Pareto fit and quantiles used by `psisLoo` |
| `looCompare(names, los)` | Table of ELPD differences from the best model, like `loo_compare` |
| `elpdDiff(l1, l2)`, `seDiff(l1, l2)` | ELPD difference of two LOO results as text, and its standard error |

The docs report 90% HDIs. `printSummary` and `MatlabOnly.m` print 95%
intervals, so compute 90% intervals from the draws (`getDraw`) when you
report results.

### Circular statistics

| Function | Use |
| --- | --- |
| `wrapPi(x)` | Wrap to `(-pi, pi]` |
| `circMean(x)`, `circMedian(x)` | Circular mean and median |
| `unwrapCircular(x)` | Draws re-centred on their circular mean, so they have no jump at ±pi |
| `A1(k)` | Mean resultant length `I1(k)/I0(k)` of a von Mises distribution |
| `logBesselI0(k)` | Stable `log(I0(k))` |
| `softplus(x)`, `logistic(x)`, `logSumExp(x)` | Stable link and numeric helpers |
| `vTest(x, mu0)` | V-test for clustering around the direction `mu0` (normal approximation). Needs `normcdf` |

### Plots

The plots put zero at the top and run clockwise.

| Function | Use |
| --- | --- |
| `circBase(ax, refline)` | Circular axes, with an optional reference direction |
| `circPoints(ax, ang, colr)` | Data as stacked points in 5° bins outside the circle |
| `circArrow(ax, mu, rho, colr, lw)` | Mean vector of direction `mu` and length `rho` |
| `drawCloud(ax, mu, kappa)` | Posterior mean vectors as a cloud of up to 1,000 draws |
| `vertHist(ax, x, ttl, lims, colr, refval)` | Histogram on a vertical axis with a reference line |
| `plotTreatment`, `plotIndividuals`, `plotHeadingChange` | Composite figures for the treatment, individual-differences and heading-change sections |
| `saveFig(doSave, figDir, name)` | Save the current figure as a 150 dpi PNG when `doSave` is true |
| `hex2rgb(h)` | Hex colour to an RGB triplet |

## MATLAB with Stan: `UnwrapStan.m`

[`UnwrapStan.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/UnwrapStan.m)
fits the same 21-heading regression as `MatlabOnly.m` through
[MatlabStan](https://github.com/brian-lau/MatlabStan), using Stan code
generated by brms for the `unwrap_von_mises` family. Before running it:

1. Install MatlabStan,
   [MatlabProcessManager](https://github.com/brian-lau/MatlabProcessManager)
   and CmdStan.
2. Set your CmdStan path in MatlabStan's `stan_home.m`, and your CmdStan
   version in `StanModel.m`, as described in
   [`Matlab/ReadmeMATLAB.txt`](https://github.com/jgraving/unwrap/blob/main/Matlab/ReadmeMATLAB.txt).
3. Change the `stan_home` argument of the `stan(...)` call in
   `UnwrapStan.m`, which points at one specific local installation.

MatlabStan has no tools for circular parameters, so unwrap the mean
direction draws (for example with `unwrapCircular`) before reading R-hat
or plotting chains.

## GNU Octave

The [three studies](#three-studies-without-a-toolbox) run as they are in
[GNU Octave](https://octave.org) 7 or newer, without packages. The other scripts do not run in Octave, because
it has no `hmcSampler`, `readtable`, `table`, `compose` or `tiledlayout`, and
MatlabStan is written for MATLAB. Of their helper functions, `makeModel`,
`unwrapLogPosterior`, `pointwiseLogLik`, `psisLoo` and the circular
statistics work in Octave, and `makeIndividualModel` does not (it uses
`compose`).
