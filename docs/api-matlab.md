# MATLAB guide

The MATLAB code in
[`Matlab/`](https://github.com/jgraving/unwrap/tree/main/Matlab) fits the
same circular models as the Python and R examples: a von Mises likelihood
with the identity link for the mean direction (the likelihood is periodic,
so no wrapping link is needed) and the softplus link for the concentration.
It needs no toolbox, no Python, no R and no Stan, and also runs in the free
[GNU Octave](https://octave.org).

[Download the repository](https://github.com/jgraving/unwrap/archive/refs/heads/main.zip),
open a script in its folder `Matlab` and run it.

| You want to | Start with |
| --- | --- |
| Analyze your own headings, with or without a treatment and repeated measurements | [`AnalyzeYourData.m`](#analyze-your-own-headings) |
| Find the model that replaces a CircStat test | [If you use CircStat](#if-you-use-circstat) |
| See a complete analysis of real data | [Five studies](#five-studies) |
| Use other predictors, such as a distance or a temperature | [Build a model from your own predictors](#build-a-model-from-your-own-predictors) |

We test the code in GNU Octave. We have not yet run it in MATLAB
([issue 783](https://github.com/jgraving/unwrap/issues/783)): if you do, please
tell us there how it went.

## Analyze your own headings

[`AnalyzeYourData.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/AnalyzeYourData.m)
estimates the mean direction and the concentration, how both change with a
treatment, and how much individuals differ. Put your headings in a CSV file with
one row per heading:

```text
heading,individual,treatment
12.5,beetle1,control
48.0,beetle1,dark
```

Change the settings at the top of the script, and run it:

```matlab
settings.dataFile = 'my_headings.csv';
settings.units = 'degrees';                  % or 'radians'
settings.columns.heading = 'heading';
settings.columns.individual = 'individual';  % '' if every animal has one heading
settings.columns.treatment = 'treatment';    % '' if there is no treatment
settings.columns.control = 'control';        % value of that column for the control
```

The script

1. reads and checks the table (`headingData`),
2. fits a model in which the treatment can change the direction and the
   concentration, and three models that leave one or both effects out
   (`headingModel`, where the priors are listed),
3. checks the convergence of every fit, and warns if a fit cannot be used,
4. prints the estimates with 90% HDIs (`headingEstimates`),
5. simulates headings from the model and compares how closely they agree with
   how closely yours do, within and between individuals,
6. compares the models by how well they predict single headings, and whole
   individuals, that are left out, and
7. draws the headings with the fitted direction and distribution.

As it is, the script analyzes simulated headings of five individuals, in which
the treatment caused the animals to rotate by 30° clockwise and did not change their
concentration:

| Parameter | Control | Treatment | Change |
| --- | --- | --- | --- |
| Mean direction | 351° [329°, 15°] | 38° [0°, 79°] | +46° [+1°, +94°] |
| Within-individual concentration | 3.3 [1.9, 4.9] | 5.0 [2.6, 7.1] | 1.6 [0.1, 3.2] |
| Between-individual concentration | 4.7 [1.8, 7.7] | 2.7 [0.0, 4.7] | −2.0 [−5.0, 1.3] |

The true rotation is inside its interval, which is wide because there are only five
individuals. The concentration seems to increase, although it did not in the
simulation: a 90% interval misses the true value in one of ten cases, and this
one ends close to zero. The comparison does not support the increase: a model
without it predicts the headings about equally well (a difference in ELPD of
1.0 ± 2.4), while a model without the rotation predicts them much worse (62 ± 8).

Leaving out whole individuals gives the same order (1.3 ± 1.8 and 59 ± 26). Its
standard errors are large and themselves uncertain with five individuals, and
the scores of three individuals are less reliable (Pareto k up to 0.81).
In the predictive checks, the headings within each condition and the directions of
the individuals agree about as closely as the model predicts.

The script took 72 minutes in Octave, 14 of them for leaving out whole
individuals. Every fit had no divergences and a largest R-hat of 1.003.

## If you use CircStat

The [CircStat toolbox](https://github.com/circstat/circstat-matlab) tests one
hypothesis at a time. A model answers the same questions with estimates and
intervals, and can include repeated measurements of the same animal.
[`ClassicalTests.m`](#classicaltestsm-every-common-test-with-its-model) shows
each test beside its model on simulated headings. For your own data, find the test
that you use now, and start from the script beside it:

| In CircStat | Question | Script |
| --- | --- | --- |
| `circ_mean`, `circ_confmean`, `circ_kappa` | What is the mean direction, and how concentrated are the headings? | [`AnalyzeYourData.m`](#analyze-your-own-headings) |
| `circ_wwtest`, `circ_ktest` | Do two treatments differ in mean direction, or in concentration? | [`AnalyzeYourData.m`](#analyze-your-own-headings), also for individuals that were measured several times |
| `circ_rtest` on one mean direction per animal | Do animals agree on a direction? | [`AnalyzeYourData.m`](#analyze-your-own-headings), the between-individual concentration |
| `circ_vtest`, `circ_mtest` | Do the headings point in an expected direction? | [`ClassicalTests.m`](#classicaltestsm-every-common-test-with-its-model), example 2 |
| `circ_corrcl` | Does the heading change with a continuous variable? | [`PeriwinkleRegression.m`](#periwinkleregressionm-a-heading-and-a-continuous-predictor) |
| `circ_corrcc` | Does the heading follow another direction? | [`ClassicalTests.m`](#classicaltestsm-every-common-test-with-its-model), example 8 |
| `circ_rtest` on doubled angles, `circ_raotest` | Is there more than one direction? | [`ClassicalTests.m`](#classicaltestsm-every-common-test-with-its-model), example 9 |
| `circ_rtest` on times of day | At what time do events happen? | [`BearActivity.m`](#bearactivitym-events-over-the-day), also for more than one peak per day |

[Coming from classical circular tests](classical-tests.md) explains which part
of a model answers the question of each test.

### `ClassicalTests.m`: every common test with its model

[`ClassicalTests.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/ClassicalTests.m)
goes through nine simulated experiments. For each one it runs the classical test,
fits the model that answers the same question, and prints the results of both.
The headings are the same as in the [Python](notebooks/classical_tests.ipynb) and
[R](notebooks_r/classical_tests.ipynb) pages, which explain every example. The
tests are [functions of their own](#classical-tests), so you do not need CircStat
to run the script.

The estimates agree with those of the Python and R pages:

| Example | Estimate (90% HDI) | MATLAB code, run in Octave | Python | R |
| --- | --- | --- | --- | --- |
| One group | Mean direction | 59° (39° to 78°) | 59° (40° to 78°) | 58° (40° to 79°) |
| Two groups that differ in direction | Difference in direction | 59° (43° to 76°) | 59° (42° to 74°) | 60° (42° to 76°) |
| Two groups that differ in concentration | Difference in $\kappa$ | 2.04 (0.61 to 3.30) | 2.05 (0.73 to 3.38) | 2.08 (0.80 to 3.46) |
| 12 individuals | Within-individual concentration | 4.14 (3.34 to 5.04) | 4.15 (3.31 to 5.02) | 4.15 (3.24 to 4.97) |
| Continuous predictor | Change per unit of $x$ | 65° (50° to 82°) | 65° (49° to 81°) | 65° (49° to 82°) |
| Two directions | Angle between them | 178° (169° to 187°) | 178° (168° to 186°) | 178° (169° to 187°) |

The script takes about 10 minutes in GNU Octave with the full number of draws.

## What is covered

| Part of the workflow | In MATLAB | In Python and R |
| --- | --- | --- |
| Predictors of the mean direction and of the concentration | Yes | Yes |
| Differences between individuals in direction, concentration and response to a treatment | Yes | Yes |
| Von Mises–uniform mixtures | Yes, written out for the [bats](#bathomingm-directed-steps-and-steps-in-any-direction) | Yes |
| Mixtures of two directions | Yes, written out for [one group of headings](#classicaltestsm-every-common-test-with-its-model) and for the [locusts](#locustdecisionm-one-direction-or-two) | Yes |
| Headings of a group with its direction integrated out | No | Yes, [zebras](notebooks/zebra_group_escape.ipynb) |
| Convergence on the circle, with the values of ArviZ | Yes | Yes |
| Comparison of models by leaving out single headings | Yes | Yes |
| Comparison of models by leaving out whole individuals | Yes, for models of `headingModel` and `makeIndividualModel`. Not for mixtures | Yes |
| Predictive checks | Yes, of any summary of the headings | Yes |
| Preparing tracks: steps of equal length, directions to a goal or to neighbors | No. The bat and locust scripts use tables of steps made in Python | Yes |

The studies of [locust marching](notebooks/locust_marching.ipynb) and
[zebras](notebooks/zebra_group_escape.ipynb) have no MATLAB version.

## Five studies

Each script fits the same model to the same data as the Python and R versions
of the example. It reads or downloads the data, draws four chains, checks their
convergence, prints the estimates and draws a figure. Set these variables first
if you like, for these scripts and for `AnalyzeYourData.m`:

```matlab
quickTest = true;     % short chains, only to check that the script runs
saveFigures = true;   % write the figure to Matlab/figures_circular/
run('Matlab/PeriwinkleRegression.m')
```

Test chains are too short to pass the convergence check, so expect its warning.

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

### `BatHoming.m`: directed steps and steps in any direction

[`BatHoming.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/BatHoming.m)
fits the mixture model of the
[bat example](notebooks/bat_homing.ipynb): do bats fly less precisely toward
their goal when their senses are disturbed, or is less of the flight directed?
Each step is either directed, with a bearing from a von Mises distribution, or
has any bearing, and the mixture weight is the share of directed steps. The
script downloads the [table of 13,573 steps](https://github.com/jgraving/unwrap-data/blob/main/bat_homing/bat_homing_steps.csv)
that the Python example makes from the tracks of 67 bats. The full run took 50
minutes in Octave, with no divergences and a largest R-hat of 1.007. Posterior
means and 90% HDIs for a typical bat:

| Parameter | Octave | Python |
| --- | --- | --- |
| Concentration, control | 3.81 [3.31, 4.31] | 3.79 [3.25, 4.28] |
| Concentration, eye cover | 2.87 [2.14, 3.62] | 2.86 [2.11, 3.61] |
| Concentration, + magnet | 3.20 [2.48, 3.90] | 3.20 [2.44, 3.92] |
| Concentration, + anosmia | 2.32 [1.44, 3.13] | 2.32 [1.52, 3.16] |
| Mixture weight, control | 0.96 [0.94, 0.98] | 0.96 [0.94, 0.98] |
| Mixture weight, + anosmia | 0.98 [0.95, 1.00] | 0.98 [0.95, 1.00] |

### `LocustDecision.m`: one direction or two

[`LocustDecision.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/LocustDecision.m)
fits the two models of the
[locust decision example](notebooks/locust_decision.ipynb): between two virtual
groups that march forward, does each locust keep to one direction, or switch
between two? In the second model, each step goes in one of two directions, and the
mixture weight is the share of steps in the first. The script downloads the
[table of 2,383 steps](https://github.com/jgraving/unwrap-data/blob/main/locust_decision/locust_decision_steps.csv)
of 51 locusts that the Python example makes from the tracks, compares the models,
and checks whether locusts simulated from each model walk straight ahead as often
as the real ones.

The full run took 42 minutes in Octave, with no divergences and a largest R-hat of
1.005. The model with two directions predicts single steps better, by 142 ± 18 in
ELPD, as in Python. One of the 2,383 steps has a Pareto k above 0.7 (0.92), too few to
matter for this difference. Of the real steps, 21% are within 45° of straight ahead.
The model with two directions predicts 16% to 23%, and the model with one direction
32% to 45%. Posterior means and 90% HDIs for the two directions:

| Parameter | Octave | Python |
| --- | --- | --- |
| Mean direction 1 | −87° [−93°, −82°] | −87° [−93°, −82°] |
| Mean direction 2 | 80° [73°, 87°] | 80° [73°, 87°] |
| Between-individual concentration, direction 1 | 22.6 [11.1, 33.7] | 22.5 [11.4, 32.9] |
| Between-individual concentration, direction 2 | 10.7 [7.2, 14.6] | 10.7 [7.1, 14.4] |
| Within-individual concentration, direction 1 | 2.32 [1.75, 2.91] | 2.33 [1.78, 2.94] |
| Within-individual concentration, direction 2 | 1.94 [1.50, 2.42] | 1.94 [1.46, 2.39] |
| Mixture weight of direction 1 | 0.46 [0.35, 0.58] | 0.46 [0.35, 0.57] |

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

## Build a model from your own predictors

`makeModel` builds a regression from two matrices with one column per
predictor: `Xmu` for the mean direction and `Xk` for the concentration.
[`MatlabOnly.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/MatlabOnly.m)
is the smallest complete example, and plots the predicted direction.

```matlab
addpath('Matlab/unwrap_functions')
X = [ones(numel(y), 1), x - mean(x)];           % y in radians
m = makeModel(y, ...
    'Xmu', X, 'muNames', {'b_Intercept', 'b_x'}, ...
    'muPrior', [2 0 1e-16; 1 0 pi/2], ...       % uniform on the circle; Normal(0, pi/2)
    'Xk', X, 'kNames', {'b_kappa_Intercept', 'b_kappa_x'}, ...
    'kPrior', [3 3; 0 1]);                      % Normal, before the softplus
opts = struct('numChains', 4, 'numWarmup', 1000, 'numSamples', 1000, 'targetAccept', 0.8);
fit = fitUnwrapModel(m, opts, 'my model');      % warns if the chains have not converged
printSummary(fit);
slope = getDraw(fit, 'b_x');                    % posterior draws
```

A row `[1 mean sd]` of `muPrior` is a Normal prior and `[2 mean kappa]` a von
Mises prior. For individuals that were measured several times, use
`makeIndividualModel`, which adds a direction and a concentration per
individual. To compare two models, pass `looUnwrap(fit, opts)` of each to
`looCompare`, with `opts.reloo = true` and `opts.maxRefits = 10` to refit without
the headings for which the approximation is unreliable (Pareto k above 0.7).

For any other model, write a function that returns its log posterior and
gradient, as `periwinkleLogPosterior` does, and pass it to `sampleNUTS`. Check
the gradient against finite differences before you use it.

### Simulated datasets

[`CircularDatasetStructures.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/CircularDatasetStructures.m)
works through eight simulated datasets with known parameters: an expected
direction, a change in direction, a change in concentration, individuals that
agree, do not agree or vary, and individual responses to a treatment. It fits and
compares models for each. The full script took 1 hour and 40 minutes in Octave.
None of its 17 models had divergences, and the largest R-hat was 1.005. Of the
three fits that leave-one-out cross-validation repeated without one heading, one
had a single divergence. The comparisons agree with those that the earlier
version of the script made with MATLAB's `hmcSampler`: for the individual
responses to a treatment, the model with changes in direction and concentration
is ahead of the one with only a change in concentration by 61.4 ± 8.3 in ELPD
(61.9 ± 8.3 before).

## Functions

They are in one
[folder](https://github.com/jgraving/unwrap/tree/main/Matlab/unwrap_functions),
with one file per function. All angles are in radians unless a name or argument
says degrees. `help` followed by the name of a function describes it.

### Data

| Function | Use |
| --- | --- |
| `readData(dataFile)` | Read a CSV file into a struct with one field per column |
| `headingData(dataFile, columns, units)` | Read and check a table of headings, individuals and a treatment |
| `beetleData`, `bearData`, `batData`, `locustData`, `fetchStudyData` | Read the data of the studies, and download them if a file is missing |

### Models

| Function | Use |
| --- | --- |
| `headingModel(d, effect)` | Model of the output of `headingData`. `effect` is what the treatment can change: `'none'`, `'direction'`, `'concentration'` or `'both'` |
| `makeModel(Y, Name, Value, ...)` | Regression with your own predictors |
| `makeIndividualModel(y, ID, Name, Value, ...)` | Multilevel model with a population mean direction, a direction and a concentration per individual, and an optional treatment `x`. Options: `muTreatment`, `kappaTreatment`, `beta0Prior`, `kappaPrior`, `kappaMuPrior`, `sdScale`, `betaiKappa` |
| `setY(m, y)`, `subsetModel(m, keep)` | The same model for other headings, or for some of the headings |
| `unwrapLogPosterior(theta, m)`, `pointwiseLogLik(th, m)` | Log posterior with its gradient, and the log-likelihood of every heading for every draw |
| `periwinkleLogPosterior`, `beetleLogPosterior`, `batLogPosterior`, `bearLogPosterior` | The models of the studies, written out with their priors |
| `mixtureLogPosterior(theta, y)`, `mixtureLogLik(draws, y)` | A mixture of two directions, for one group of headings |
| `directionsLogPosterior(theta, d, K)` | Individuals with one direction (`K = 1`) or two (`K = 2`), written out with its priors |

### Sampling and convergence

| Function | Use |
| --- | --- |
| `fitUnwrapModel(m, opts, name)` | Sample a model of `makeModel`, `makeIndividualModel` or `headingModel`, and check its convergence |
| `sampleNUTS(logPosterior, start, opts)` | No-U-Turn Sampler for any log posterior that returns its value and gradient. `start` is a parameters × chains matrix, and `opts` has the fields `numWarmup`, `numSamples`, `targetAccept`, `maxDepth` and `isDirection` |
| `checkConvergence(draws, stats, isDirection)` | R-hat, bulk and tail ESS of every parameter, on the circle for directions, with a warning if the chains have not converged |
| `rankRhat(x)`, `effectiveSampleSize(x, kind)` | Rank-normalized split R-hat and bulk, tail or mean ESS of a draws × chains matrix. The values equal those of ArviZ |
| `circularRhat(x)`, `circularESS(x, kind)` | The same for a direction. The values equal those of [`circular_rhat` and `circular_ess`](reference/python/diagnostics.md) in Python |

### Results

| Function | Use |
| --- | --- |
| `getDraw(fit, name)` | Draws of one named parameter |
| `headingEstimates(fit, d)` | Directions, concentrations and their changes, from a fit of `headingModel` |
| `printEstimates(rows)` | Table of posterior means and 90% HDIs of numbers, directions, rotations and times of day |
| `printSummary(fit, show)` | Table of every parameter with 95% quantile intervals, R-hat and ESS |
| `shortestInterval(x, mass)`, `drawQuantiles(x, p)` | Highest density interval, and quantiles, of draws |
| `looUnwrap(fit, opts)`, `psisLoo(LL)` | Leave-one-out cross-validation with Pareto-smoothed importance sampling |
| `looGroups(fit, opts)`, `groupLogLik(th, m)` | Cross-validation that leaves out whole individuals, and the log-likelihood of all headings of each individual with its own direction and concentration integrated out. The values equal those of [`group_marginal_log_likelihood`](reference/python/loo.md) in Python |
| `looCompare(names, los)`, `elpdDiff(l1, l2)`, `seDiff(l1, l2)` | Comparison of models |

### Checks of the model

| Function | Use |
| --- | --- |
| `simulateHeadings(fit, newIndividuals)` | Headings simulated from a fit of `fitUnwrapModel`, for the same individuals or for new ones |
| `predictiveCheck(y, yRep, cellNames, cellOf, Name, Value, ...)` | Compare a summary of the headings with that of simulated headings, for each condition. Options: `statistic` (`'resultantLength'`, `'meanDirection'` or a function), `group` and `label` |
| `sortDirections(chains, J, K)`, `simulateDirections(draws, names, d, newIndividuals)` | Put the two directions of `directionsLogPosterior` in the same order in every draw, and simulate headings from them |
| `randVonMises(mu, kappa)` | Random angles from von Mises distributions |

### Circular statistics

| Function | Use |
| --- | --- |
| `wrapPi(x)` | Wrap to `(-pi, pi]` |
| `circMean(x)`, `circMedian(x)` | Circular mean and median |
| `unwrapCircular(x)` | Draws re-centred on their circular mean, so they have no jump at ±pi |
| `A1(k)` | Mean resultant length of a von Mises distribution |
| `softplus(x)`, `logistic(x)`, `logBesselI0(k)`, `logSumExp(x)` | Stable link and numeric helpers |
| `sectorProbability(mu, kappa, halfWidth)` | Probability of a heading within `halfWidth` of 0 |

### Classical tests

All of them return the test statistic and the p-value. The names in parentheses are
the functions of CircStat.

| Function | Use |
| --- | --- |
| `rayleighTest(y)` (`circ_rtest`), `vTest(y, mu0)` (`circ_vtest`) | Uniform headings, against any direction or an expected direction `mu0` |
| `meanDirectionInterval(y, level)` (`circ_confmean`, `circ_mtest`) | Mean direction with its confidence interval |
| `watsonWilliamsTest(a, b)` (`circ_wwtest`) | Mean directions of two groups |
| `wallraffTest(a, b)` | Dispersion of two groups |
| `watsonU2Test(a, b)` | Any difference between two groups |
| `hotellingTest(vectors)` | Mean vectors of individuals, or their paired differences, against zero |
| `circularLinearCorrelation(y, x)` (`circ_corrcl`), `circularCircularCorrelation(a, b)` (`circ_corrcc`) | Correlation of a direction with a number, or with another direction |
| `raoSpacingTest(y)` (`circ_raotest`) | Uniform headings, against any number of directions |
| `printTests(rows)` | Table of test results |

### Plots

The plots put zero at the top and run clockwise.

| Function | Use |
| --- | --- |
| `plotHeadings(d, post)` | Headings, individuals and the fitted direction and distribution, one ring per condition |
| `panel`, `circBase`, `circPoints`, `circArrow`, `drawCloud`, `vertHist` | Panels of a figure, circular axes, stacked points, mean vectors, posterior mean vectors, and a histogram of draws |
| `saveExampleFigure(fig, figDir, name)` | Save a figure as PNG and PDF |

## MATLAB with Stan: `UnwrapStan.m`

[`UnwrapStan.m`](https://github.com/jgraving/unwrap/blob/main/Matlab/UnwrapStan.m)
fits the same 21-heading regression as
[`MatlabOnly.m`](#build-a-model-from-your-own-predictors) through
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

Every script except `UnwrapStan.m` runs as it is in GNU Octave 7 or newer,
without packages. The figures need a display: without one, Octave draws them with
gnuplot, which misplaces labels.

The [tests](https://github.com/jgraving/unwrap/blob/main/Matlab/tests/runTests.m)
run in Octave when the code changes. To run them yourself, in MATLAB or in Octave:

```matlab
run('Matlab/tests/runTests.m')
```

They compare the gradients with finite differences, the diagnostics and the
leave-one-out scores with ArviZ, and the sampler with a known posterior.
