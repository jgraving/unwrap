# Probability of heading toward a target

A fitted model reports a mean direction $\mu$ and a concentration
$\kappa$. A value of $\kappa$ is hard to interpret on its own. The
probability that an animal heads within a few degrees of a target, such as
its nest, a food source or a release bearing, is easier to interpret and to
report. This page calculates that probability from the two parameters.
It follows the [visual guide to circular regression](regression-basics.md),
and the same calculation appears when you
[report an analysis](reporting.md).

The question throughout is this. With a target at a fixed direction, what
is the probability that a heading falls within a window around it, for
example within 5° on either side?

The probability refers to one heading, so its meaning depends on what one
heading is in the data. If headings were recorded at equal time intervals,
it is the expected fraction of time spent heading toward the target. If
tracks were resampled at a fixed step length, each heading is one step of
movement, and it is the expected fraction of steps (see
[Rediscretizing trajectories](rediscretization.md)).

<!-- Interactive figure (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="window"></div>

An animal can aim precisely and still miss: a small bias in $\mu$ moves
the peak off the target. It can also aim at the target on average and
rarely hit it, because a low $\kappa$ spreads its headings around the
circle. The probability depends on both parameters together.

## Get the scripts

Every number on this page comes from one short script, in [Python](assets/heading-examples/heading_examples.py)
or [R](assets/heading-examples/heading_examples.R). Both scripts read the
[exported data](https://github.com/jgraving/unwrap/tree/ee333f577fa5cb3350d242963b694b5ad10d3bb6/Matlab/circular_datasets),
summarize the observations, and calculate predictions from the known
simulation parameters. Neither script fits a model. Run your script from
the repository root.

=== "Python"

    ```bash
    python docs/assets/heading-examples/heading_examples.py
    ```

=== "R"

    ```bash
    Rscript --vanilla docs/assets/heading-examples/heading_examples.R
    ```

Python needs SciPy. The R script uses base R. A standalone copy downloads
the same CSVs at the pinned revision if the local files are absent.

## From the density to a probability

[![The density at zero is 1.245 per radian, but only 21.46% of headings fall in the shaded window. Four parameter settings and five paired birds show how the probability changes.](assets/heading-examples/heading_window.png)](assets/heading-examples/heading_window.png)

The von Mises density is a function over angles, normalized so that it
integrates to 1 around the circle. The probability of heading within a window
is the integral of the density over that window.

Hold the target $a$ fixed across conditions. Let $h$ denote the **half-width**
of the window. For a von Mises distribution with parameters $\mu,\kappa$,

$$
f(a)=\frac{\exp\{\kappa\cos(a-\mu)\}}{2\pi I_0(\kappa)},
\qquad
P(|\operatorname{wrap}(Y-a)|\leq h)=
\int_{-h}^{h} f(a+t)\,dt .
$$

Density is measured per radian and can exceed one. The integral is a
probability between zero and one. Use radians for both the limits and the
density. Integrating in offsets from the target also handles a window that
crosses ±180°. Under uniform headings the answer is always the fraction
of the circle covered, here $10/360=2.78\%$.

### Try a different target

Save your chosen script beside your working file. Move the target to 180°
and predict a heading from a distribution centered at 210°.

=== "Python"

    ```python
    from math import radians
    from heading_examples import prediction

    density, mass = prediction(radians(210), 3, target=radians(180), half=radians(5))
    print(density, mass)  # 0.438187... per radian, 0.076444... probability
    ```

=== "R"

    ```r
    source("heading_examples.R")
    prediction(rad(210), 3, target = rad(180), half = rad(5))
    # density 0.4381875, mass 0.0764438
    ```

Now move the target to 210°. The mass rises to 11.39% because the window
follows the mean. Keeping the target fixed asks about a destination.
Moving the target with the mean asks about consistency.

## Combine direction and concentration

Place the fixed target at 0°. Start from the control, then change one
parameter at a time and finally both together. The fourth row combines
two manipulations for teaching. It is an additional prediction using
specified parameters.

| Scenario | $\mu$ | $\kappa$ | Density at 0° per radian | Mass within ±5° |
| --- | ---: | ---: | ---: | ---: |
| Control | 0° | 3 | 0.655 | 11.39% |
| Turn only | 30° | 3 | 0.438 | 7.64% |
| More spread only | 0° | 0.5 | 0.247 | 4.30% |
| Both | 30° | 0.5 | 0.231 | 4.03% |

Turning by 30° costs 3.74 percentage points at high concentration and
only 0.28 points at low concentration. Adding the two separate changes
would give the wrong joint effect. Evaluate the entire distribution at
each setting. If a fraction $w$ of the observations is uniform, use
$(1-w)f(a)+w/(2\pi)$ for the density and $(1-w)p+w h/\pi$ for the
window probability. Both scripts accept the uniform fraction as
`uniform`, with default zero.

## Three simulated experiments

The same reading applies to data. These three simulated experiments each
change one thing: a bias, a turn, or a loss of concentration.

[![Ant homing, sandhopper turns and bee dance precision. Dots show simulated bearings. An open red arrow marks the fitted mean vector.](assets/heading-examples/Interpretability-Population.png)](assets/heading-examples/Interpretability-Population.png)

Each circle shows 20 headings. Zero is at the top and angles increase
clockwise. Arrow direction gives the mean bearing. A longer arrow means
greater consistency. The shading and red arrows approximate the original
posterior plots. Compare those summaries with the known generating values.

| Experiment | What changed in the simulation? | What to check in the observations |
| --- | --- | --- |
| Ant | The true mean is 15° counterclockwise from home, with $\kappa=10$. | The 20 headings have a circular mean of −13.0°. Strong orientation can coexist with a bias. |
| Sandhopper | The mean turns from 180° to 210° at $\kappa=3$. | The two sample means are 179.4° and −151.4°. Wrap the difference to recover a clockwise turn of 29.2°. |
| Bee | The mean stays at 0° while $\kappa$ falls from 3 to 0.5. | The sample mean resultant length drops from 0.85 to 0.55. A change in spread can occur without a turn. |

A posterior probability about a parameter answers a different question
from a prediction about one new heading. For example, 99.9% of the
archived ant mean-direction estimates lie counterclockwise of home.
With the generating mean of −15° and $\kappa=10$, the probability of one
new heading within 5° of home is **15.40%**.

## Keep the five birds paired

[![Each column follows one simulated bird from control to treatment. Individual headings can shift in different directions even with a clockwise population turn.](assets/heading-examples/Interpretability-Individuals.png)](assets/heading-examples/Interpretability-Individuals.png)

Each of five birds has 20 observations **per condition**. The red dots
in panel b show the five true mean headings in the control and treatment
groups. Both sets were drawn with the same concentration $\kappa_\mu=4$,
around 0° and 30° respectively. This describes how closely the birds agree
within each condition. It does not measure the correlation between conditions.

In the exported truth table, `mu_delta` is the treated direction in degrees.
For bird 1 the control mean is −12.58° and the treated mean is 10.54°.
Subtract the first from the second and wrap to obtain the bird's 23.13°
clockwise turn using unrounded values. Use the two headings directly for
the window probabilities below. The observations in the other CSVs are
already in radians.

| Bird | Control mass | Treatment mass |
| --- | ---: | ---: |
| 1 | 7.09% | 7.16% |
| 2 | 12.26% | 1.02% |
| 3 | 13.45% | 0.27% |
| 4 | 11.04% | 8.16% |
| 5 | 13.35% | 0.25% |
| **Equal-weight mean** | **11.44%** | **3.37%** |

For a bird chosen uniformly from these five, the change is **−8.06
percentage points** using unrounded probabilities. Bird 1 hardly changes.
Bird 3 has little chance of heading toward 0° after treatment. Replacing
all five birds with a single average bird would lose that distinction.

### Use a fitted model

In a [multilevel model](math/glmms.md), keep the direction and
concentration parameters from the **same posterior draw**. For bird $i$
and treatment indicator $x$, include the intercepts, slopes and individual
offsets in both equations.

$$
\begin{aligned}
\mu_i(x)&=(\beta_0+b_{0i})+(\beta_1+b_{1i})x,\\
\kappa_i(x)&=\operatorname{softplus}\big((\alpha_0+u_{0i})+
(\alpha_1+u_{1i})x\big).
\end{aligned}
$$

The scripts' `paired_predictions` function takes one row per bird, with
the four sums in order, at one draw. The function applies softplus to the
complete concentration predictor, calculates both conditions and returns
their densities, probabilities and paired probability change.

For example, start with the same 30° turn and decrease in concentration
as in the fourth row above. Now suppose 20% of treated headings are
uniformly distributed. The last two inputs give the uniform fractions
in the control and treatment. Use the inverse of softplus to choose
predictors that yield exactly $\kappa=3$ and $\kappa=0.5$.

=== "Python"

    ```python
    from math import expm1, log, radians
    from heading_examples import paired_predictions

    eta0 = log(expm1(3))
    slope = log(expm1(0.5)) - eta0
    rows = [(0, radians(30), eta0, slope, 0, 0.2)]
    d0, p0, d1, p1, change = paired_predictions(rows)
    print(p0, p1, change)
    ```

=== "R"

    ```r
    source("heading_examples.R")
    eta0 <- log(expm1(3))
    rows <- data.frame(mu0 = 0, turn = rad(30), eta0 = eta0,
                       slope = log(expm1(0.5)) - eta0,
                       uniform_control = 0, uniform_treatment = 0.2)
    print(paired_predictions(rows)[c(2, 4, 5)])
    ```

With this extra source of variation the treatment probability falls from
4.03% to 3.78%. Compared with the control probability of 11.39%, the
combined change is **−7.61 percentage points**. These are hypothetical
settings. For posterior predictions, repeat this calculation over draws
from the fitted model.

- For the **observed birds**, average their probabilities within each draw. To predict an observation sampled in proportion to effort, weight birds by that sampling scheme instead.
- For a **new bird**, integrate over the joint distribution of individual effects at each draw. Reuse the same simulated bird for both conditions. Setting all offsets to zero describes a bird at the population predictors.
- Average the draw-specific densities or masses for a posterior predictive estimate. Summarize the distribution of paired changes for an interval on the effect. Keep any condition-dependent mixture weights paired with the other parameters.

## Read concentration on the probability scale

When the target follows the true mean, the expected mean resultant length
is $\rho=I_1(\kappa)/I_0(\kappa)$ and circular SD is
$\sqrt{-2\log\rho}$ radians. The two scripts evaluate the full sequence
of eleven reference concentrations.

| $\kappa$ | Expected length | Circular SD | Mass within ±5° of the mean |
| ---: | ---: | ---: | ---: |
| 0 | 0 | Unbounded | 2.78% |
| 0.1 | 0.050 | 140.3° | 3.06% |
| 0.3 | 0.148 | 111.9° | 3.67% |
| 0.5 | 0.242 | 96.4° | 4.30% |
| 1 | 0.446 | 72.8° | 5.96% |
| 3 | 0.810 | 37.2° | 11.39% |
| 5 | 0.893 | 27.2° | 15.04% |
| 10 | 0.949 | 18.6° | 21.46% |
| 30 | 0.983 | 10.6° | 36.58% |
| 50 | 0.990 | 8.1° | 46.17% |
| 100 | 0.995 | 5.7° | 61.64% |

Under uniformity there is no preferred direction. Any fixed 10° sector
has the same probability. At high concentration the expected length
changes very little even when the chance of hitting a narrow target
increases substantially.

## Sources and next steps

The [simulation report](https://github.com/jgraving/unwrap/blob/ee333f577fa5cb3350d242963b694b5ad10d3bb6/R/Circular-Dataset-Structures.pdf)
and [R source](https://github.com/jgraving/unwrap/blob/ee333f577fa5cb3350d242963b694b5ad10d3bb6/R/Circular%20Dataset%20Structures.Rmd)
contain the original fits. Posterior graphics above are reconstructions
of the archived plots. The numerical predictions in the tables use the
known simulation parameters. See [visual regression](regression-basics.md)
for partial pooling and [reporting an analysis](reporting.md) for a
sector prediction in the
[dung beetle light pollution study](../notebooks/beetle_light_pollution.ipynb).

