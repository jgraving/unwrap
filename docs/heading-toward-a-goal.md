# Probability of heading toward a goal

A fitted model gives a mean direction $\mu$ and a concentration $\kappa$.
Most biological questions need both at once. Does the animal reach its
nest? Is it drawn to the light? Does it follow its neighbours? An animal
can aim at the goal and still scatter widely. It can also be very
consistent and aim slightly off. A single number that combines the two is
the **probability that a heading falls within a sector around the goal**.
Its narrowest form, the **density at the goal direction**, needs no
sector at all.

This page shows how to compute both from a fit, how to choose between a
sector and the density, and how to report them. It follows the
[visual guide to circular regression](regression-basics.md), which reads
$\mu$ and $\kappa$ one at a time. The sector examples come from the
[beetle](examples.md#artificial-light-reorients-nocturnal-dung-beetles)
and [bat](examples.md#decomposing-homing-in-sensory-deprived-bats)
studies, and the density examples from the
[zebra](examples.md#grevys-zebra-moving-with-the-group-during-an-escape-response)
and locust ([marching](examples.md#how-density-and-order-drive-locust-marching),
[mixture](examples.md#testing-mechanistic-hypotheses-for-locust-marching))
studies.

<!-- Interactive figure (docs/javascripts/lab/circle-lab.js). -->
<div class="uw-lab-mount" data-lab="window"></div>

Drag the peak to move the aim, or pick a preset. With the goal at the top,
the shaded area is the probability of a heading within the sector. The
dashed line is the uniform baseline: with no preferred direction, a ±δ
sector holds δ/180° of the headings.

## Aim and scatter work together

![Four ring plots with the goal at the top and a ±30° sector shaded under each density. On target and consistent (κ = 4): 68%. Aimed 40° off and consistent: 35%. On target and scattered (κ = 1): 34%. Aimed 40° off and scattered: 28%. A line chart shows the probability against the aim away from the goal: the consistent curve falls steeply, the scattered curve gently, and both approach or cross the uniform level of 0.17.](assets/goal-aim-scatter.svg#only-light)
![Four ring plots with the goal at the top and a ±30° sector shaded under each density. On target and consistent (κ = 4): 68%. Aimed 40° off and consistent: 35%. On target and scattered (κ = 1): 34%. Aimed 40° off and scattered: 28%. A line chart shows the probability against the aim away from the goal: the consistent curve falls steeply, the scattered curve gently, and both approach or cross the uniform level of 0.17.](assets/goal-aim-scatter-dark.svg#only-dark)

A 40° error in aim costs a consistent animal 33 percentage points. The same
error costs a scattered animal only 6 points. The effects of direction and
concentration do not add, so a change in $\mu$ and a change in $\kappa$
cannot be judged separately and then combined. The probability has to be
computed from $\mu$ and $\kappa$ together.

The same reasoning explains a puzzle about mean resultant length. Above
about $\kappa = 5$, the mean resultant length barely changes, but the
probability of a heading in a narrow sector keeps climbing. If the
biology is about hitting a small target, report the probability.

## Compute it from a fit

For a von Mises heading, the probability of falling within $\delta$ of a
goal at direction $a$ is the integral of the density over the sector:

$$
P\big(|\operatorname{wrap}(Y-a)|\le\delta\big)=\int_{-\delta}^{\delta}
\frac{\exp\{\kappa\cos(a+t-\mu)\}}{2\pi I_0(\kappa)}\,dt .
$$

Integrating over offsets from the goal handles a sector that crosses ±180°.
In a [von Mises–uniform mixture](math/mixtures.md), where the von Mises
component has the mixture weight $\omega$, the probability is
$\omega\,P + (1-\omega)\,\delta/180°$.

Compute it **within each posterior draw**, using $\mu$ and $\kappa$ from
the same draw, then summarize the draws with a mean and a 90% HDI. For a
treatment effect, subtract control from treatment within each draw before
summarizing.

=== "Python"

    ```python
    import numpy as np
    from unwrap.vonmises import sector_probability

    # mu, kappa: posterior draws for each condition, in radians
    # (for example from Bambi's predict(kind="response_params"))
    p_off = sector_probability(mu_off, kappa_off, np.deg2rad(45), center=goal)
    p_on = sector_probability(mu_on, kappa_on, np.deg2rad(45), center=goal)
    effect = p_on - p_off   # paired within draws
    ```

=== "R"

    ```r
    library(unwrap)

    # mu, kappa: posterior draws for each condition, in radians
    p_off <- sector_probability(mu_off, kappa_off, 45 * pi / 180, center = goal)
    p_on <- sector_probability(mu_on, kappa_on, 45 * pi / 180, center = goal)
    effect <- p_on - p_off   # paired within draws
    ```

Both functions accept `uniform_weight`, the mixture weight $1-\omega$ of the
uniform component, and keep the shape of
the draws, so a draws × individuals matrix gives one probability per
individual and draw. `vonmises_pdf` gives the
[density at the goal](#the-density-at-the-goal) instead. See the
entries in the [Python](reference/python/vonmises.md#unwrap.vonmises.sector_probability) and
[R](reference/r/vonmises.md#sector_probability) references.

In the beetle study the goal is the floodlight at 202.5°, and the sector
is ±45°. For a beetle at the population-level parameters, the probability
of an exit toward the floodlight is 0.93 [0.89, 0.97] with the light on
(posterior mean, 90% HDI). With the light off it is 0.25, the uniform value,
because the best model has no shared direction in that condition.

## Choose the sector from the question

![A ring plot shows a control density (κ = 6) and a broader treatment density (κ = 2), both aimed at the goal, with a ±30° sector marked. A line chart shows the probability within the sector against its half-width for both, with the uniform line. A second chart shows the treatment minus control difference: zero at 0°, most negative near ±32°, small at ±90°, and zero again at ±180°.](assets/goal-sector-width.svg#only-light)
![A ring plot shows a control density (κ = 6) and a broader treatment density (κ = 2), both aimed at the goal, with a ±30° sector marked. A line chart shows the probability within the sector against its half-width for both, with the uniform line. A second chart shows the treatment minus control difference: zero at 0°, most negative near ±32°, small at ±90°, and zero again at ±180°.](assets/goal-sector-width-dark.svg#only-dark)

The sector width is part of the question, not a tuning knob. An empty
sector holds nothing and the whole circle holds everything, so any
difference between conditions is zero at both ends and largest somewhere
in between. Where that peak falls depends on the concentrations.

Different widths ask different things:

- A **narrow sector** (for example ±30°) asks whether headings are closely
  aligned with the goal.
- The **goalward half-circle** (±90°) asks whether headings point toward
  the goal at all.

In the bat study, covering the eyes lowered the probability of closely
aligned headings but hardly changed the goalward half-circle. The bats
still flew toward home, but less precisely. Reporting both sectors makes
that distinction visible.

Fix the sector from the biology before you look at the results, for
example from the size of the nest entrance or the angle the light
subtends. If the conclusion depends on the width, show the probability and
the difference across half-widths, as the bat study does in its
supplement.

## The density at the goal

The narrowest sector is a single direction. Divide the probability in a
sector by its width and let the width shrink, and what remains is the
density at the goal, per radian:

$$
f(a)=\frac{\exp\{\kappa\cos(a-\mu)\}}{2\pi I_0(\kappa)} .
$$

Uniform headings have the density $1/(2\pi)\approx 0.16$ in every
direction, so $2\pi f(a)$ says how many times more often than chance a
heading points straight at the goal. The figure compares that ratio with
the same ratio for a ±30° and a ±90° sector.

![Two line charts plot, against concentration on a log axis from 0.1 to 50, the density at the goal and the probability within ±30° and ±90° sectors, each divided by its value under uniform headings. Aimed at the goal, the density keeps rising (7.0 times uniform at κ = 8, 14.1 at κ = 32) while the ±30° sector levels off near 6 and the ±90° sector near 2. Aimed 40° off, the density peaks at 2.1 times uniform near κ = 2.5 and falls toward zero, the ±30° sector also falls, and the ±90° sector keeps rising toward 2.](assets/goal-point-density.svg#only-light)
![Two line charts plot, against concentration on a log axis from 0.1 to 50, the density at the goal and the probability within ±30° and ±90° sectors, each divided by its value under uniform headings. Aimed at the goal, the density keeps rising (7.0 times uniform at κ = 8, 14.1 at κ = 32) while the ±30° sector levels off near 6 and the ±90° sector near 2. Aimed 40° off, the density peaks at 2.1 times uniform near κ = 2.5 and falls toward zero, the ±30° sector also falls, and the ±90° sector keeps rising toward 2.](assets/goal-point-density-dark.svg#only-dark)

For broad headings the three measures agree. For concentrated headings
they part ways:

- **Aimed at the goal**, the density keeps rising with $\kappa$, roughly
  as $\sqrt{2\pi\kappa}$ times uniform: 7.0 at $\kappa = 8$ and 14.1 at
  $\kappa = 32$. A sector cannot hold more than every heading, so the ±30°
  sector levels off at 6 times uniform and the ±90° sector at 2.
- **Aimed 40° off**, the density peaks near $\kappa = 2.5$ and then falls
  to almost nothing (0.008 times uniform at $\kappa = 32$). A precise
  animal that aims beside the goal rarely heads straight at it, even
  though the ±90° sector says it still heads goalward.

The density at the goal is therefore the strictest measure. It still increases
with precision after the probability of any sector has reached its maximum,
and an error in aim decreases it more than the probability of any sector. It
suits a goal that is a direction with no natural width, where the question is
how closely headings line up with it: the direction of the neighbors for an escaping
[zebra](examples.md#grevys-zebra-moving-with-the-group-during-an-escape-response),
or the march direction for a
[locust](examples.md#how-density-and-order-drive-locust-marching). Choose a
sector instead when the goal has a size, such as a nest entrance, or when the
result should read as a probability.

The density can also weigh several candidate directions against each
other. The [locust mixture model](examples.md#testing-mechanistic-hypotheses-for-locust-marching)
compares the predicted density straight ahead with the density at ±90°,
the directions two competing hypotheses predict. Under a mixture, the
density is the weighted sum of its components' densities.

=== "Python"

    ```python
    import numpy as np
    from unwrap.vonmises import vonmises_pdf

    dens = vonmises_pdf(goal, mu, kappa)   # per radian, per draw
    log_ratio = np.log(2 * np.pi * dens)             # log times uniform
    ```

=== "R"

    ```r
    library(unwrap)

    dens <- vonmises_pdf(goal, mu, kappa)             # per radian, per draw
    log_ratio <- log(2 * pi * dens)                   # log times uniform
    ```

Two things differ from a sector probability when you report it:

- **It is a density, not a probability.** It is measured per radian and
  can exceed 1. Compare it with the uniform value $1/(2\pi)$, not with
  0.5 or 1. Its posterior can be skewed, so the locust decision study
  reports the median with the HDI.
- **Observed headings have no density at a point.** To set the
  prediction beside the data, count the observed headings in a narrow
  window around the goal, such as ±15°, and divide by its width.

## Say which animal the prediction is for

![Two ring plots each show six animals as coloured arrows to their mean bearings, with five tightly clustered headings per animal on the rim. On the left the means point all around the circle (mean resultant length of the six mean bearings R = 0.07). On the right the same consistent animals point within about 30° of the top (R = 0.95).](assets/goal-individuals.svg#only-light)
![Two ring plots each show six animals as coloured arrows to their mean bearings, with five tightly clustered headings per animal on the rim. On the left the means point all around the circle (mean resultant length of the six mean bearings R = 0.07). On the right the same consistent animals point within about 30° of the top (R = 0.95).](assets/goal-individuals-dark.svg#only-dark)

In a [multilevel model](math/multilevel-circular-glms.md), each animal has its own direction
and concentration. Animals can each be consistent and still disagree with
one another, as beetles do under natural light. The probability of
heading toward a goal then depends on which animal you mean. The same
posterior answers three questions:

- **An animal at the population-level parameters.** Set the individual
  offsets to zero. The beetle and bat population results use this.
- **The animals you measured.** Use each animal's own offsets, which gives
  one probability per animal and draw, like the small points in the beetle
  figure and the ranked bats. Average them within each draw to summarize
  the sample.
- **A new animal.** Integrate over the fitted distribution of individual
  offsets within each draw.

For a treatment contrast, keep each animal's offsets the same in both
conditions within a draw. State in the text which of the three the number
describes.

## Report it

> For a beetle at the population mean direction and concentration
> (individual offsets set to zero), the predicted probability of an exit
> within 45° of the floodlight bearing (202.5°) was 0.93 [0.89, 0.97] with
> the light on. With the light off the model has no shared direction, and
> the probability is that of uniform headings, 0.25.

Give the sector and the goal direction, say which animal the prediction is
for, and give the uniform baseline for comparison. For the density at the
goal, give the units (per radian) and the uniform density $1/(2\pi)$,
or report the density as a multiple of it. [Report your
analysis](reporting.md) has the full checklist.
