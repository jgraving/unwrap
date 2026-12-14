# Probability of heading toward a goal

A fitted model gives a mean direction $\mu$ and a concentration $\kappa$.
Most biological questions need both at once. Does the animal reach its
nest? Is it drawn to the light? Does it follow its neighbours? An animal
can aim at the goal and still scatter widely. It can also be very
consistent and aim slightly off. A single number that combines the two is
the **probability that a heading falls within a sector around the goal**.

This page shows how to compute that probability from a fit, how to choose
the sector, and how to report it. It follows the
[visual guide to circular regression](regression-basics.md), which reads
$\mu$ and $\kappa$ one at a time. The examples come from the
[beetle](examples.md#artificial-light-reorients-nocturnal-dung-beetles)
and [bat](examples.md#decomposing-homing-in-sensory-deprived-bats)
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
If a fraction $w$ of headings is undirected (a
[von Mises–uniform mixture](math/mixtures.md)), the probability is
$(1-w)\,P + w\,\delta/180°$.

Compute it **within each posterior draw**, using $\mu$ and $\kappa$ from
the same draw, then summarize the draws with a mean and a 90% HDI. For a
treatment effect, subtract control from treatment within each draw before
summarizing.

=== "Python"

    ```python
    import numpy as np
    from unwrap.circular import sector_probability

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

Both functions accept `uniform_weight` for a mixture and keep the shape of
the draws, so a draws × individuals matrix gives one probability per
individual and draw. `target_density` gives the density at the goal
direction itself, per radian, which the
[zebra](examples.md#grevys-zebra-moving-with-the-group-during-an-escape-response)
and [locust](examples.md#how-density-and-order-drive-locust-marching)
studies report instead of a sector. See the [Python API](api.md) and the
[R API](api-r.md).

In the beetle study the goal is the floodlight at 202.5°, and the sector
is ±45°. For a beetle at the population-level parameters, the probability
of an exit toward the floodlight rose from 0.23 [0.00, 0.57] with the
light off to 0.78 [0.46, 0.97] with it on (posterior mean, 90% HDI).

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

## Say which animal the prediction is for

![Two ring plots each show six animals as coloured arrows to their mean bearings, with five tightly clustered headings per animal on the rim. On the left the means point all around the circle (agreement R = 0.07). On the right the same consistent animals point within about 30° of the top (R = 0.95).](assets/goal-individuals.svg#only-light)
![Two ring plots each show six animals as coloured arrows to their mean bearings, with five tightly clustered headings per animal on the rim. On the left the means point all around the circle (agreement R = 0.07). On the right the same consistent animals point within about 30° of the top (R = 0.95).](assets/goal-individuals-dark.svg#only-dark)

In a [multilevel model](math/glmms.md), each animal has its own direction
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
> within 45° of the floodlight bearing (202.5°) rose from 0.23
> [0.00, 0.57] to 0.78 [0.46, 0.97]. Under uniform headings this
> probability would be 0.25.

Give the sector and the goal direction, say which animal the prediction is
for, and give the uniform baseline for comparison. [Report your
analysis](reporting.md) has the full checklist.
