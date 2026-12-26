# Choose a circular model

Start with what you measured and what you want to learn. Suppose you recorded
an animal’s heading as it left an arena. You might ask which direction it tended to
move in, how consistently it moved in that direction, or whether it used more than one
direction. The same dataset can support different questions.

<!-- The swap rules ship with the page, so a cached stylesheet cannot show both maps. -->
<style>.unwrap-map-dark{display:none}[data-md-color-scheme="slate"] .unwrap-map-light{display:none}[data-md-color-scheme="slate"] .unwrap-map-dark{display:block}</style>
<object class="unwrap-model-map unwrap-map-light" type="image/svg+xml" data="../assets/unwrap-model-map.svg" aria-label="Interactive model map. The same model choices and study links appear in the table below."></object>
<object class="unwrap-model-map unwrap-map-dark" type="image/svg+xml" data="../assets/unwrap-model-map-dark.svg" aria-label="Interactive model map. The same model choices and study links appear in the table below."></object>

[Open the linked model map](assets/unwrap-model-map.svg)

## Start from your data and question

The case studies use repeated headings grouped by animal or recording.

| Your data and question | Starting model | Worked examples |
| --- | --- | --- |
| **Treatment groups.** Does a treatment change the preferred heading or how consistently individuals orient? | [Multilevel circular GLM](math/multilevel-circular-glms.md). Estimate treatment effects on mean direction, concentration, or both while accounting for repeated measurements. | Beetle light pollution ([Python](../notebooks/beetle_light_pollution.ipynb) · [R](../notebooks_r/beetle_light_pollution.ipynb)) tests how artificial light changes exit bearings. Zebra group escape ([Python](../notebooks/zebra_group_escape.ipynb) · [R](../notebooks_r/zebra_group_escape.ipynb)) combines a before/after factor with a continuous predictor (see the next row). |
| **Continuous predictors.** Does directional alignment change along a gradient or with several continuous predictors? | [Multilevel circular GLM](math/multilevel-circular-glms.md). Relate mean direction or concentration to continuous predictors, with group effects for repeated observations. | Locust marching ([Python](../notebooks/locust_marching.ipynb) · [R](../notebooks_r/locust_marching.ipynb)) asks whether a marching locust's heading depends more on how coherently neighbors move or on how closely the virtual neighbors are spaced. Zebra group escape ([Python](../notebooks/zebra_group_escape.ipynb) · [R](../notebooks_r/zebra_group_escape.ipynb)) measures headings from the group direction (an offset in the mean direction) and asks how concentration depends on the alignment of the others, adjusted for speed and neighbor distance, and how that changes after an approach (a treatment × alignment interaction). |
| **Concentration within and between animals.** Do different animals move in more similar directions in some conditions than in others, and does each animal also keep more closely to its own direction? | [Marginal von Mises model](math/marginal-von-mises.md#when-to-use-it). Estimate effects on the concentration between animals (of their mean directions) and on the concentration within animals (of the headings), each with its own formula. | Zebra group escape ([Python](../notebooks/zebra_group_escape.ipynb) · [R](../notebooks_r/zebra_group_escape.ipynb)) compares both before and after an approach. Locust marching ([Python](../notebooks/locust_marching.ipynb) · [R](../notebooks_r/locust_marching.ipynb)) relates both to the order and density of the group. |
| **Mixtures.** Could headings reflect distinct movement processes or competing preferred directions? | [Multilevel mixture GLM](math/mixtures.md). Estimate the mixture weight, mean direction and concentration of each component within a multilevel model. | Bat homing ([Python](../notebooks/bat_homing.ipynb) · [R](../notebooks_r/bat_homing.ipynb)) for directed and uniform components. Locust decision ([Python](../notebooks/locust_decision.ipynb) · [R](../notebooks_r/locust_decision.ipynb)) for optic flow versus vectorial encoding. |
| **Periodic predictors.** Does the outcome rise and fall over the day or the year? | [Sine and cosine terms](#periodic-predictors) of time of day or season in the model for whatever you measured: a circular GLM if the outcome is an angle, an ordinary GLM if it is a count, a rate or a proportion. | Black bear activity ([Python](../notebooks/bear_activity.ipynb) · [R](../notebooks_r/bear_activity.ipynb)) fits camera-trap detections with a binomial GLMM whose 24-hour and 12-hour harmonics describe spring and fall activity. |

For a single set of headings with no predictors, start with a
[von Mises distribution](math/von-mises.md) to estimate mean direction and
concentration.

Let the sampling design guide the grouping structure. Repeated observations
from the same animal share animal-level variation. Closely spaced steps can
also depend on preceding steps. Use the biological question and predictive
checks to decide whether another component is warranted.

## Periodic predictors

A predictor such as time of day or day of the year repeats, so 23:59 sits
next to 00:00. Enter it as a sine and a cosine of its phase,
$\theta = 2\pi t / T$ with period $T$ (24 hours, 365 days):

$$
\eta(t) = \beta_0 + \beta_s \sin\theta + \beta_c \cos\theta .
$$

Together the two terms place a single peak at any phase, and the fitted
curve joins up at the end of each cycle. Add a second pair at half the
period ($2\theta$) when the pattern can have two peaks, such as activity
at dawn and dusk. The terms go into whichever linear predictor varies with
time: the mean direction or the concentration of a circular GLM, or the
mean of a binomial, Poisson or Beta GLM.

A periodic predictor does not make the outcome circular. Activity, counts
and proportions keep their own likelihood, with the periodicity in the
predictor. Use a von Mises model only when the outcome itself is a
direction. The
[daily activity example](examples.md#periodic-predictors-activity-rhythms)
works through the black bear data.

## Start from what you know

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The list is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-links="buttons" data-art="slope,directed,book,agent" data-label="What you already know"></div>

- **I know regression and GLMs.** Circular data basics covers what is different about a response on a circle. The visual regression guide shows the separate effects on direction and concentration, and the links page shows how linear predictors map to mean direction and concentration. Next: [Circular data basics](circular-data-basics.md), [visual regression guide](regression-basics.md), [circular and positive links](links.md).
- **I know circular statistics.** Each classical test corresponds to a term in the model. Bayesian basics shows what changes after you observe headings, and the visual regression guide shows where predictors enter the model. Next: [which model term replaces each classical test](classical-tests.md), [Bayesian basics](bayes-basics.md), [where predictors enter](regression-basics.md#two-equations-one-set-of-headings).
- **I’m new to statistical modeling.** Start with the biological questions that the models answer, then work through the first two lessons. Next: [biological questions](#start-from-your-data-and-question), [Circular data basics](circular-data-basics.md), [Bayesian basics](bayes-basics.md).
- **I’m using an agent.** Paste one prompt. The agent installs the unwrap Skill, asks about your question and your data, adapts a worked example and checks the fit. Next: [copyable prompt](coding-agents.md#copyable-prompt).

## Fit a first model

Run the simulated circular regression tutorial in
[Python](../notebooks/circular_regression.ipynb) or
[R](../notebooks_r/circular_regression.ipynb). It generates its own data and
compares the fitted mean direction and concentration with the curves that
generated the headings. Predictive checks show whether simulated repeats
reproduce the directional consistency at each predictor level. Follow the
[Python setup](getting-started.md) or [R setup](getting-started-r.md)
instructions to run it locally.
