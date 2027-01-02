# Examples

**Every example is available in Python and in R.** The Python notebooks
use **PyMC** (with **Bambi** for formulas), and the site's "Open in Colab"
button runs them in the cloud. The R notebooks use [brms](https://paulbuerkner.com/brms/) on
CmdStan. Each study's Python and R notebooks analyze the same
observations. The Python and R versions of the regression tutorial each
simulate their own data from the same model. The [Python setup page](getting-started.md) and the
[R setup page](getting-started-r.md) cover installation, and the
[Python](api.md), [R](api-r.md) and [MATLAB](api-matlab.md) references
list the functions.

The [notebook guide](https://github.com/jgraving/unwrap/blob/main/notebooks/README.md)
lists all examples, their inputs, and what each validated run covers. The
[datasets page](datasets.md) gives the citation, data deposit and license
for every dataset, so you can cite the original study if you reanalyse one.

## The tutorial

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/circular_regression.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/circular_regression.ipynb">R</a>
</p>

At nine cue levels, generate repeated headings whose preferred direction rotates
across the ±180° boundary and whose concentration increases. The page builds
up three von Mises regressions: a mean direction that changes with the cue, a
concentration that changes as well (`y ~ x` and `kappa ~ x`), and a treatment
that changes the effect of the cue. It compares the fitted curves with the
known simulation, compares the models with PSIS-LOO, and checks whether
simulated headings reproduce the observed pattern at each cue level.

## Classical circular tests

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/classical_tests.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/classical_tests.ipynb">R</a>
</p>

If you know the Rayleigh, V, Watson-Williams or Wallraff test, start here. Nine
small simulated experiments each show a common test, the model that answers the
same question, and what the model adds: the size of an effect with an interval.
They also show where a test misleads, for example a significant V test for
headings that point 35° to the side of the goal. The Python and R pages and the
[MATLAB script](api-matlab.md#classicaltestsm-every-common-test-with-its-model)
analyze the same headings.

## Biological examples

The biological examples extend the same framework to real experiments.
Repeated observations of the same animals call for multilevel GLMs, which
estimate how individuals vary alongside the population-level effects. The [visual regression guide](regression-basics.md#how-repeated-headings-share-information)
shows how repeated headings share information.

### Artificial light reorients nocturnal dung beetles

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/beetle_light_pollution.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/beetle_light_pollution.ipynb">R</a>
</p>

Nocturnal dung beetles (*Escarabaeus satyrus*) roll their balls in a
straight line away from the dung pile. Does artificial light pull them off
course? Each beetle rolled from the center of a circular arena to its edge
several times under natural night light and several times with a
floodlight on. Four models ask one question at a time: no effect of the
light, one rotation shared by all beetles, a separate direction and agreement
between beetles ($\kappa_\mu$) in each condition, and no shared direction
with the light off. Leave-one-individual-out cross-validation favors the
last one. It gives the mean direction with the light on, how consistently
each beetle orients, how closely the beetles' mean directions agree, and
"floodlight attraction", the predicted share of headings within
$\pm45^{\circ}$ of the floodlight.

Data: J. J. Foster et al., "Light pollution forces a change in dung beetle
orientation behavior," *Current Biology* **31**(17), 3935-3942 (2021);
[doi:10.1016/j.cub.2021.06.038](https://doi.org/10.1016/j.cub.2021.06.038).
[How to cite these data](datasets.md#beetle-light-pollution).

### How density and order drive locust marching

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/locust_marching.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/locust_marching.ipynb">R</a>
</p>

Marching locusts walk on a motion-compensating ball surrounded by a
panoramic projection of virtual locusts. The projection varies *order*, how
aligned the virtual locusts move (0 to 1), and *density*, virtual locusts
per m$^2$ (1–64). The group always has 64 locusts, so density changes their
spacing and not their number. Does a locust align with its neighbors because their
motion is coherent or because they are close together? Four models,
built up one question at a time, separate how much the headings of each locust
vary from how much the mean directions of different locusts vary.
Leave-one-individual-out cross-validation favors order: it accounts for most
of the gain in predicting a new locust, and adding density gives a smaller
improvement.

Data: S. Sayin et al., "The behavioral mechanisms governing collective
motion in swarming locusts," *Science* **387**(6737), 995-1000 (2025);
[doi:10.1126/science.adq7832](https://doi.org/10.1126/science.adq7832).
Data deposit: [doi:10.5281/zenodo.14353283](https://doi.org/10.5281/zenodo.14353283)
(parts 1 to 3) and [doi:10.5281/zenodo.14354634](https://doi.org/10.5281/zenodo.14354634)
(part 4).
[How to cite these data](datasets.md#locust-marching).

### Grevy's zebra: moving with the group during an escape response

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/zebra_group_escape.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/zebra_group_escape.ipynb">R</a>
</p>

Do Grevy's zebras (*Equus grevyi*) agree more on a direction after a person
approaches, and do they follow their neighbors more closely? A drone filmed a focal
group grazing at the Mpala Conservancy in Laikipia, Kenya, while a human
observer approached it. Each zebra's track is resampled into 5 m steps, as in
the locust and bat examples, and every step keeps the video frames it spans
so its three nearest neighbors can be summarized over exactly the same time.
The example combines a treatment with continuous predictors. Four
flights are pooled. A first model, the
[marginal von Mises model](math/marginal-von-mises.md), compares the
concentration within and between zebras before and after the approach. The
next seven describe how closely a step follows the average direction of the
three nearest neighbors, and are compared with leave-one-individual-out
cross-validation. The first of them has the neighbor direction alone, as an
offset in the mean-direction submodel. Each of the others adds one feature: the
zebra's own previous heading and a group direction for each flight and period,
each with its own concentration; the neighbor alignment, which multiplies
the concentration around the neighbor direction; and the zebra's speed,
the neighbors' speed and the neighbor distance as predictors of the concentrations. The approach's effect is split into a direct part
and the parts that run through speed, distance, alignment, the previous
heading and the group direction. The
Python notebook also maps the tracks and the focal animal's body
orientation over an aerial image of the site. These maps show the recorded
data, not model output. The R notebook builds the same step table and fits
the same eight models.

Data: B. Koger, A. Deshpande, J. T. Kerby, J. M. Graving, B. R. Costelloe,
and I. D. Couzin, "Quantifying the movement, behaviour and environmental
context of group-living animals using drones and computer vision,"
*Journal of Animal Ecology* **92**(7), 1357-1371 (2023);
[doi:10.1111/1365-2656.13904](https://doi.org/10.1111/1365-2656.13904).
Three of the four flights were collected by B. R. Costelloe and the HerdHover
project and are first released in `unwrap-data`.
[How to cite these data](datasets.md#zebra-group-escape).

### Decomposing homing in sensory-deprived bats

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/bat_homing.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/bat_homing.ipynb">R</a>
</p>

Bats released inside their home range fly kilometers back to a known goal,
the roost or the Agamon–Hula lake region, even when vision is blocked or
magnetoreception and olfaction are disrupted. Homing succeeds, but does
sensory deprivation change how directly the bats head for the goal?

Selecting "homing" flights by a straightness threshold would bias the
comparison, because the treatments may change straightness. Instead, the
model uses every goal-relative bearing in a von Mises–uniform mixture. Each
step comes either from a directed von Mises component (goal-directed
"exploitation") or from a uniform component (search, or "exploration"). The
mixture is compared with a single von Mises distribution, and then with
mixtures that have one shared effect of covered eyes or no treatment effect. The
last part shows where along each flight the bats are directed.

Data: A. Goldshtein et al., "Acoustic cognitive map-based navigation in
echolocating bats," *Science* **386**(6721), 561-567 (2024);
[doi:10.1126/science.adn6269](https://doi.org/10.1126/science.adn6269).
Data deposit: [doi:10.17632/fr48bmnhxj.1](https://doi.org/10.17632/fr48bmnhxj.1).
[How to cite these data](datasets.md#bat-homing).

### Testing mechanistic hypotheses for locust marching

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/locust_decision.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/locust_decision.ipynb">R</a>
</p>

In a second experiment from the same study, two groups of virtual locusts move
on either side of the focal locust, 8 or 50 cm away. Optic flow predicts
headings near the forward march direction, as the locust aligns with wide-field
motion. Vectorial encoding predicts a choice: the locust commits to one swarm or
the other and turns left or right. A hierarchical two-component von Mises
mixture fitted to all the headings represents both: each locust has two mean
directions, and a weight for each. If optic flow dominates, the headings
concentrate near the forward direction. If the locusts commit to a swarm, the
two mean directions are to the left and to the right.

Data: S. Sayin et al. (2025), as above. Data deposit:
[doi:10.5281/zenodo.14354634](https://doi.org/10.5281/zenodo.14354634).
[How to cite these data](datasets.md#locust-decision).

## Method examples

Two further notebooks round out the framework: one shows when a circular
model is *not* the right tool, and one shows what a mean direction and
a concentration can mean for an animal.

### Periodic predictors: activity rhythms

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/bear_activity.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/bear_activity.ipynb">R</a>
</p>

Time of day repeats every 24 hours, but the number of detections is not an
angle. The cycle therefore belongs in the *predictor*, and not in the
likelihood. The example uses camera-trap detections of American black bears
from Iannarilli et al. (2025) and fits three binomial models with a
site-level intercept. The first treats the hour as an ordinary number, and
its curve jumps at midnight. The second has one daily cycle, and the third
adds a 12-hour cycle. Only the third describes the two peaks of activity in
spring. It also predicts best.

Data: F. Iannarilli, B. D. Gerber, J. Erb, and J. R. Fieberg, "A 'how-to'
guide for estimating animal diel activity using hierarchical models,"
*Journal of Animal Ecology* **94**(2), 182-194 (2025);
[doi:10.1111/1365-2656.14213](https://doi.org/10.1111/1365-2656.14213).
Data deposit: [doi:10.13020/w1x9-3650](https://doi.org/10.13020/w1x9-3650).
[How to cite these data](datasets.md#black-bear-activity).

### Normative and mechanistic interpretations

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/normative_mechanistic.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/normative_mechanistic.ipynb">R</a>
</p>

This example asks what a mean direction and a concentration can mean for an
animal. It simulates five small models and fits none to data.

The normative interpretation is a navigation policy. If an animal prefers
headings that bring it closer to its goal, its headings follow a von Mises
distribution: the mean direction is the direction of the goal, and the
concentration is the strength of the preference.

The mechanistic interpretation asks what limits the concentration, and which
neural circuit could represent it. A circular Kalman filter
([Kutschireiter et al. 2023](https://doi.org/10.1073/pnas.2210622120)) combines
angular velocity and a landmark into a von Mises belief about the current
heading, and its certainty decays when the landmark disappears. A ring
attractor can implement this filter. It is a recurrent network of
heading-direction cells with local excitation and long-range inhibition, which
stabilize a single bump of activity. The position of the bump encodes the mean
direction, and its amplitude encodes the concentration.

The last two models have two goals. In the Ising-type spin model of
[Sridhar et al. (2021)](https://doi.org/10.1073/pnas.2102157118), the animal
first compromises between the goals and then commits to one of them at a
bifurcation. If the data do not say which goal each heading is aimed at, the
headings follow a mixture, and a single von Mises distribution gives a low
concentration even though every heading is precise.

## Before running one of these notebooks

The docs display the outputs saved in each notebook. Run it locally to
reproduce the figures with the current source. The
[Python setup guide](getting-started.md) and the
[R setup guide](getting-started-r.md) cover the environments. The
animal-behavior notebooks in both languages download their observations
from the [`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data)
repository the first time they run and reuse the local copy after that.
Python keeps it in `~/.cache/unwrap-data` (through `unwrap.datasets`), and
R in a folder inside your copy of the unwrap repository (through
`ensure_data`, or the folder in `UNWRAP_DATA_ROOT`).
