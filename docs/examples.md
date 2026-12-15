# Examples

**Every example is available in Python and in R.** The Python notebooks
are in `notebooks/` and use **PyMC** (with **Bambi** for formulas), and
the site's "Open in Colab" button runs them in the cloud. The R notebooks
are in `notebooks_r/` and use [brms](https://paulbuerkner.com/brms/) on
CmdStan. Each study's Python and R notebooks analyze the same
observations. The two regression tutorials each simulate their own data
from the same model. The [Python setup page](getting-started.md) and the
[R setup page](getting-started-r.md) cover installation, and the
[Python API guide](api.md), [R API guide](api-r.md) and
[MATLAB guide](api-matlab.md) list the functions.

The [notebook guide](https://github.com/jgraving/unwrap/blob/main/notebooks/README.md)
lists all examples, their inputs, and what each validated run covers. The
[datasets page](datasets.md) gives the citation, data deposit and licence
for every dataset, so you can cite the original study if you reanalyse one.

## The tutorial

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/circular_regression.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/circular_regression.ipynb">R</a>
</p>

At nine cue levels, generate repeated headings whose preferred direction turns
across the ±180° boundary and whose concentration increases. Fit a single
von Mises regression with `y ~ x` and `kappa ~ x`. Compare each fitted curve
and its uncertainty with the known simulation, then check whether replicate
headings reproduce the observed pattern at each cue level. Both tutorials
generate their own data.

## Biological examples

The biological examples extend the same framework to real experiments.
Repeated observations of the same animals call for multilevel GLMs, which
estimate how individuals vary alongside the population-level effects. The [visual regression guide](regression-basics.md#how-repeated-headings-share-information)
shows how repeated headings share information.

### Grevy's zebra: moving with the group during an escape response

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/zebra_group_escape.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/zebra_group_escape.ipynb">R</a>
</p>

Do Grevy's zebras (*Equus grevyi*) move the way the rest of their group
faces, and does that change when a person approaches? A drone filmed a focal
group grazing at the Mpala Conservancy in Laikipia, Kenya, while a human
observer approached it. Each zebra's track is resampled into 5 m steps, as in
the locust and bat examples, and every step keeps the video frames it spans
so the other group members can be summarized over exactly the same time.
The example combines a treatment with continuous predictors. Four
flights are pooled. Every model measures each step's direction from the
others' average direction (an offset in the mean-direction submodel). Five
models, compared with leave-one-individual-out cross-validation, then build
the concentration one predictor at a time, from the approach (before or
after) alone: the zebra's own speed, the neighbors' speed, the neighbor
distance (the geometric-mean distance to the other zebras) and the
alignment of the others, each with its approach interaction and each
zebra's own slope. The approach's effect is then split into a direct part
and the parts that run through speed, neighbor distance and alignment. The
Python notebook also maps the tracks and the focal animal's body
orientation over an aerial image of the site. These maps show the recorded
data, not model output. The R notebook builds the same step table and fits
the same five models.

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
mixture is compared with a single von Mises distribution.

Data: A. Goldshtein et al., "Acoustic cognitive map-based navigation in
echolocating bats," *Science* **386**(6721), 561-567 (2024);
[doi:10.1126/science.adn6269](https://doi.org/10.1126/science.adn6269).
Data deposit: [doi:10.17632/fr48bmnhxj.1](https://doi.org/10.17632/fr48bmnhxj.1).
[How to cite these data](datasets.md#bat-homing).

### How density and order drive locust marching

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/locust_marching.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/locust_marching.ipynb">R</a>
</p>

Marching locusts walk on a motion-compensating ball surrounded by a
panoramic projection of virtual locusts. The projection varies *order*, how
aligned the virtual locusts move (0 to 1), and *density*, virtual locusts
per m$^2$ (1–64). Does a locust align with its neighbors because their
motion is coherent or because they are close together? Comparing models by
leave-one-out cross-validation (PSIS-LOO) favors order: it accounts for most of the gain in out-of-sample
performance, and adding density helps little if at all.

Data: S. Sayin et al., "The behavioral mechanisms governing collective
motion in swarming locusts," *Science* **387**(6737), 995-1000 (2025);
[doi:10.1126/science.adq7832](https://doi.org/10.1126/science.adq7832).
Data deposit: [doi:10.5281/zenodo.14353283](https://doi.org/10.5281/zenodo.14353283)
(parts 1 to 3) and [doi:10.5281/zenodo.14354634](https://doi.org/10.5281/zenodo.14354634)
(part 4).
[How to cite these data](datasets.md#locust-marching).

### Testing mechanistic hypotheses for locust marching

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/locust_decision.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/locust_decision.ipynb">R</a>
</p>

In a second experiment from the same study, two groups of virtual locusts
move on either side of the focal locust, 8 or 50 cm away. Optic flow
predicts headings near the forward march direction, as the locust aligns
with wide-field motion. Vectorial encoding predicts a choice: the locust
commits to one swarm or the other and turns left or right. A hierarchical
two-component von Mises mixture fitted to all the headings tells these
accounts apart.

Data: S. Sayin et al. (2025), as above. Data deposit:
[doi:10.5281/zenodo.14354634](https://doi.org/10.5281/zenodo.14354634).
[How to cite these data](datasets.md#locust-decision).

### Artificial light reorients nocturnal dung beetles

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/beetle_light_pollution.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/beetle_light_pollution.ipynb">R</a>
</p>

Nocturnal dung beetles (*Escarabaeus satyrus*) roll their balls in a
straight line away from the dung pile. Does artificial light pull them off
course? Each beetle rolled from the center of a circular arena to its edge
several times under natural night light and several times with a
floodlight on. One model estimates the floodlight's effect on both mean
direction and concentration. From that fit come the group's turn toward
the floodlight, the change in how consistently each beetle orients, the
change in how closely beetles' mean directions agree ($\kappa_\mu$), and
"floodlight attraction", the predicted share of headings within
$\pm45^{\circ}$ of the floodlight.

Data: J. J. Foster et al., "Light pollution forces a change in dung beetle
orientation behavior," *Current Biology* **31**(17), 3935-3942 (2021);
[doi:10.1016/j.cub.2021.06.038](https://doi.org/10.1016/j.cub.2021.06.038).
[How to cite these data](datasets.md#beetle-light-pollution).

## Method examples

Two further notebooks round out the framework: one shows when a circular
model is *not* the right tool, and one works the von Mises distribution
backwards from likelihood to behavior.

### Periodic but not circular: a 24-hour activity rhythm

<p class="unwrap-lang-row">
  <a class="unwrap-lang unwrap-lang-py" href="../notebooks/periodic_not_circular.ipynb">Python</a>
  <a class="unwrap-lang unwrap-lang-r" href="../notebooks_r/periodic_not_circular.ipynb">R</a>
</p>

Time of day repeats every 24 hours, but activity, the quantity of
interest, is a level between 0 and 1, not an angle. The periodicity belongs
in the *predictor*, not the outcome. Midnight joins the end of one day to
the start of the next, but that is continuity in time, not two names for
the same direction. So the model is a Beta GLM whose mean (logit link) and
precision (softplus link) each vary sinusoidally across the day, not a von
Mises model. The notebook simulates a 24-hour rhythm, fits the model, and
recovers the daily mean and precision curves used to simulate it. It then
fits real camera-trap detections of American black bears from Iannarilli
et al. (2025), read from the authors' repository, with a binomial GLMM
whose sine and cosine terms of the hour describe spring and fall activity.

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

This example gives two readings of the mean direction and concentration of a
von Mises model of headings. The normative reading defines a *navigation
policy*: with utility defined as the negated distance to a goal, the heading
distribution that maximizes utility in constant-length steps is exactly a von
Mises distribution centered on the goal direction, with the concentration
setting how strongly each step concentrates toward it. The notebook samples
trajectories under this policy: at zero concentration the walk is a
constant-step random walk with no net progress, while rising concentration
progressively aligns the trajectories with the goal.

The mechanistic reading asks which circuit could hold and update the
distribution. The notebook treats the animal's sense of its own heading as a
von Mises belief updated by the circular Kalman filter of Kutschireiter et
al. (2023), in which cues combine by vector addition and certainty decays
without them, and builds a small ring attractor whose bump position is the
mean direction and whose bump amplitude is the certainty. It then simulates
the spin model of Sridhar et al. (2021), which compromises between two
targets and then commits to one at an angle set jointly by its coupling
kernel and noise, and shows why a single von Mises fitted to headings toward
two possible goals reports a low concentration where a mixture is the right
model. It shows the behavior that the fitted parameters describe in the
[beetle](../notebooks/beetle_light_pollution.ipynb),
[zebra](../notebooks/zebra_group_escape.ipynb) and
[locust decision-making](../notebooks/locust_decision.ipynb) analyses.

## Before running one of these notebooks

The docs display the outputs saved in each notebook. Run it locally to
reproduce the figures with the current source. The
[Python setup guide](getting-started.md) and the
[R setup guide](getting-started-r.md) cover the environments. The
animal-behavior notebooks in both languages download their observations
from the [`jgraving/unwrap-data`](https://github.com/jgraving/unwrap-data)
repository the first time they run and reuse the local copy after that.
Python keeps it in `~/.cache/unwrap-data` (through `unwrap.datasets`), and
R in an `unwrap-data/` folder inside the repository (through
`ensure_data`, or the folder in `UNWRAP_DATA_ROOT`).
