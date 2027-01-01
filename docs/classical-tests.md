# Coming from classical circular tests

If you already analyse headings with the Rayleigh test, the V test or the
Watson-Williams test, you already ask the questions that a circular GLM
answers. This page maps each test to the part of the model that answers the
same question. To see each test next to its model on simulated headings,
with code, open the example in [Python](notebooks/classical_tests.ipynb) or
[R](notebooks_r/classical_tests.ipynb), or the
[MATLAB script](api-matlab.md#classicaltestsm-every-common-test-with-its-model).

## From a test to a model term

Each classical test asks one question of one sample or one pair of samples.
In a von Mises GLM the same questions are parameters, so one fit answers all
of them and gives an estimate with an interval for each. Select a test to
see the question it asks, the model term that answers it, and what the
model adds.

<!-- Shown as a picker by docs/javascripts/lab/circle-lab.js. The table is the source. -->
<div class="uw-lab-mount" data-lab="pick" data-panel="top" data-label="Classical tests" data-art="directed,target,groups,spread,animals,slope,modes"></div>

| Classical test | Question | In the model | What the model adds |
| --- | --- | --- | --- |
| Rayleigh test | Are the headings directed at all? | Concentration: `kappa ~ 1`, reported as mean resultant length | How concentrated the headings are, with an interval, separately within animals and between animals |
| V test | Are the headings directed toward an expected direction? | Mean direction `heading ~ 1` compared with the target, or the predicted probability of a heading near the target | How far the mean direction is from the target and how much probability falls near the target |
| Watson-Williams test | Do two or more groups share a mean direction? | A treatment effect on mean direction: `heading ~ treatment` | The size of the angular difference with an interval. Adding `kappa ~ treatment` removes the assumption of equal concentration across groups |
| Wallraff test, or a test of equal concentration | Are two groups equally dispersed? | A treatment effect on concentration: `kappa ~ treatment` | The size of the change, estimated together with the change in direction |
| Second-order tests on animal means (Moore, Hotelling) | Do animals agree with each other? | Animal-specific effects: `(1 | animal)` | Every trial is used. Animals with few trials are pooled toward the population, and the between-animal concentration is estimated directly |
| Tests of paired headings, before and after a treatment | Does a treatment cause each animal to rotate? | The mean direction of each animal's rotation: `rotation ~ 1` | The size of the rotation, and how much it varies between animals |
| Circular-linear correlation | Does direction change with a continuous variable? | A slope: `heading ~ x`, `kappa ~ x` | Separate slopes for direction and concentration, and predictions at any value of `x` |
| Circular-circular correlation | Does the heading follow another direction, such as a cue? | The heading relative to that direction: `relative ~ 1` | The angle between the heading and the cue, and how closely animals follow it |
| Tests of unimodality, or fitting a mixture to pooled headings | Is there more than one preferred direction, or are some headings undirected? | A [mixture GLM](math/mixtures.md) | The mixture weight, mean direction and concentration of each component, which can vary with predictors and among animals |

The model for a two-group repeated-measures experiment answers the first six
of these tests, from the Rayleigh test to the tests of paired headings, in one fit:

In Python:

```python
import bambi as bmb
from unwrap.link.bambi import LINKS

formula = bmb.Formula(
    "heading ~ treatment + (1 + treatment | animal)",
    "kappa ~ treatment + (1 + treatment | animal)",
)
model = bmb.Model(
    formula, data, family="vonmises",
    link={"mu": "identity", "kappa": LINKS["softplus"]},
)
```

In R:

```r
form <- bf(
  heading ~ treatment + (1 + treatment | animal),
  kappa ~ treatment + (1 + treatment | animal),
  family = unwrap_von_mises
)
```

Both examples stop before fitting, because the model needs priors first.
With brms defaults in particular, treatment effects get a flat prior over
all real numbers. That does not work for a mean-direction effect: the von
Mises likelihood repeats every full turn, so with a flat prior the posterior
repeats forever too and cannot be normalized to a probability distribution. [Choosing priors](priors.md) gives priors for each term. The
[Python](api.md#model-formulas-with-bambi) and
[R](api-r.md#model-formulas-with-brms) references show complete calls.

If you use the CircStat toolbox in MATLAB, the
[MATLAB guide](api-matlab.md#if-you-use-circstat) lists the script and the
model for each of its common tests.

## A p-value and an estimate side by side

Both columns below come from the same simulated headings. Change the number of
animals and the true rotation, and compare what each column tells you.

<!-- Interactive figure (docs/javascripts/lab/lessons.js). -->
<div class="uw-lab-mount" data-lab="tests"></div>

<!-- Shown as buttons by docs/javascripts/lab/lessons.js. The text below is the source. -->
<div class="uw-lab-mount" data-lab="question" data-answer="3"></div>

A Watson-Williams test of two groups gives p = 0.40. What can you conclude about the treatment?

- **It does not rotate the animals.** A large p-value is also common when there is a real rotation and too few animals to detect it.
- **It probably rotates them by 40%.** A p-value is not the size of an effect.
- **Not much without an interval for the rotation.** If the interval is narrow and close to 0°, any rotation is small. If the interval is wide, the headings still allow a large one.

## When a classical test is enough

A standalone test is a reasonable choice when you have one independent
heading per animal, one question, and no predictors beyond a single
grouping. A model becomes worth the extra work when any of these holds:

- Animals were measured more than once.
- You want to know how large an effect is, and not only whether one exists.
- A treatment could change direction, concentration, or both.
- You have a continuous predictor, or more than one predictor.
- Headings may have more than one mode, or some of them may be undirected.

Next, [choose a model](choose-a-model.md) for your design, or see
[how to report a fitted model](reporting.md).
