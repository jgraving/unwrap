# Coming from classical circular tests

If you already analyse headings with the Rayleigh test, the V test or the
Watson-Williams test, you already ask the questions that a circular GLM
answers. This page maps each test to the part of the model that answers the
same question, and runs the tests and the model side by side on one dataset.

## From a test to a model term

Each classical test asks one question of one sample or one pair of samples.
In a von Mises GLM the same questions are parameters, so one fit answers all
of them and gives an estimate with an interval for each.

| Classical test | Question | In the model | What the model adds |
| --- | --- | --- | --- |
| Rayleigh test | Are the headings directed at all? | Concentration: `kappa ~ 1`, reported as mean resultant length | How concentrated the headings are, with an interval, separately within animals and between animals |
| V test | Are the headings directed toward an expected direction? | Mean direction `heading ~ 1` compared with the target, or the predicted probability of a heading near the target | How far the mean direction is from the target and how much probability falls near the target |
| Watson-Williams test | Do two or more groups share a mean direction? | A treatment effect on mean direction: `heading ~ treatment` | The size of the angular difference with an interval. No assumption of equal concentration across groups |
| Wallraff test, or a test of equal concentration | Are two groups equally dispersed? | A treatment effect on concentration: `kappa ~ treatment` | The size of the change, estimated together with the change in direction |
| Second-order tests on animal means (Moore, Hotelling) | Do animals agree with each other? | Animal-specific effects: `(1 | animal)` | Every trial is used. Animals with few trials are pooled toward the population, and between-animal agreement is estimated directly |
| Circular-linear correlation | Does direction change with a continuous variable? | A slope: `heading ~ x`, `kappa ~ x` | Separate slopes for direction and concentration, and predictions at any value of `x` |
| Tests of unimodality, or fitting a mixture to pooled headings | Is there more than one preferred direction, or an undirected fraction? | A [mixture GLM](math/mixtures.md) | Component directions and weights that can vary with predictors and among animals |

The model for a two-group repeated-measures experiment covers the first five
rows in one fit:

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
fit <- brm(form, data = data, stanvars = stan_unwrap_fun,
           backend = "cmdstanr")
```

Set priors before fitting ([Choosing priors](priors.md)). The
[Python API guide](api.md#model-formulas-with-bambi) and the
[R API guide](api-r.md#the-von-mises-family) show complete calls.

## Worked comparison: dung beetles under a floodlight

In the [beetle example](examples.md#artificial-light-reorients-nocturnal-dung-beetles), ten dung beetles each left a circular
arena ten times with a floodlight off and ten times with the floodlight on
(196 exit bearings, four missing). The floodlight stood to the
south-southwest, at a nominal bearing of 202.5°.

A classical analysis of this design has to choose a level. Pooling all
exits treats ten exits from one beetle as ten independent beetles. Reducing
each beetle to its mean bearing respects the design but discards the
within-beetle scatter and leaves ten data points per condition. The table
shows both choices next to the multilevel model, which uses every exit and
keeps the two levels apart. Model values are posterior means with 90%
highest-density intervals.

| Question | Test | Pooled exits | Beetle means | Multilevel von Mises GLM |
| --- | --- | --- | --- | --- |
| Directed, light off? | Rayleigh | *r* = 0.16, *p* = 0.080 | *r* = 0.22, *p* = 0.64 | Within beetles: 0.89 [0.87, 0.91]. Between beetles: 0.28 [0.22, 0.35] |
| Directed, light on? | Rayleigh | *r* = 0.87, *p* < 0.001 | *r* = 0.92, *p* < 0.001 | Within beetles: 0.92 [0.90, 0.94]. Between beetles: 0.89 [0.86, 0.93] |
| Toward the floodlight, light off? | V | *u* = 0.68, *p* = 0.25 | *u* = 0.29, *p* = 0.38 | Probability of an exit within 45° of the floodlight: 0.23 [0.00, 0.57] |
| Toward the floodlight, light on? | V | *u* = 12.0, *p* < 0.001 | *u* = 4.10, *p* < 0.001 | Probability of an exit within 45° of the floodlight: 0.78 [0.46, 0.97] |
| Does the light change mean direction? | Watson-Williams | *F*(1, 194) = 30.0, *p* < 0.001 | *F*(1, 18) = 3.76, *p* = 0.068 | Shift of 72° [49°, 96°] clockwise, toward the floodlight |
| Does the light change dispersion? | Wallraff | *U* = 1221, *p* < 0.001 | *U* = 13, *p* = 0.006 | Within beetles: +0.03 [0.01, 0.05]. Between beetles: +0.61 [0.53, 0.69] |

Concentrations in the model column are mean resultant lengths, on the same
0 to 1 scale as *r*.

Three things stand out.

**The answer depends on the level you choose.** The Watson-Williams test
gives *p* < 0.001 on pooled exits and *p* = 0.068 on beetle means. Neither
is wrong arithmetic. The pooled test counts 196 exits as independent
observations, and the test on means has 20. The model does not ask you to
choose: the model estimates the shift from every exit while treating exits
from one beetle as related.

**A single resultant length mixes two kinds of scatter.** With the light
off, the Rayleigh test finds no significant orientation at either level. Yet
every beetle was strongly oriented, with resultant lengths between 0.74 and
0.99 across its own ten exits. Beetles kept their own bearings, and those
bearings differed among beetles. The model reports these separately: high
concentration within beetles (0.89) and low agreement between beetles
(0.28). The floodlight then barely changes concentration within beetles
(+0.03) and strongly aligns beetles with each other (+0.61). The Wallraff
test detects a change in dispersion but cannot say which level changed.

**Tests return a decision, and the model returns a size.** The V test says
that beetles headed toward the floodlight with the light on. The model says
how much: about 78% of exits within 45° of the floodlight, against 23%
with the light off, and the model also shows how uncertain that
population-level number is with ten beetles.

One assumption also deserves a check. The Watson-Williams test assumes that
both samples share one concentration and that the concentration is high.
Here the light-off sample is much more dispersed than the light-on sample,
so the test's *F* distribution is approximate at best. The model estimates a
separate concentration for each condition.

The script
[`notebooks/beetles_classical_tests.py`](https://github.com/jgraving/unwrap/blob/main/notebooks/beetles_classical_tests.py)
reproduces every number in the table from the published bearings and the
saved fit. The model is fitted in the beetle notebook
([Python](../notebooks/beetles.ipynb), [R](../notebooks_r/beetles.ipynb)).

## When a classical test is enough

A standalone test is a reasonable choice when you have one independent
heading per animal, one question, and no predictors beyond a single
grouping. A model becomes worth the extra work when any of these holds:

- Animals were measured more than once.
- You want to know how large an effect is, and not only whether one exists.
- A treatment could change direction, concentration, or both.
- You have a continuous predictor, or more than one predictor.
- Headings may have more than one mode, or an undirected fraction.

Next, [choose a model](choose-a-model.md) for your design, or see
[how to report a fitted model](reporting.md).
