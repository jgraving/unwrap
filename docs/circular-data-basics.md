# Circular data basics

Angles are periodic, so 0° and 360° are the same direction. Statistics that
treat an angle as a number on a line ignore this. Take two beetles leaving
an arena at 350° and 10° relative to a light. Both headings are within 10°
of the light, but their arithmetic mean is 180°, directly away from it.
This page explains why and what to compute instead.

## Angles are periodic

To write an angle as a single number you have to choose where the circle is
cut. On $[0°,360°)$ the two headings are 350° and 10°, and their arithmetic
mean is 180°. On $[-180°,180°)$ they are −10° and 10°, and the arithmetic
mean is 0°. The data are the same in both cases, and only the cut moved.

![Headings at 350° and 10° sit at opposite ends of a strip cut at 0°, where their arithmetic mean is 180°, and side by side on a strip cut at −180°, where it is 0°. On the circle they are 20° apart and their circular mean is 0°.](assets/angle-basics.svg#only-light)
![Headings at 350° and 10° sit at opposite ends of a strip cut at 0°, where their arithmetic mean is 180°, and side by side on a strip cut at −180°, where it is 0°. On the circle they are 20° apart and their circular mean is 0°.](assets/angle-basics-dark.svg#only-dark)

Any one-number representation of an angle has a discontinuity somewhere,
and methods that treat the number as a point on a line fail near it. A
direction repeats every full turn, so −10°, 350° and 710° are the same
direction. Circular statistics avoid the discontinuity by working on the
circle itself.

Total rotation is a different measurement. A beetle that spins twice before
leaving has the same final heading as one that leaves immediately. If
accumulated rotation matters for your question, record it separately as an
ordinary linear variable.

## Angles as unit vectors

Represent a heading $\theta$ as the unit vector
$(\cos\theta,\sin\theta)$. Both components change continuously with
$\theta$, so there is no discontinuity, and headings of 350° and −10° give
exactly the same vector.

![Left: an arrow at 60° has horizontal component cos 60° = 0.50 and vertical component sin 60° = 0.87. Middle and right: the same arrow is 60° anticlockwise from the right in Cartesian angles, or 30° clockwise from north as a compass bearing.](assets/angle-conventions.svg#only-light)
![Left: an arrow at 60° has horizontal component cos 60° = 0.50 and vertical component sin 60° = 0.87. Middle and right: the same arrow is 60° anticlockwise from the right in Cartesian angles, or 30° clockwise from north as a compass bearing.](assets/angle-conventions-dark.svg#only-dark)

The angle is recovered with $\operatorname{atan2}(y,x)$. Unlike
$\arctan(y/x)$, it uses the signs of both components, so it distinguishes
vectors in opposite quadrants.

## Mean direction and mean resultant length

Average the unit vectors component by component:

$$
C=\frac{1}{n}\sum_i\cos\theta_i,\qquad
S=\frac{1}{n}\sum_i\sin\theta_i.
$$

The vector $(C,S)$ is the **mean resultant vector**, and it carries two
separate pieces of information.

- Its direction, $\operatorname{atan2}(S,C)$, is the **circular mean**.
  For the two beetles the sine components (+0.17 and −0.17) cancel, the
  cosine components are both 0.985, and the mean direction is 0°, toward the
  light. The result does not depend on where the circle is cut.
- Its length, $\bar R=\sqrt{C^2+S^2}$, is the **mean resultant length**
  (MRL). It measures how concentrated the headings are, from 1 when every
  heading is identical down to 0 when the vectors cancel.

![Three pairs of headings at ±10°, ±60° and ±90°. Their mean arrows shrink from length 0.98 to 0.50 to zero.](assets/mean-resultant.svg#only-light)
![Three pairs of headings at ±10°, ±60° and ±90°. Their mean arrows shrink from length 0.98 to 0.50 to zero.](assets/mean-resultant-dark.svg#only-dark)

<div class="uw-lab-mount" data-lab="resultant"></div>

Spreading the headings apart shortens the resultant. At ±60° each vector
contributes $\cos 60°=0.5$ along the mean, so the MRL is 0.5. At ±90° the
vectors cancel exactly, the MRL is zero, and the mean direction is
undefined.

### A low MRL does not tell you which pattern you have

An MRL near zero only says that the vectors cancel. Headings spread all
around the circle give a low MRL, and so do two tight clusters in
opposite directions. These call for very different biological
interpretations.

![Twenty headings in one cluster have an MRL of 0.91. Twenty headings scattered around the circle and twenty headings in two opposite clusters both have an MRL close to zero.](assets/angle-same-mrl.svg#only-light)
![Twenty headings in one cluster have an MRL of 0.91. Twenty headings scattered around the circle and twenty headings in two opposite clusters both have an MRL close to zero.](assets/angle-same-mrl-dark.svg#only-dark)

Plot the headings before summarizing them with a mean direction and an
MRL. If the data look like two opposite clusters, consider a
[two-component mixture](math/mixtures.md#two-competing-directions-a-two-component-von-mises-mixture)
instead of a single mean direction.

## Choose a reference and convert to radians

Pick one zero direction and one positive direction of rotation, and use
them for every observation. The figures on this page use Cartesian angles,
with zero to the right and positive values anticlockwise. Compass bearings
put zero at north and increase clockwise, and the
[Bayesian](bayes-basics.md) and [regression](regression-basics.md) pages
use them. Either works as long as you do not mix them. To convert a compass
bearing to a Cartesian angle in radians, use
$\theta_{\mathrm{cart}}=\pi/2-\theta_{\mathrm{compass}}$.

Often the quantity of interest is the heading relative to a cue. Subtract
the cue bearing from each heading in the same convention, then **wrap** the
difference back into one full turn. A compass heading of 10° with a cue at
350° is 20° clockwise of the cue, not −340°.

In Python, convert degrees to radians and use `circular_modulo` to wrap
differences into $[-\pi,\pi)$. This example uses the light as zero.

```python
import numpy as np
from unwrap.link.numpy import circular_modulo

heading_deg = np.array([350, 10])
cue_deg = 0
relative = circular_modulo(np.deg2rad(heading_deg - cue_deg))
print(np.rad2deg(relative).round(1))  # [-10.  10.]

c, s = np.cos(relative).mean(), np.sin(relative).mean()
mrl = np.hypot(c, s)
print(round(mrl, 3))  # 0.985
if mrl > 1e-12:  # a zero-length mean arrow has no direction
    print(round(np.rad2deg(np.arctan2(s, c)), 1))  # about 0°
```

Adding 40° to every heading rotates the mean direction by 40° and leaves
the MRL unchanged, because a rotation does not change how well the vectors
agree. Headings of 300° and 60° with the cue at zero give a mean direction
of 0° and an MRL of 0.5.

## From summaries to a model

The circular mean and MRL describe a sample. Estimating how a cue or a
predictor changes them needs a probability model for headings. The
[von Mises distribution](math/von-mises.md) is the circular analogue of the
normal distribution. Its mean direction $\mu$ sets where headings cluster,
and its concentration $\kappa$ sets how tightly. A larger $\kappa$
corresponds to a longer expected mean resultant, as the
[concentration guide](math/von-mises.md#concentration-and-circular-variation)
shows.

Next, see how [Bayesian inference](bayes-basics.md) estimates a mean direction
from a few headings, and how a [circular regression](regression-basics.md)
describes how a predictor rotates and concentrates the heading distribution.
To fit one yourself, work through the regression tutorial in
[Python](../notebooks/circular_regression.ipynb) or
[R](../notebooks_r/circular_regression.ipynb).