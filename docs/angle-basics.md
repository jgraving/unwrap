# Circular data basics

Imagine marking the direction each beetle takes as it leaves a round arena.
Two beetles leave at 350° and 10° relative to a light. Both walk nearly
toward it, only 20° apart. Ordinary statistics would say their average
heading is 180°, directly *away* from the light. This page explains why
that happens and what to compute instead.

## A full turn brings you back to the same direction

Cut a paper ring at 0° and lay it flat. The two marks sit at opposite ends
of the strip, and their arithmetic mean lands in the middle, at 180°. Cut
the same ring at −180° instead and the marks sit side by side at −10° and
10°, with an arithmetic mean of 0°. Nothing about the beetles changed. Only
the place where we cut the ring did.

![Headings at 350° and 10° sit at opposite ends of a strip cut at 0°, where their arithmetic mean is 180°, and side by side on a strip cut at −180°, where it is 0°. On the circle they are 20° apart and their circular mean is 0°.](assets/angle-basics.svg)

Every way of writing an angle as a single number has a seam somewhere,
and any method that treats the number as a point on a line breaks at that
seam. A direction repeats every full turn, so −10°, 350° and 710° all mark
the same point on the circle. Circular statistics avoid the seam by working
with the circle itself.

A count of **turns made** is a different measurement. A beetle that spins
twice before leaving has the same final heading as one that leaves
immediately. If total rotation matters to your question, record it
separately as an ordinary number.

## An angle as a two-dimensional arrow

The way around the seam is to stop treating a heading as one number. Draw
it as an arrow of length one from the center of the arena to the rim. The
arrow has two coordinates: how far it points to the right, $\cos\theta$,
and how far it points up, $\sin\theta$. Those two numbers have no seam.
Headings of 350° and −10° give exactly the same arrow.

![Left: an arrow at 60° has horizontal component cos 60° = 0.50 and vertical component sin 60° = 0.87. Middle and right: the same arrow is 60° anticlockwise from the right in Cartesian angles, or 30° clockwise from north as a compass bearing.](assets/angle-conventions.svg)

To recover the angle from an arrow, use $\operatorname{atan2}(y,x)$. Unlike
$\arctan(y/x)$, it looks at the signs of both coordinates, so it can tell
apart arrows pointing into opposite quadrants.

## Where do the headings point, and how tightly do they cluster?

To average headings, average their arrows. Add up the horizontal
components, add up the vertical components, and divide each sum by the
number of headings:

$$
C=\frac{1}{n}\sum_i\cos\theta_i,\qquad
S=\frac{1}{n}\sum_i\sin\theta_i.
$$

The arrow from the center to $(C,S)$ is the **mean resultant vector**. It
carries two separate pieces of information.

- Its **direction**, $\operatorname{atan2}(S,C)$, is the **circular mean**.
  It answers *where* the headings point. For the two beetles, the vertical
  components (+0.17 and −0.17) cancel, the horizontal components are both
  0.985, and the mean arrow points straight at the light. The answer does
  not depend on where we cut the ring.
- Its **length**, $\bar R=\sqrt{C^2+S^2}$, is the **mean resultant length**
  (MRL). It answers *how consistently* the headings point that way. It runs
  from 1, when every heading is identical, down to 0, when the arrows
  cancel completely.

![Three pairs of headings at ±10°, ±60° and ±90°. Their mean arrows shrink from length 0.98 to 0.50 to zero.](assets/mean-resultant.svg)

Spreading a pair of headings apart shortens their mean arrow. At ±60° each
arrow contributes 0.5 toward the light, so the MRL is 0.5. At ±90° the two
arrows point in opposite directions and cancel exactly. The MRL is zero,
and the mean direction is undefined because a zero-length arrow points
nowhere.

### A low MRL does not tell you which pattern you have

An MRL near zero means that the arrows cancel. That happens when headings
are scattered all around the circle, but it also happens when animals
split into two tight groups heading in opposite directions. The two
situations call for very different biological interpretations.

![Twenty headings in one cluster have an MRL of 0.91. Twenty headings scattered around the circle and twenty headings in two opposite clusters both have an MRL close to zero.](assets/angle-same-mrl.svg)

Plot the headings before summarizing them with a mean direction and an
MRL. If the data look like the right-hand panel, consider a
[two-component mixture](math/mixtures.md#two-competing-directions-a-two-component-von-mises-mixture)
instead of a single mean direction.

## Choose a reference and convert to radians

Pick one zero direction and one positive direction of rotation, and use
them for every observation. The figures on this page use Cartesian angles,
with zero to the right and positive values anticlockwise. Compass bearings
put zero at north and increase clockwise. The
[Bayesian](bayes-basics.md) and [regression](regression-basics.md) pages
use compass bearings. Either works, as long as you do not mix them. To
convert a compass bearing to a Cartesian angle in radians, use
$\theta_{\mathrm{cart}}=\pi/2-\theta_{\mathrm{compass}}$.

Often the interesting quantity is the heading *relative to a cue*. Subtract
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

**Try it.** Add 40° to each observed heading. The mean direction rotates
by 40° and the MRL stays the same, because rotating every arrow does not
change how well they agree. Next try 300° and 60° with the cue at zero.
The mean direction stays near 0° and the MRL falls to 0.5.

## From summaries to a model

The circular mean and MRL describe a sample. To ask how a cue or a
predictor *changes* those two features, we need a probability model for
headings. The [von Mises distribution](math/von-mises.md) plays the role
of the normal distribution on the circle. Its mean direction $\mu$ says
where headings cluster, and its concentration $\kappa$ says how tightly.
A larger $\kappa$ corresponds to a longer expected mean arrow, as the
[concentration guide](math/von-mises.md#concentration-and-circular-variation)
shows.

Next, see how [Bayesian inference](bayes-basics.md) learns a mean
direction from a few headings, and how a
[circular regression](regression-basics.md) lets a predictor turn and
tighten the heading distribution. To fit one yourself, work through the
regression tutorial in [Python](../notebooks/circular_regression.ipynb) or
[R](../notebooks_r/circular_regression.ipynb).
