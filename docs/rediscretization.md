# Rediscretizing trajectories

Most headings in the worked examples come from tracked trajectories, not
from single observed bearings. The locust and bat studies turn each track
into headings by **rediscretizing** it: resampling the track so that
successive points are a fixed distance apart, then taking the direction of
each step as one heading. This page explains why, shows how the resampling
works, and covers how to choose the step length.

## Why not use every tracking fix

A tracker records positions at a constant time interval: every video frame,
or every GPS fix. The heading between two consecutive fixes is easy to
compute, but a model fitted to those headings is answering a different
question from the one usually asked.

- **Time, not travel, sets the weight.** Each fix contributes one heading,
  so an animal contributes headings in proportion to how long it was
  tracked. A slow stretch of path contributes more headings than a fast
  stretch of the same length.
- **Pauses are pure noise.** While an animal stands still its true
  displacement is zero, and the direction between consecutive fixes is set
  by tracking error alone. A long pause adds many headings spread around
  the whole circle.
- **Short steps magnify tracking error.** A positional error of a fixed
  size changes the direction of a short displacement far more than the
  direction of a long one.
- **Dense fixes repeat each other.** Consecutive frames describe nearly
  the same movement, so many headings carry little more information than
  one, and the model treats them as if they were separate observations.
- **Results depend on the recording rate.** Doubling the frame rate
  roughly doubles the number of headings and changes their spread, so
  studies or animals recorded at different rates are not comparable.

Rediscretization fixes the unit of observation in space instead of time.
Each heading is the direction of one step of the same length, so a stretch
of path contributes the same number of headings however fast the animal
covered it, and a pause contributes none.

![a: one simulated track recorded every 0.1 seconds, with a slow stretch and a 120-fix pause, drawn beside the same track resampled every 6 body lengths. b: the 594 headings between consecutive fixes spread around the whole circle, with a mean resultant length of 0.59. c: the 25 headings of the resampled steps cluster near 0°, with a mean resultant length of 0.90.](assets/rediscretization-why.svg#only-light)
![a: one simulated track recorded every 0.1 seconds, with a slow stretch and a 120-fix pause, drawn beside the same track resampled every 6 body lengths. b: the 594 headings between consecutive fixes spread around the whole circle, with a mean resultant length of 0.59. c: the 25 headings of the resampled steps cluster near 0°, with a mean resultant length of 0.90.](assets/rediscretization-why-dark.svg#only-dark)

The track above is simulated, and the animal heads up the page throughout.
The headings from every fix (b) are much more dispersed than the animal's
movement, because the pause and the slow stretch add many short, noisy
displacements. Resampled at a fixed step (c), the same track gives far
fewer headings, and their spread reflects the path rather than the
tracker. Fitting a von Mises model to (b) would understate the
concentration and overstate the amount of data.

## How the resampling works

`unwrap.preprocess.rediscretize_trajectory` follows the spatial
rediscretization of [Bovet & Benhamou
(1988)](https://doi.org/10.1016/S0022-5193(88)80038-9). They pointed out
that the steps between recorded fixes come from the animal's speed
combined with the recorder's sampling rate, not from anything the animal
does, and resampled paths with a constant step length so that the result
no longer depends on the recording equipment. Their algorithm starts at
the first fix and looks for the first point along the path exactly $R$
away in a straight line, then repeats from that point. Here that step
length is called $L$.

![a: irregular raw fixes on a curved track, joined by straight lines and filled with closely spaced points. b: starting from the first fix, a circle of radius L, the step length, is drawn, and the next kept point is where the track crosses it; this repeats from each kept point. c: the kept points joined by equal arrows, with the compass angle θ of one arrow marked.](assets/rediscretization-how.svg#only-light)
![a: irregular raw fixes on a curved track, joined by straight lines and filled with closely spaced points. b: starting from the first fix, a circle of radius L, the step length, is drawn, and the next kept point is where the track crosses it; this repeats from each kept point. c: the kept points joined by equal arrows, with the compass angle θ of one arrow marked.](assets/rediscretization-how-dark.svg#only-dark)

1. **Fill in the track (a).** Consecutive raw fixes are joined by straight
   lines, and each line is filled with points no more than `tolerance`
   apart. This lets the walk land between raw fixes.
2. **Step to the circle (b).** Starting from the first fix, the next kept
   point is the filled-in point whose straight-line distance from the
   current point is closest to the step length $L$, searching forward
   along the track only. That is where the track crosses a circle of
   radius $L$ around the current point. The walk then repeats from the new
   point.
3. **Stop at the end.** The walk stops when no remaining point is at least
   $L$ − `tolerance` away. The leftover piece of track shorter than one
   step is dropped.
4. **One heading per step (c).** Each pair of consecutive kept points
   gives a displacement $(\Delta x, \Delta y)$ and one heading,
   $\operatorname{atan2}(\Delta y, \Delta x)$ in the package's Cartesian
   convention (zero along $+x$, anticlockwise). The figures on this page
   show compass bearings instead, as described in
   [Angle basics](angle-basics.md).

### Straight-line separation or distance along the path

A step of length $L$ can be measured in two ways, and the examples use
both.

![The same winding track resampled with a step of 6. a: measured as straight-line separation, 8 steps whose arrows cut across the bends. b: measured as distance along the path, 9 steps, shorter than 6 on the bends because the path between the points is curved.](assets/rediscretization-chord-arc.svg#only-light)
![The same winding track resampled with a step of 6. a: measured as straight-line separation, 8 steps whose arrows cut across the bends. b: measured as distance along the path, 9 steps, shorter than 6 on the bends because the path between the points is curved.](assets/rediscretization-chord-arc-dark.svg#only-dark)

- **Straight-line separation** (a) is what `rediscretize_trajectory` does
  and what the two locust studies use. Every step has the same length, so
  every heading has the same precision. On a bend more path lies between
  the kept points, so a tight turn can be cut short.
- **Distance along the path** (b) places a point after every $L$ of
  travel, measured along the recorded track. The bat study uses this,
  with 60 m of travel along the great circle between GPS fixes
  (`notebooks/goldshtein_bats_preprocess.py`). Every heading stands for
  the same distance travelled. On a bend the straight displacement
  between points is shorter than $L$.

On fairly straight paths the two give nearly the same headings. They
differ where the path bends on the scale of the step, and then neither is
wrong: they define the observation slightly differently, and the methods
should say which was used. With either method, turns much sharper than
one step are cut across, so the resampled path is smoother than the
recorded one. [Benhamou (2004)](https://doi.org/10.1016/j.jtbi.2004.03.016)
calls this the grazing effect: the turning angles come out more
concentrated than they would on the path itself.

## Choosing the step length

The step length is the one real decision. It trades three things against
each other.

![Three curves against step length on a log scale, from forty simulated tracks with 0.15 body lengths of tracking noise. a: heading error from tracking noise falls from 57° at a quarter body length to 2° at 6 body lengths. b: the correlation between successive headings falls from 0.98 to 0.58 at 6 body lengths and 0.23 at 24. c: the number of headings per track falls from 478 to 19 at 6 body lengths. A dashed line marks 6 body lengths.](assets/rediscretization-step-length.svg#only-light)
![Three curves against step length on a log scale, from forty simulated tracks with 0.15 body lengths of tracking noise. a: heading error from tracking noise falls from 57° at a quarter body length to 2° at 6 body lengths. b: the correlation between successive headings falls from 0.98 to 0.58 at 6 body lengths and 0.23 at 24. c: the number of headings per track falls from 478 to 19 at 6 body lengths. A dashed line marks 6 body lengths.](assets/rediscretization-step-length-dark.svg#only-dark)

- **Tracking error (a).** A heading's error from positional noise shrinks
  roughly in proportion to $1/L$. Choose $L$ several times larger than the
  tracking error, so that the step direction reflects movement and not
  the tracker.
- **Dependence between headings (b).** Successive headings along a path
  are correlated, because animals turn gradually. Longer steps reduce that
  correlation. Benhamou (2004) shows the same for turning angles: on a
  path recorded at a high rate, successive turns tend to go the same way,
  and resampling at a larger scale removes that dependence.
- **Number of headings and resolution (c).** The number of headings falls
  in proportion to $1/L$, and changes of direction shorter than one step
  are averaged away. Steps much longer than the turns you care about hide
  the behaviour you want to study.

The curves come from a simulated animal, and their numbers depend on its
assumed noise and turning. For real data, a practical recipe is:

1. Record at the highest rate the tracker allows. A coarse recording
   forces a long step, which loses detail and leaves fewer headings
   (Bovet & Benhamou 1988).
2. Start from the animal's scale. The locust studies use six body lengths
   (0.24 m) and the bat study 60 m of flight.
3. Keep $L$ at least half the longest raw step. Shorter steps fall inside
   the straight lines drawn between distant fixes and produce runs of
   identical headings, which Bovet & Benhamou (1988) call artefactual
   alignments.
4. Check that $L$ is well above the tracking error, for example several
   times the spread of positions recorded while an animal is stationary.
5. Check the dependence. Benhamou (2004) suggests resampling at
   increasing step lengths, starting near the average distance between
   fixes, and using the shortest step at which successive turning angles
   are no longer significantly correlated. Shorter steps keep more
   headings, so the shortest adequate step is the most informative.
6. Look at how many headings each animal keeps. Tracks too short for one
   step are dropped, and a long step can remove many animals.
7. Refit at about half and double the chosen $L$. If the conclusions
   change, report that sensitivity.

## What it does not do

- **It does not make headings independent.** Spacing headings in space
  reduces short-range repetition, but successive steps can still be
  related. The models in the examples treat an animal's headings as
  conditionally independent given its parameters and do not model the
  remaining serial dependence. Multilevel models at least keep each
  animal's headings together, so one long track cannot pass for many
  animals.
- **It changes what a proportion means.** After resampling, the heading
  distribution describes the path, not how the animal spent its time. A
  mixture weight is a fraction of steps of travel, not a fraction of time.
- **It needs care at gaps.** Interpolating across a long tracking gap
  invents a straight path the animal may never have taken. The bat
  preprocessing splits a track wherever fixes are too far apart in
  distance or time and restarts the walk after each gap, marking the first
  point after a gap.
- **Covariates must be carried along.** Kept points fall between raw
  fixes, so any per-fix value has to be interpolated (time, linearly) or
  taken from the nearest fix (categorical states), as the bat
  preprocessing does.

## In code

```python
import warnings
import numpy as np
from unwrap.preprocess import rediscretize_trajectory

with warnings.catch_warnings():
    warnings.simplefilter("error", RuntimeWarning)   # fail on a truncated track
    xs, ys = rediscretize_trajectory(x, y, step_length=0.24)
headings = np.arctan2(np.diff(ys), np.diff(xs))      # radians, one per step
```

Keep `tolerance` well below the step length. The default is `1e-4` in the
units of `x` and `y`. For a whole dataset of tracks,
`rediscretize_parallel` applies this to every animal in parallel. See
[Trajectory rediscretization](api.md#trajectory-rediscretization-unwrappreprocess)
in the Python API guide for its arguments and outputs. GPS tracks in
latitude and longitude need distances on the sphere: the bat example's
`rediscretize_latlon_parallel` resamples along the geodesic, splits at
gaps, and carries the per-fix metadata. The R notebooks repeat the same
resampling inline, so the Python and R examples analyse the same headings.

The figures on this page are drawn by `tools/draw_rediscretization.py`,
which calls `rediscretize_trajectory` on simulated tracks.
