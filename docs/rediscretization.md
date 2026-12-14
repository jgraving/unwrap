# Rediscretizing trajectories

Most headings in the worked examples come from tracked trajectories, not
from single observed bearings. The [locust marching](../notebooks/locust_alignment.ipynb),
[locust decision-making](../notebooks/locust_decision.ipynb) and
[bat homing](../notebooks/bat_homing.ipynb) studies turn each track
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

The step length is always a straight-line distance between consecutive
kept points, not a distance measured along the recorded track. The
[locust marching](../notebooks/locust_alignment.ipynb) and
[locust decision-making](../notebooks/locust_decision.ipynb) studies use
`rediscretize_trajectory` this way. The [bat homing study](../notebooks/bat_homing.ipynb)
does the same on the sphere, with 20 m of geodesic distance between
points (`rediscretize_latlon_parallel` in
[`notebooks/bat_homing/data.py`](https://github.com/jgraving/unwrap/blob/main/notebooks/bat_homing/data.py)). Every step has the same length,
so every heading has the same precision. On a bend more of the track lies
between two kept points than on a straight stretch, and turns much
sharper than one step are cut across, so the resampled path is smoother
than the recorded one. [Benhamou (2004)](https://doi.org/10.1016/j.jtbi.2004.03.016)
calls this the grazing effect: the turning angles come out more
concentrated than they would on the path itself.

## Choosing the step length

The step length is the one real decision. It trades three things against
each other.

![Three curves against step length on a log scale, from forty simulated tracks with 0.15 body lengths of tracking noise. a: heading error from tracking noise falls from 57° at a quarter body length to 2° at 6 body lengths. b: the correlation between successive headings falls from 0.98 to 0.57 at 6 body lengths and 0.16 at 24. c: the number of headings per track falls from 479 to 18 at 6 body lengths. A dashed line marks 6 body lengths.](assets/rediscretization-step-length.svg#only-light)
![Three curves against step length on a log scale, from forty simulated tracks with 0.15 body lengths of tracking noise. a: heading error from tracking noise falls from 57° at a quarter body length to 2° at 6 body lengths. b: the correlation between successive headings falls from 0.98 to 0.57 at 6 body lengths and 0.16 at 24. c: the number of headings per track falls from 479 to 18 at 6 body lengths. A dashed line marks 6 body lengths.](assets/rediscretization-step-length-dark.svg#only-dark)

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
2. Start from the animal's scale. The two locust studies use six body lengths
   (0.24 m, `STEP_LENGTH` in `unwrap.preprocess`) and the
   [bat homing study](../notebooks/bat_homing.ipynb) uses 20 m of flight
   (`spacing_m=20`).
3. Keep $L$ at least half the longest raw step. Shorter steps fall inside
   the straight lines drawn between distant fixes and produce runs of
   identical headings, which Bovet & Benhamou (1988) call artefactual
   alignments.
4. Check that $L$ is well above the tracking error, for example several
   times the spread of positions recorded while an animal is stationary.
5. Check the turning-angle correlation. Benhamou (2004) suggests
   resampling at increasing step lengths, starting near the average
   distance between fixes, and using the shortest step at which successive
   turning angles are no longer correlated. Judge "no longer correlated"
   against a null in which each animal's turns are shuffled among its own
   steps, not against zero alone (see
   [Measuring the correlation between steps](#measuring-the-correlation-between-steps)).
   Shorter steps keep more headings, so the shortest adequate step is the
   most informative.
6. Look at how many headings each animal keeps. Tracks too short for one
   step are dropped, and a long step can remove many animals.
7. Refit at about half and double the chosen $L$. If the conclusions
   change, report that sensitivity.

## Measuring the correlation between steps

Three numbers are often used for how strongly successive steps are
correlated, and directed animals make them easy to misread. An animal that
keeps heading the same way has successive headings that agree even when
each step is drawn independently of the last, so a measure can read
directedness as correlation. The way to tell them apart is to compare each
measure with a **shuffled null**: permute each animal's headings (or its
turns) among its own steps, many times, and see what the measure reads with
the animal's directedness kept but the order of its steps removed. Report
the null as a band, the range of the measure over the shuffles.

- **Heading correlation**, the mean cosine of the difference between
  successive headings. Its null rises with directedness, so for a directed
  animal most of its value is directedness, not correlation between steps.
- **Heading autocorrelation centred per animal**, the same correlation after
  subtracting each animal's mean direction (its mean resultant vector), or
  the residual autocorrelation after subtracting a fitted model's
  expectation. Its null stays at zero however directed the animal is, so it
  measures the correlation between steps that is left.
- **Turning-angle correlation**, the correlation between the sines of
  successive turns. Two successive turns share a heading, so when the
  headings are independent and concentrated the correlation is negative,
  close to −1/2, and its headings-shuffled null falls as animals become more
  directed. Shuffling each animal's turns instead keeps the persistence of
  its headings but makes successive turns independent, and that null sits at
  zero. A turning-angle correlation above the turns-shuffled null means the
  steps oversample the path, and that is the criterion for the step length.

The density–order locusts at the highest density (64 per m², 6 body-length
steps) show this, because the order of the virtual swarm changes how
directed the locusts are while the density stays fixed:

| Order | Directedness | Heading correlation (null) | Centred autocorrelation (null) | Turning-angle correlation (turns / headings shuffled) |
| --- | --- | --- | --- | --- |
| 0 | 0.57 | 0.59 (0.22) | 0.41 (−0.05) | −0.17 (0.00 / −0.18) |
| 0.4 | 0.65 | 0.68 (0.39) | 0.46 (−0.02) | −0.13 (−0.02 / −0.31) |
| 0.8 | 0.83 | 0.87 (0.74) | 0.47 (−0.02) | −0.18 (−0.02 / −0.46) |
| 1 | 0.88 | 0.89 (0.77) | 0.48 (−0.01) | −0.25 (−0.01 / −0.45) |

Directedness is the mean over locusts of each locust's mean resultant
length. The nulls are means over 200 shuffles of each locust's headings or
turns. So each measure has its own job: the turning-angle correlation
against the turns-shuffled null chooses the step length, and the centred or
residual autocorrelation against the headings-shuffled null measures how
much correlation between steps the analysis still has to account for. At
every step length the turning-angle correlation stays above the
headings-shuffled null: a longer step never makes successive headings
independent. The [Correlated steps](../notebooks/correlated_steps.ipynb)
example computes all three measures, sweeps the turning-angle correlation
over step lengths with both nulls for the locust, zebra and bat studies,
and checks what the remaining correlation does to the estimates.

## What it does not do

- **It does not make headings independent.** Spacing headings in space
  reduces short-range repetition, but successive steps can still be
  related. The models in the examples treat an animal's headings as
  conditionally independent given its parameters and do not model the
  remaining correlation between steps; the
  [Correlated steps](../notebooks/correlated_steps.ipynb) example measures
  it and its effect on the estimates. Multilevel models at least keep each
  animal's headings together, so one long track cannot pass for many
  animals.
- **It changes what a proportion means.** After resampling, the heading
  distribution describes the path, not how the animal spent its time. A
  mixture weight is a fraction of steps of travel, not a fraction of time.
- **It needs care at gaps.** Interpolating across a long tracking gap
  invents a straight path the animal may never have taken. In the [bat homing study](../notebooks/bat_homing.ipynb),
  `rediscretize_one_tag_latlon` in
  [`notebooks/bat_homing/data.py`](https://github.com/jgraving/unwrap/blob/main/notebooks/bat_homing/data.py)
  splits a track wherever fixes are too far apart in
  distance or time and restarts the walk after each gap, marking the first
  point after a gap.
- **Covariates must be carried along.** A value that belongs to the whole
  track, such as an animal's treatment group, is joined to every step of
  that track and needs nothing more. In the [bat homing study](../notebooks/bat_homing.ipynb) the
  treatment and the destination are of this kind, one per tagged bat,
  and `merge_tag_metadata` in
  [`notebooks/bat_homing/data.py`](https://github.com/jgraving/unwrap/blob/main/notebooks/bat_homing/data.py)
  joins them to the steps by tag. A value recorded
  at each fix is different, because kept points fall between raw fixes.
  A continuous value can be interpolated between the two fixes on either
  side, as `rediscretize_one_tag_latlon` in the same file does for the
  time of each kept point. A
  category recorded per fix cannot be interpolated and is taken from the
  nearest fix.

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
latitude and longitude need distances on the sphere: `rediscretize_latlon_parallel` in
[`notebooks/bat_homing/data.py`](https://github.com/jgraving/unwrap/blob/main/notebooks/bat_homing/data.py),
used by the [bat homing study](../notebooks/bat_homing.ipynb),
resamples along the geodesic, splits at
gaps, and carries the per-fix metadata. The R notebooks repeat the same
resampling inline, so the Python and R examples analyse the same headings.

The figures on this page are drawn by `tools/draw_rediscretization.py`,
which calls `rediscretize_trajectory` on simulated tracks.
