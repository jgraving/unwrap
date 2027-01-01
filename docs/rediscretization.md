# Rediscretizing trajectories

Most headings in the worked examples come from tracked trajectories, not
from single observed bearings. The [locust marching](../notebooks/locust_marching.ipynb),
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

### Try it on a track

<!-- Interactive figure (docs/javascripts/lab/lessons.js). -->
<div class="uw-lab-mount" data-lab="steps"></div>

## How the resampling works

`unwrap.trajectory.rediscretize_trajectory` follows the spatial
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
   point is the first filled-in point at least the step length $L$ away
   from the current point in a straight line, searching forward along the
   track. That is where the track first crosses a circle of radius $L$
   around the current point. The walk then repeats from the new point.
3. **Stop at the end.** The walk stops when the track never leaves the
   circle again. The leftover piece of track shorter than one
   step is dropped.
4. **One heading per step (c).** Each pair of consecutive kept points
   gives a displacement $(\Delta x, \Delta y)$ and one heading,
   $\operatorname{atan2}(\Delta y, \Delta x)$ in the package's Cartesian
   convention (zero along $+x$, anticlockwise). The figures on this page
   show compass bearings instead, as described in
   [Angle basics](circular-data-basics.md).

The step length is always a straight-line distance between consecutive
kept points, not a distance measured along the recorded track. Taking the
*first* crossing matters on a path that comes back near itself. Whatever a
step passes over happened within one step length of its start, so a larger
loop is always walked. A rule that searches the rest of the path for the
point closest to $L$ away can pick a later crossing and lose the whole loop.
The [bat homing study](../notebooks/bat_homing.ipynb)
does the same in latitude and longitude, with 20 m of geodesic distance between
points (`rediscretize_latlon`). Every step has the same length,
so every heading has the same precision. On a bend more of the track lies
between two kept points than on a straight stretch, and turns much
sharper than one step are cut across, so the resampled path is smoother
than the recorded one. [Benhamou (2004)](https://doi.org/10.1016/j.jtbi.2004.03.016)
calls this the grazing effect: the turning angles come out more
concentrated than they would on the path itself.

## Choosing the step length

The step length is the one real decision. It trades three things against
each other.

![Three curves against step length on a log scale, from forty simulated tracks with 0.15 body lengths of tracking noise. a: heading error from tracking noise falls from 56° at a quarter body length to 2° at 6 body lengths. b: the turning-angle correlation falls from 0.28 at a quarter body length into a grey band for the same turns shuffled within each track, first at 4 body lengths, and is negative beyond. c: the number of headings per track falls from 469 to 18 at 6 body lengths. A dashed line marks 6 body lengths.](assets/rediscretization-step-length.svg#only-light)
![Three curves against step length on a log scale, from forty simulated tracks with 0.15 body lengths of tracking noise. a: heading error from tracking noise falls from 56° at a quarter body length to 2° at 6 body lengths. b: the turning-angle correlation falls from 0.28 at a quarter body length into a grey band for the same turns shuffled within each track, first at 4 body lengths, and is negative beyond. c: the number of headings per track falls from 469 to 18 at 6 body lengths. A dashed line marks 6 body lengths.](assets/rediscretization-step-length-dark.svg#only-dark)

- **Tracking error (a).** A heading's error from positional noise shrinks
  roughly in proportion to $1/L$. Choose $L$ several times larger than the
  tracking error, so that the step direction reflects movement and not
  the tracker.
- **Correlation between steps (b).** On a short step an animal that turns
  gradually is caught halfway through each turn, so successive turns go the
  same way and their correlation is positive. Once the steps are longer than
  a typical turn, that correlation drops to what the same turns give in a
  random order (the grey band). Benhamou (2004) uses this to choose the
  step: the shortest step whose turning-angle correlation is inside that
  band. Here that is 4 body lengths. Where the first step starts is
  arbitrary, so the correlation is averaged over ten starting points along
  the path. The correlation between headings
  cannot do this job: a directed animal's successive headings point the
  same way even when every step is independent, so heading correlation is
  high on any directed path, whatever the step length. A turn is the
  change in heading from one step to the next, so the animal's overall
  direction drops out of it. The figure in
  [Measuring the correlation between steps](#measuring-the-correlation-between-steps)
  shows the difference.
- **Number of headings and resolution (c).** The number of headings falls
  in proportion to $1/L$, and changes of direction shorter than one step
  are averaged away. Steps much longer than the turns you care about hide
  the behaviour you want to study.

The curves come from a simulated animal, and their numbers depend on its
assumed noise and turning. For real data, a practical recipe is:

1. Record at the highest rate the tracker allows. A coarse recording
   forces a long step, which loses detail and leaves fewer headings
   (Bovet & Benhamou 1988).
2. Start from the animal's scale. The two locust studies use nine body lengths
   (0.36 m) and the
   [bat homing study](../notebooks/bat_homing.ipynb) uses 20 m of flight
   (`STEP_LENGTH_M` in the study's `data.py`).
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
   `step_length_correlation` does this for your tracks
   ([below](#checking-a-step-length)).
   Shorter steps keep more headings, so the shortest adequate step is the
   most informative.
6. Look at how many headings each animal keeps. Tracks too short for one
   step are dropped, and a long step can remove many animals.
7. Refit at about half and double the chosen $L$. If the conclusions
   change, report that sensitivity.

### Checking a step length

`step_length_correlation` takes the recorded tracks and a list of step
lengths, in [Python](reference/python/autocorrelation.md#unwrap.autocorrelation.step_length_correlation) and
[R](reference/r/autocorrelation.md#step_length_correlation):

```python
from unwrap.autocorrelation import step_length_correlation

trajectories = [track[["x", "y"]].to_numpy() for _, track in data.groupby("animal")]
step_length_correlation(trajectories, step_lengths=[0.12, 0.24, 0.36, 0.48])
```

Each row gives the correlation `r` at one step length, its 90% interval, and the
90% range for shuffled turns. The step length passes when `r` is not above that
range.

- **Starting points.** One start gives one of many equally good sets of steps,
  and the correlation can differ a lot between them. Every track is therefore
  cut into steps from ten points, spaced evenly along the path up to the first
  crossing.
- **Averages.** The correlation is taken within each animal and start,
  averaged over the animal's starts, and then over animals. Every animal
  counts the same, however long its track is. A start needs at least ten pairs
  of successive turns, so long steps leave out animals with short tracks. Check
  the number of `individuals` in each row.
- **Shuffled turns and interval.** The ten starts cut the same path, so they
  are not ten independent samples. They share each shuffle, and each set of
  resampled blocks of path in the interval.
- **Gaps.** Give an animal's track as a list of unbroken pieces. No step or
  pair of turns then spans a gap.

Treat a narrow failure as weak evidence. On simulated tracks whose correlation
was equal to the shuffled mean, about 10% failed instead of the nominal 5%,
because the shuffles keep the same animals and leave out how animals differ.

## Measuring the correlation between steps

"How correlated are successive steps?" sounds like one question, but the usual
measures answer different ones, and directed animals make the difference
matter. The figure below simulates two kinds of animal that both head up the
page. One takes every step independently of the last, so it zig-zags about a
straight line. The other's steps are correlated, so it drifts smoothly from
side to side (a). Then it calculates three measures for each kind, over a
range of the mean resultant length $R$ of an animal's headings, which describes
how directed the animal is.

![a: two simulated animals heading up the page with a mean resultant length near 0.85, one whose steps are independent and zig-zag about a straight line, one whose correlated steps wander smoothly. b: heading correlation against the mean resultant length. For independent steps it rises from 0 to 0.91 and lies on the grey band of shuffled headings; correlated steps lie above, by less as the mean resultant length grows. c: heading correlation centred per animal stays at zero for independent steps and rises to about 0.4 for correlated steps; the shuffled band stays at zero. d: turning-angle correlation falls to about −0.5 for independent steps, along the dotted headings-shuffled band, and to about −0.25 for correlated steps; the dashed turns-shuffled band stays at zero.](assets/rediscretization-correlation-measures.svg#only-light)
![a: two simulated animals heading up the page with a mean resultant length near 0.85, one whose steps are independent and zig-zag about a straight line, one whose correlated steps wander smoothly. b: heading correlation against the mean resultant length. For independent steps it rises from 0 to 0.91 and lies on the grey band of shuffled headings; correlated steps lie above, by less as the mean resultant length grows. c: heading correlation centred per animal stays at zero for independent steps and rises to about 0.4 for correlated steps; the shuffled band stays at zero. d: turning-angle correlation falls to about −0.5 for independent steps, along the dotted headings-shuffled band, and to about −0.25 for correlated steps; the dashed turns-shuffled band stays at zero.](assets/rediscretization-correlation-measures-dark.svg#only-dark)

The grey bands are **shuffled nulls**: each animal's own headings (or
turns) put in a random order, 200 times. Shuffling keeps how directed each
animal is and removes any order among its steps, so a measure that sits in
its band has found nothing beyond how directed the animals are.

- **Heading correlation (b)**, the average agreement (cosine) between
  successive headings, mostly measures how directed an animal is. An animal that
  always heads north has successive headings that agree even when each step is
  independent, so the blue curve climbs to 0.9 while staying on its null. The
  correlated animals sit higher, but the gap closes as the animals become more
  directed, so a high value of this measure alone is not evidence that the
  steps are correlated.
- **Heading correlation centred per animal (c)** first subtracts each
  animal's mean direction. Its null is zero for every mean resultant length,
  so it separates the two kinds of animal cleanly. Use it (or the
  autocorrelation of a fitted model's residuals) to ask how much
  correlation between steps the analysis still has to account for.
- **Turning-angle correlation (d)**, the correlation between successive turns, is
  negative even for independent steps: after a step that happens to swing left, the
  next step tends to swing back. That pull back grows as animals become more directed, towards −1/2
  (dotted band). Shuffling each animal's turns instead of its headings gives a null
  at zero (dashed band), and a turning-angle correlation above that band means
  successive turns go the same way: the steps are shorter than the animal's turns.
  That makes it the measure for choosing the step length (panel b of the step-length
  figure above), but not for how much correlation is left, because it does not
  separate the two kinds of animal here.

So each measure has one job. Raw heading correlation is high for any
directed animal, so it answers neither question. The turning-angle
correlation against the turns-shuffled null chooses the step length. The centred heading
correlation against the headings-shuffled null says how much correlation
between steps is left at that step length. In the study data a longer step
lowers it but does not remove it. The
[Correlated steps](../notebooks/correlated_steps.ipynb) example makes the
same comparison on real tracks: locusts at the highest density across the
order treatments, and the step-length sweep for the locust, zebra and bat
studies. The functions for your own tracks are in
[`unwrap.autocorrelation`](reference/python/autocorrelation.md).

## What it does not do

- **It does not make headings independent.** Spacing headings in space
  reduces short-range repetition, but successive steps can still be
  related. The models in the examples treat an animal's headings as
  conditionally independent given its parameters and do not model the
  remaining correlation between steps; the
  [Correlated steps](../notebooks/correlated_steps.ipynb) example
  measures it and its effect on the estimates. Multilevel models at least keep each
  animal's headings together, so one long track cannot pass for many
  animals.
- **It changes what a proportion means.** After resampling, the heading
  distribution describes the path, not how the animal spent its time. A
  mixture weight is a fraction of steps of travel, not a fraction of time.
- **It needs care at gaps.** Interpolating across a long tracking gap
  invents a straight path the animal may never have taken.
  `rediscretize_latlon` splits a track wherever fixes are further apart than
  `max_distance` or `max_time`, restarts the walk after each gap, and marks
  the first point after it. The [bat homing study](../notebooks/bat_homing.ipynb)
  splits at 200 m and 2 minutes.
- **Covariates must be carried along.** A value that belongs to the whole
  track, such as an animal's treatment group, is joined to every step of
  that track and needs nothing more. In the [bat homing study](../notebooks/bat_homing.ipynb) the
  treatment and the destination are of this kind, one per tagged bat,
  and `merge_tag_metadata` in
  [`notebooks/bat_homing/data.py`](https://github.com/jgraving/unwrap/blob/main/notebooks/bat_homing/data.py)
  joins them to the steps by tag. A value recorded
  at each fix is different, because kept points fall between raw fixes.
  A continuous value can be interpolated between the two fixes on either
  side, as `rediscretize_latlon` does for the time of each kept point. A
  category recorded per fix cannot be interpolated and is taken from the
  nearest fix.

## In code

```python
import numpy as np
from unwrap.trajectory import rediscretize_trajectory

xs, ys = rediscretize_trajectory(x, y, step_length=0.36)
headings = np.arctan2(np.diff(ys), np.diff(xs))      # radians, one per step
```

Keep `tolerance` well below the step length. The default is a thousandth
of it. For a whole table of tracks, `rediscretize_trajectories` applies this to
every trajectory in parallel and returns one row per step with its heading. See
[its entry](reference/python/trajectory.md#unwrap.trajectory.rediscretize_trajectories)
in the reference for its arguments and the returned table. GPS tracks
in latitude and longitude need distances on the ellipsoid:

```python
from unwrap.trajectory import rediscretize_latlon

points = rediscretize_latlon(fixes, step_length=20, trajectory="tag", time="time",
                             lat="lat", lon="lon", max_distance=200)
points["bearing"]   # radians, clockwise from north
```

It fills in each leg along the geodesic, splits the track at gaps, and carries
over the values recorded at each fix. The [bat homing study](../notebooks/bat_homing.ipynb)
uses it. The R notebooks repeat the same
resampling inline, so the Python and R examples analyse the same headings.

The figures on this page are drawn by [`draw_rediscretization.py`](https://github.com/jgraving/unwrap/blob/main/website/diagrams/draw_rediscretization.py),
which calls `rediscretize_trajectory` on simulated tracks.
