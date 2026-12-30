# Bat homing composite

[PDF](bat_composite.pdf) · [PNG](bat_composite.png) · [Provenance](bat_layout_review.json)

## Figure caption

**Hierarchical von Mises–uniform mixture modeling of bat homing after sensory
manipulation.** Free-flying Kuhl’s pipistrelles (*Pipistrellus kuhlii*) were
translocated within their home range and tracked during homing. Headings of
20 m steps were measured relative to the instantaneous bearing to the goal,
with 0° toward the goal and ±180° directly away.

**(a)** Homing trajectories after translocation. Control bats carried a tracking
tag only (n = 29). Vision was occluded alone (n = 14), in combination with a
magnetic manipulation (n = 15), or in combination with both magnetic
manipulation and anosmia (n = 9). The cyan polygon is the lake (Agamon), one of
the two homing destinations; the star marks the roost (the other destination),
crosses mark release sites, and dashed segments indicate tracking gaps.
Photo: Aya Goldshtein, used with permission. Basemap © OpenStreetMap contributors (ODbL).

**(b)** The von Mises–uniform mixture (vMU) represents headings as a mixture
of a von Mises component and a uniform component.
Likelihood: the vMU against a
single von Mises model (vM), compared by PSIS leave-one-out (LOO)
expected log predictive density (ELPD), which holds out one step at a time.
Points show vMU minus vM overall and within each treatment. Whiskers
show one standard error. Treatment: three vMU specifications that differ
only in their treatment terms, compared by PSIS leave-one-individual-out
(LOIO) ELPD, which holds out all steps of one bat at a time, best first
("Pooled treatments", with one effect shared by the three eye-covered groups;
"All treatments", with an effect for each group; "No treatments", without treatment terms). Points show the difference from the best specification,
with one standard error of the paired difference across bats.

**(c)** The population curves shade the goalward half-circle (±90°, 0° up),
with darker shading within ±30°. The dashed outline repeats the control
curve of the same model on each treatment. The contrast points show treatment minus
control in the probability mass of the indicated sector (open for ±30° and
filled for ±90°). The colored columns come from the model with a separate effect of each
treatment. The gray column, "Pooled treatments", with square markers, comes from the model of the
same name in panel b, in which the three eye-covered groups share one effect, and is compared
with that model's own control. ±30° is close to the half-width at which the treatment
difference is largest, and ±90° is the broadest goalward sector; the
difference at every half-width from 0° to 90° is in
[`goalward_sweep`](goalward_sweep/README.md).
Panel c shows the von Mises component only: the uniform component and the
mixture weight are dropped, so each density and probability is conditional on the
directed state.
The contrasts pair draws with individual offsets set to zero. The individual
dot plot and small polar curves use ±90°, equivalent to a positive projection
toward the goal. Each bat’s probability includes its own offsets under its
observed treatment. The small polars show each group’s lowest, middle, and
highest bats by posterior mean goalward probability (7th of 14 for eye cover).
Curves and points show posterior means.
Bands and bars show 90% highest-density intervals, pointwise for the curves.
Uniformly distributed headings would have goalward probability 0.5 (dashed line in the individual panel).
Individual intervals lay entirely above 0.5 for 29/29 controls,
14/14 bats with eye cover, 15/15 with the added magnet,
and 9/9 with added anosmia.

**(d)** Directedness compares the directed and undirected heading likelihoods
under equal prior odds, with 0.5 indicating equal evidence. Maps and heatmaps
show the posterior mean score of each 20 m step. Each heatmap row is one bat,
aligned by path distance remaining. White cells indicate unavailable steps.
The curves below the heatmaps show the mean directedness of the steps in bins of 100 m, with every flight
aligned at its onset of directed flight (0 km). They are drawn where at least five bats
contribute. The pointwise 90% highest-density intervals include the variation between bats
and the uncertainty about each onset. The gray lines are two baselines (nulls): the mean
directedness expected with the same flights, onsets and fitted concentrations if all
headings came from the von Mises component ("Directed", solid) or were uniform
("Undirected", dashed).
The onset is placed where the steps before it look most undirected and the steps after it
most directed, so the curves describe the switch but do not test it. The polar ring
shows how the score varies with heading under the control population fit. Dots
mark the onset of directed flight and bars its 90% highest density region. Where the
posterior has several peaks (at least 100 m apart), each one has its own dot and bar,
and the area of a dot shows the probability of its peak. The onset is the
best single split of a flight into undirected steps, then directed steps, computed from
the mixture's posterior after the fit. It is not a change-point model fitted jointly
with the mixture. Some flights switch more than once
([`checks/one_switch.py`](../../notebooks/bat_homing/checks/one_switch.py)). Open circles mark
onsets at the first usable step. Six example flights are in
[`onset_examples`](onset_examples/README.md).

## Supplement: other summaries of directedness along the flights

[PDF](bat_directedness_curves.pdf) · [PNG](bat_directedness_curves.png)

**(a)** Mean directedness of each treatment over the path distance that remains to the end
of the flight, in bins of 200 m where at least five bats contribute. Bats switch at different
distances, so these averages increase gradually.

**(b)** The same over the straight-line distance from the destination (the roost, or the
shore of the lake). A bat can stay at one distance for many steps or return to it, so the steps
of each bat are averaged within a bin first, and then the bats.

**(c, d)** Cumulative directedness probability on both sides of the onset of directed flight.
The log odds of directed against undirected flight are summed over all steps between the onset
and a given distance from it, separately before and after the onset, and transformed to a
probability with the inverse logit. The value at −0.2 km is therefore the
probability that the last 10 steps before the onset were all directed rather than all
undirected, and the value at 0.2 km is the same for the first 10 steps after it. At the
onset itself no step has been summed, so every curve is 0.5 there. **(c)** Two baselines (nulls): headings
simulated from each bat's von Mises component ("Directed", solid) or from a uniform
distribution ("Undirected", dashed), with the same flights and onsets. Each one goes to
the same end on both sides. **(d)** The bats follow the undirected baseline before the onset and
the directed baseline after it. Gray lines repeat the means of the baselines. The probabilities treat
steps as independent, which makes them too certain.

Lines are means and bands pointwise 90% highest-density intervals that include the
variation between bats.

## Rendering

From the repository root, install the figure dependencies and render from the
pinned fit and data snapshots:

```bash
uv pip install -e '.[figure,notebook]'
python notebooks/bat_homing/figures.py --download \
    --font-family Arial --font-dir /path/to/arial-fonts
```

Pass `--data-root` to use verified local inputs without downloading. The
renderer writes the PDF, PNG, and provenance JSON to this directory by default.
Pass `--output-dir` to choose a separate destination. Panel a draws
`notebooks/bat_homing/assets/goldshtein_tagged_bat_photo.jpg`
(photo by Aya Goldshtein) by default; pass `--photo` to draw another image.

## Basemaps

The eight flight maps (panels a and d) sit on a **vector basemap**
drawn from a pinned OpenStreetMap extract (water, roads, buildings —
clipped to the map extents from the Geofabrik israel-and-palestine
shapefile by `notebooks/bat_homing/build_basemap.py`, committed as
`notebooks/bat_homing/assets/basemap_osm.geojson.gz`).
Because the basemap is real vectors rather than map tiles, it stays
sharp at any zoom in the PDF and renders fully offline.  Basemap
features are © OpenStreetMap contributors (ODbL) — the render JSON
records the extract hash and this attribution; a figure credit
("Basemap © OpenStreetMap contributors") belongs in the caption.

The pinned lake outline is drawn on top of the OSM water in a cyan that the
basemap's pale water never matches, so the destination reads at a glance, and
panel a's key carries a matching colour box ("Lake"); its interior
rings render as holes, so islands inside the outline stay land.  Both colours
live once in `bat_homing/plots.py` (`LAKE_FILL`, `LAKE_EDGE`), which the
notebook's own map cells use too.  If the vector extract is ever missing,
the renderer falls back to live CartoDB "Positron" raster tiles at a
pinned z16 (`CARTO_API_KEY` in the environment for clean tiles — never
stored in the repository — otherwise the anonymous pool answers with
watermarked "API key required" tiles), and finally to the plain map
face with a printed notice.  The data, fits and geometry drawn in every
panel remain the pinned inputs recorded in `bat_layout_review.json`.

The directedness scale runs from dark green (undirected evidence) through
grey (equal evidence) to dark purple (directed evidence), so the steps with
the clearest evidence are the most visible. It is defined once, as
`DIRECTEDNESS_CMAP` in `notebooks/bat_homing/figures.py`.
