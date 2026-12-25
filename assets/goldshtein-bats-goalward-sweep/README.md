# Bat goalward probability across sector sizes

[PDF](bat_goalward_sweep.pdf) · [PNG](bat_goalward_sweep.png) · [Data](bat_goalward_sweep.json)

Supplement to panel c of the [bat homing composite](../goldshtein-bats-layout-review/README.md).
For each sector half-width from 0° to 90°, the goalward probability integrates the
population density of the directed von Mises component (individual offsets set to
zero; uniform component and mixture weight dropped) over the
sector around the goal, with the same pinned vMU fit and sector integral as the
composite. Treatment-minus-control differences are computed within paired posterior
draws. Curves are posterior means and bands are pointwise 90% highest-density intervals.

The difference is largest at 35° (eye cover), 33° (+ magnet) and 37° (+ anosmia).
Its 90% interval lies below zero for every half-width up to 49° (eye cover) and
46° (+ magnet), and at every half-width up to 90° for + anosmia. Beyond about 45°,
the upper limit for eye cover and + magnet stays within 0.004 of zero, so small
changes to the fit move the first two values by many degrees.
The composite reports ±30° and ±90° (open and filled markers here).

## Rendering

```bash
uv pip install -e '.[figure,notebook]'
python notebooks/bat_homing/goalward_sweep.py --data-root /path/to/unwrap-data \
    --font-dir /path/to/arial-fonts
```

The script verifies the pinned inputs against `INPUT_HASHES` in
`bat_homing/figure_core.py` (`--download` fetches missing files) and writes the
PDF, PNG and JSON summary to this directory.
