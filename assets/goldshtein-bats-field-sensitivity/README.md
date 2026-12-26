# Bat homing: sensitivity to the lake target field

[PDF](bat_field_sensitivity.pdf) · [PNG](bat_field_sensitivity.png) · [Data](bat_field_sensitivity.json)

Supplement to the [bat homing composite](../goldshtein-bats-layout-review/README.md).
Near the lake, the goal direction of each step comes from a target field. The
main analysis uses the harmonic field (blue): the gradient of a potential that
is 0 on the lake shore and 1 on the domain boundary. This figure repeats the
analysis with a smoothed-distance field (grey): the gradient of the Euclidean
distance to the lake, smoothed with a Gaussian (σ = 60 m), and with the
average direction to the whole lake (orange): the circular mean of the
directions to a 20 m grid of points inside the lake. Each field has its own vM
and vMU fits on its own step table (13,573 steps for the harmonic field and
13,579 for the others).

Top row: vMU minus vM PSIS-LOO ELPD (overall and by treatment, ±1 SE); the
treatment-minus-control goalward probability within ±30° (open) and ±90°
(filled); and the treatment-minus-control concentration (Δκ) and weight (Δω)
of the von Mises component. Bottom row: the goalward-probability difference
at every half-width from 0° to 90°. Points and curves are posterior means;
bars and bands are 90% highest-density intervals.

## Rendering

```bash
uv pip install -e '.[figure,notebook]'
python notebooks/bat_homing/checks/lake_reference.py --data-root /path/to/unwrap-data \
    --font-dir /path/to/arial-fonts
```
