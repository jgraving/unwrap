# The onset of directed flight in six example flights

[PDF](bat_onset_examples.pdf) · [PNG](bat_onset_examples.png) · [Data](bat_onset_examples.json)

Supplement to panel d of the [bat homing composite](../goldshtein-bats-layout-review/README.md),
from the same pinned mixture fit. Each column is one flight, labeled by tag number and
treatment, chosen to show where one switch describes a flight well and where it does not.

**(a)** The route, colored by the posterior mean directedness of each 20 m step.
**(b)** Cumulative directedness: the running sum of the steps' log odds of directed against
undirected flight. It falls during undirected flight and rises during directed flight.
The line is the posterior mean and the band the pointwise 90% highest-density interval.
**(c)** Posterior probability that directed flight starts at each step. Blue lines and
points mark the median onset, and blue shading its 90% highest-density interval.

The onset is the best single split of a flight into undirected, then directed steps. The
most likely onset follows the minimum of the cumulative directedness in each posterior draw.
The draws can differ in the depth of the minimum (wide bands) and still agree on its place.

## Rendering

```bash
uv pip install -e '.[figure,notebook]'
python notebooks/bat_homing/onset_examples.py --data-root /path/to/data \
    --font-dir /path/to/arial-fonts
```

`--download` fetches missing pinned inputs.
