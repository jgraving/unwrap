# Reproduce the paper's workflow figure

`paper_figures/graphical_abstract/figure.py` draws the paper's workflow figure
(599 × 392 pt). One simulated experiment and its fit run through all four
panels. Blue is always control and green is always treatment.

- **a. Data.** Tracks of six control and six treatment individuals, and
  each individual's 18 headings as dots around a circle. The locust in
  each circle faces the individual's mean direction.
- **b. Model.** The Bambi model as code, posterior draws of the mean
  direction μ (angle) and concentration κ (radius) over the prior (grey),
  and the von Mises densities (curves) of some of the draws.
  The dots inside that circle are the mean vectors of the same densities:
  the angle is μ and the radius is the mean resultant length.
- **c. Checks.** Three chains that sit a full turn apart: the standard R̂
  fails on a line, and `unwrap.diagnostics.circular_rhat` passes on the
  circle. The predictive check compares observed mean vectors (arrows)
  with the 90% region of mean vectors predicted at each level
  (shading), and the outer curves are predictive heading densities. The
  models are compared by leave-one-individual-out ELPD.
- **d. Inference.** Each hypothesis is a ±45° range of directions: H₁ is
  the control direction and H₂ is 90° clockwise. The plots show the
  predictive probability of heading into each range (medians and 90%
  HDIs), for the population and for each individual. H₀ is a uniform
  distribution, which gives 0.25.

## The simulated example

`model.py` simulates the headings and fits
the model `heading ~ condition + (1|id)`, `kappa ~ condition + (1|id)`
with a seeded Metropolis-within-Gibbs sampler in NumPy: three chains,
3,000 warmup iterations and 3,000 kept draws each (every third
iteration). The chains start at −1, 0 and 1 turns and stay there. No
saved fit is needed.

| Quantity | Value |
| --- | ---: |
| Standard R̂ on the unwrapped direction | 2.37 |
| Circular R̂ on the direction | 1.00 |
| Highest R̂ of all identifiable quantities | 1.002 |
| Lowest bulk or tail ESS | 1,286 |

The model comparison scores each individual as new, with its direction
and concentration offsets integrated out
(`unwrap.loo.loo_group_marginal`). Individuals with a Pareto k̂
above 0.7 are scored from a refit without them.

| Model | ELPD difference | SE | Refitted individuals |
| --- | ---: | ---: | ---: |
| μ and κ differ | 0 | | 2 |
| Only μ differs | −3.6 | 2.2 | 0 |
| No difference | −14.0 | 2.1 | 0 |

## Generate the exports

From the repository root, with Python 3.12 or newer:

```bash
python -m pip install -e '.[figure]'
python paper_figures/graphical_abstract/figure.py --font-dir /path/to/arial-fonts
```

It takes about a minute, runs offline, and writes the SVG, PDF, PNG and
HTML exports and a JSON record (hashes, fonts, sampler settings and
diagnostics) to `assets/paper_figures/graphical_abstract/`. Omit `--font-dir` if Arial
is installed. All text is Arial except the code in panel b, which is set
in DejaVu Sans Mono (it ships with Matplotlib). CI renders twice with
Liberation Sans and compares the outputs byte for byte.

## Artwork

`locust.json` is the locust silhouette in panel a, from the earlier version
of the paper's figure: path vertices and Matplotlib path codes, facing up,
centred, and scaled to a length of 1. Everything else in the figure is
drawn from the simulated example.
