# Reproduce the circstats graphical abstract

The renderer uses the 599 × 342 pt graphical abstract from
[jgraving/circstats](https://github.com/jgraving/circstats/blob/main/figures/Graphical%20Abstract.pdf).
It keeps the paper's four-panel layout and equally weighted workflow
arrows. Panel B enlarges the original Mac-style editor window and centers
`model.py` in its title bar. It also uses a polar predictive plot and a compact
diagram from linear predictor to likelihood parameters.

## What the renderer computes

Panel B starts from the 16 blue angles digitized from the paper and uses
70% of each angle's offset from their circular mean. This gives the
illustrative data a clearer directional cluster. The script fits an
intercept-only von Mises example with seeded random-walk Metropolis.
It uses independent normal priors with means (0, 1.5) and standard
deviations (3.5, 2.5) on the direction and concentration predictors.
The predictors map to the likelihood parameters as in the package:

- **Direction μ** uses the identity link. The von Mises likelihood is
  periodic in μ, so no wrapping link is needed. Draws are wrapped into
  `[−π, π)` only for display and reporting.
- **Concentration κ** becomes positive with softplus.

The code window shows the Bambi call with the `"identity"` link string
and imports only `softplus`.

Panel B reads from linear predictor to likelihood parameters. Three
independent chains start one turn apart (−2π, 0, 2π). The μ draws are
drawn on concentric rings labelled −180° ≤ μ < 180°, where the three
chains land on the same direction. The κ draws are drawn as rows on a
positive axis labelled κ > 0. Above the code window, the polar
predictive plot "Predictive density · vM(μ, κ)" gives each of 36 prior
and 44 posterior predictive draws a faint line, a thin blue curve
averages all posterior predictive draws, and a solid grey circle marks
the uniform reference. Zero density is at radius 1, followed by a common
linear density scale. Observed angles are dark grey dots on the outer rim.
The key (Posterior, Prior, Data) has no frame.

Panel C shows what R̂ tests. The unrolled μ chain densities sit on
separate turns with a "between chains" bracket, so standard R̂ on the
unrolled draws is far above 1.01 (red). On the circle the chains
overlap and circular R̂ (`unwrap.circular.circular_rhat`) is 1.00
(green), and the κ chain densities overlap on a linear axis with R̂
1.00. The posterior predictive checks are labelled Population and
Individual.

Panel D splits the predictor plot into a population plot (posterior mean
and 90% HDI band) above an individual plot, and the hypothesis plot into
population and individual plots. H₀ marks the uniform null, and H₁ and
H₂ mark the alternatives. The individual curves and estimates are
illustrative: they are partially pooled around the population estimate
with normal-normal shrinkage (seeded), not fitted to data.

The illustrative fit uses seed 159, 600 warmup iterations, and 1,000
retained draws per chain. Each iteration includes one direction-only
proposal with standard deviation 0.42 and two concentration-only
proposals with standard deviation 1.6. Whole-turn jump proposals are
off (`TURN_JUMP_PROB = 0`), so each chain stays on its starting turn,
which is what panel C illustrates. The jump draw is kept so the seeded
random stream, and the numbers below, are unchanged. Rank R-hat and
bulk/tail ESS pass checks of 1.01 and 400 on all identifiable
quantities. The posterior median κ is 3.74. HMC divergence counts are
inapplicable to random-walk Metropolis.

| Quantity | Rank R-hat | Bulk ESS | Tail ESS |
| --- | ---: | ---: | ---: |
| sin μ | 1.0024 | 1,216 | 1,222 |
| cos μ | 1.0018 | 1,073 | 1,118 |
| κ | 1.0018 | 973 | 1,254 |
| unrolled η_μ (not identifiable) | 2.3693 | 4 | |
| circular R̂ on μ | 1.0024 | | |

## Reference artwork and transparency

The experimental illustrations and trajectories in A, the model
diagnostics in C, the summaries in D, and the code window in B reproduce
the paper's measured vector artwork from `artwork.json`. These elements
are schematic reference drawings. The renderer reads the reference
PDF's nested graphics state with PyMuPDF to preserve the opacity and clip
of each retained path. The retained text is typeset from the measured
reference baselines using shared sizes for panel titles, labels, and
legends. The model comparison and hypothesis plots use equally tall
y-axes and centered 7 pt axis titles.
Workflow arrowheads use the paper PDF's round joins. The polar
graphs in B and D share a guide style, with spokes between the two gray
rings. The original plot paths in panel B, and the original link diagram, are omitted from the export.

## Generate the exports

From the repository root, with Python 3.12 or newer:

```bash
python -m pip install -e '.[figure]'
python notebooks/circstats_graphical_abstract.py --font-family Arial --font-dir /path/to/arial-fonts
```

Rendering runs offline with the committed reference PDF and vector asset.
The five exports go to `assets/circstats-graphical-abstract/`: editable
SVG text and vector paths, vector PDF, 1797 × 1026 px PNG, self-contained
HTML, and a JSON record of source and export hashes, fonts, and sampling
settings. Use `--output-dir` to choose another location. The checked-in
exports use Arial regular, bold and italic. You can omit `--font-dir` if Arial is
installed. CI renders with Liberation Sans. The editor window is set in
Arial too (the reference used Menlo), with the spacing of the source
code kept.

The CI workflow renders twice and compares all five outputs byte for
byte. The test suite checks the source asset hashes, the chains staying on
their turns, the R̂ values in panel C, the predictive densities, the
displayed labels, and retained transparency in the vector PDF.
