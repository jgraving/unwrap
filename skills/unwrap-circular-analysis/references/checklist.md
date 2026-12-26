# Checklist before you report

Answer each item in the deliverable. Mark anything you could not do.

## Data
- [ ] Original data untouched, with every transformation in code.
- [ ] Angle units, zero direction and positive sense stated.
- [ ] Outcome classified: direction, axis, or periodic predictor.
- [ ] Counts per condition and per group reported, and raw angles
      plotted on the circle.

## Model
- [ ] Closest worked example named, and how this design differs.
- [ ] Formula for `mu` and for `kappa`, with what each term means
      biologically.
- [ ] Group structure matches the sampling design (animals, trials,
      sessions), or the reason it was simplified.
- [ ] Every prior stated, with its meaning on the heading scale, and a
      prior predictive check of mean resultant length.

## Fit
- [ ] Seed, sampler settings and package versions recorded.
- [ ] Zero divergences.
- [ ] R-hat below 1.01 and bulk and tail ESS at least 400 on every
      reported parameter, with circular diagnostics for angles.
- [ ] Any change to priors or sampler settings made one at a time,
      with before and after numbers.
- [ ] Posterior predictive checks of circular mean and mean resultant
      length per condition (and per animal for a multilevel model), plotted.
- [ ] Model comparison, if any, by PSIS-LOO with Pareto-k reported.

## Figures
- [ ] Raw angles, estimates and predictive checks plotted, with polar
      ring plots for distributions over direction (density from radius 1,
      orientation stated), Cartesian axes where they read better
      (continuous predictors, non-angular quantities).
- [ ] 90% HDIs shown and named in captions, and priors and posteriors
      shown in parameter space.
- [ ] Arial, consistent role colours, saved as vector and PNG.

## Results
- [ ] Mean directions in degrees with their convention, and wrapped
      contrasts per draw with circular intervals.
- [ ] Concentration reported as predicted `kappa` or mean resultant
      length per condition, not as a raw pre-softplus coefficient.
- [ ] Precision of the mean direction, concentration within animals, and
      concentration between animals kept distinct.
- [ ] Limitations from the design, the fit and the checks.
- [ ] Exact commands to re-run, and which steps actually ran.
