# Prior and link checks, December 2026

Comparisons behind jgraving/unwrap#563. None of these fits is used by a notebook or a figure.

- `link_check.md`: a log link instead of softplus on the concentration of the beetle, bat, locust decision and locust density–order models.
- `zebra_comparison.md`: the zebra model with other caps on the neighbors' alignment, with alignment itself as the predictor, and with a softplus link.
- `locust_order_density_comparison.md`: the locust density–order models with wider concentration priors.
- `link/` and `priors/`: the scripts, as they were run. They are a record and not a maintained tool. `WORK` and `HOME` stand for local folders.

The locust density–order fits here give locusts under the same stimulus one shared mean direction. That model has since been replaced by one with a mean direction for each locust.

The fits are on the `prior-and-link-checks` branch of jgraving/unwrap-fits, in `checks/`.
Two kinds of fit there failed the sampling checks: the log-link locust decision fits, and the locust density–order fit with the final sampler settings (`locust_final`).
