# Renamed functions

If a script written for unwrap before 25 December 2026 stops with an import
error, look up the old name here. The calculations of moved functions have not
changed. Functions that were replaced say what differs.

## Python: modules that were split

`unwrap.inference`, `unwrap.preprocess`, `unwrap.data`, `unwrap.bessel` and
`unwrap.bouts` no longer exist, and `unwrap.circular` now holds angles only.

| Function | Was in | Now in |
| --- | --- | --- |
| `vonmises_pdf`, `vonmises_logpdf`, `sector_probability` | `unwrap.circular` | `unwrap.vonmises` |
| `log_i0` | `unwrap.bessel` | `unwrap.vonmises` |
| `linear_hdi`, `linear_hdi_mean`, `circ_hdi`, `circ_hdi_centered`, `circ_xerr_from_interval`, `circular_band` | `unwrap.circular` | `unwrap.intervals` |
| `circular_summary`, `circular_rhat`, `circular_ess`, `circular_mcse` | `unwrap.circular` | `unwrap.diagnostics` |
| `stack_posterior_1d` | `unwrap.circular` | `unwrap.posterior` |
| `sorted_groups` | `unwrap.circular` | `unwrap.bootstrap` |
| `graph_free_rvs`, `graph_response_params`, `graph_log_likelihood`, `crosscheck_vonmises_loglike` | `unwrap.inference` | `unwrap.posterior` |
| `GroupLOO`, `loo_pointwise`, `loo_group_marginal`, `group_marginal_log_likelihood`, `elpd_diff_from_pointwise`, `pareto_k_report`, `se_of_sum` | `unwrap.inference` | `unwrap.loo` |
| `rediscretize_trajectory`, `densely_interpolate`, `find_next_point` | `unwrap.preprocess` | `unwrap.trajectory` |
| `smooth_scores` | `unwrap.bouts` | `unwrap.segmentation` |
| `generate_circular_regression_data` | `unwrap.data` | `unwrap.simulate` |

## Python: functions with a new name

| Old | New | What differs |
| --- | --- | --- |
| `circular.circ_mod` | `circular.wrap_pi` | |
| `circular.circ_mean` | `circular.circular_mean` | The result is in `[-pi, pi)`, not `[0, 2*pi)`. Use `wrap_0_2pi` for the old range |
| `circular.resultant_length_angles` | `circular.resultant_length` | |
| `circular.von_mises_kde` | `vonmises.vonmises_kde` | |
| `circular.A_of_kappa`, `bessel.bessel_ratio` | `vonmises.resultant_length_from_concentration` | |
| `circular.vonmises_kappa_from_R`, `bessel.inverse_bessel_ratio` | `vonmises.concentration_from_resultant_length` | |
| `circular.target_density(mu, kappa, target)` | `vonmises.vonmises_pdf(target, mu, kappa)` | With a uniform part of weight `u`, use `np.exp(mixture.vonmises_uniform_logpdf(target, mu, kappa, 1 - u))` |
| `circular.bootstrap_track_condition(y, B)` | `bootstrap.bootstrap_mean_vector(y, n_boot)` | |
| `circular.hierarchical_bootstrap_group(df)` | `bootstrap.hierarchical_bootstrap(y, group, condition)` | Takes arrays instead of fixed column names, and returns `{condition: (direction, resultant_length)}` |
| `inference.aggregate_by_group` | `loo.elpd_by_group` | Takes the ELPD values and the group labels. Returns a Series with one sum per group, without standard errors |
| `inference.compare_group_loo` | `loo.compare_elpd` | Also compares pointwise scores, and models within treatments |
| `preprocess.rediscretize_parallel`, `preprocess.rediscretize_directional` | `trajectory.rediscretize_trajectories` | Works on any table. Name the columns with `trajectory=`, `x=` and `y=`, and give the step length |
| `bouts.find_bouts`, `bouts.first_bout`, `bouts.summarize_first_bout` | `segmentation.find_segments`, `segmentation.first_segment`, `segmentation.summarize_first_segment` | |
| `prior.SoftplusNormalPrior(mu, sigma)` | `bmb.Prior("Normal", mu=inverse_softplus(mu), sigma=sigma)` | The softplus link belongs to the model, so an ordinary Normal prior is enough. `inverse_softplus` is in `unwrap.link.numpy` |

`linear_hdi` now takes its interval from ArviZ, which can count one draw more or
less than before, so the ends of an interval can move by a small amount.

## R

| Old | New |
| --- | --- |
| `wrap`, `mod_circular` | `wrap_pi` |
| `circ_mean`, `circ_sd` | `circular_mean`, `circular_sd` |
| `resultant` | `resultant_length` |
| `A1_safe` | `resultant_length_from_concentration` |
| `inverse_A1` | `concentration_from_resultant_length` |
| `hdi` | `linear_hdi` |
| `vm_logpdf` | `vonmises_logpdf` |
| `target_density(mu, kappa, target)` | `vonmises_pdf(target, mu, kappa)` |
| `group_marginal_log_lik` | `group_marginal_log_likelihood` |
| `find_bouts`, `first_bout`, `summarize_first_bout` | `find_segments`, `first_segment`, `summarize_first_segment` |
| `CI_unwrap` | Removed. Fit the model with `brm()` and `unwrap_von_mises`, and summarize its draws with `interval_row()` |
