# Stan against PyMC for the locust order and density models

**Do Stan and PyMC give the same results?** Yes. For the full model, every posterior mean differs by less than 0.05 posterior SD, and the leave-one-locust-out scores (ELPD) by 0.05. The simpler models and the refits on thinned steps agree about as closely (`comparison_log_kappa.txt`).

The scripts that fitted `notebooks_r/locust_marching/direction_agreement.stan` and compared it with the PyMC model, as they were run (jgraving/unwrap#577), except that the functions and files have their current names. The saved fits keep `direction_agreement` in their names. The scripts are a record and not a maintained tool.

They expect a work folder that holds this repository as `unwrap/`, the Python fits (jgraving/unwrap-fits, branch `locust-sampled-directions`) as `unwrap-fits/`, and folders `fit_cache/` and `cmp/`. The Python scripts run from the work folder. The R scripts run from `unwrap/`, in the Nix shell.

| Script | What it does |
|---|---|
| `prep.R` | saves the step table and each locust's n, C and S |
| `density_points.py`, `density_points_log.py` | PyMC log density at random parameter values, for the softplus and the log link. The second reads the model from branch `locust-direction-agreement` |
| `density_check.R` | the Stan log density at the same values |
| `density_points_mixed.py`, `density_check_mixed.R` | the same check for a log link on kappa and softplus on kappa_mu, and the LOIO likelihood in R against Python |
| `run_log.R` | fits with a log link on kappa, softplus on kappa_mu and 4,000 draws per chain |
| `run.R` | fits the predictor sets named on the command line |
| `scores_r.R`, `scores_python.py` | estimates, sampling checks (R) and leave-one-individual-out (LOIO) scores |
| `compare.py` | compares the two; its output is `comparison.txt` |
| `scores_log_kappa_r.R`, `scores_log_kappa_python.py`, `compare_log_kappa.py` | the same for the study's model, a log link on kappa and softplus on kappa_mu, against the PyMC fits on the unwrap-fits branch `locust-log-kappa`. They use a folder `cmp_log/`, and the output is `comparison_log_kappa.txt` |
| `estimates_thinned_r.R`, `compare_thinned.py` | the estimates of the seven refits on thinned steps, compared at the end of `comparison_log_kappa.txt` |

The fits compared in `comparison.txt` have softplus links and 2,000 draws per chain. They were run with the program at commit 2ebbea34, before the links and priors became data and the default became 4,000 draws. The Density and Intercept_only fits narrowly failed the sampling checks. The Stan fits are on the unwrap-fits branch `r-locust-stan`.
