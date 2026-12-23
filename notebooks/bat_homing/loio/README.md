# Bat treatment LOIO

Leave-one-bat-out (PSIS LOIO, each bat's offsets integrated out) for the vMU
mixture of `notebooks/bat_homing/bat_homing.ipynb`, with three treatment
codings:

- `full`: the 4-level treatment, the published fit `bats_vmu_h2` (loaded, not refitted);
- `pooled`: control vs eye-covered (Eye cover, + Magnet and + Anosmia pooled);
- `null`: no treatment terms.

A fourth coding, `agreement`, is a test: `full` with a between-bat
concentration of directions (`mu_tag_kappa`) for each treatment.
`fit.py --tag-kappa-prior MEDIAN SD` changes the prior on it.
It is not used in the study. Both `full` and `agreement` were fitted with
the study's LogNormal(log 30, 0.5) prior (`main_prior`) and with a wider
LogNormal(log 10, 1) prior (`wide_prior`). `agreement_report.py` writes
`assets/bat_agreement_by_treatment/`: `summary.json` (gates, estimates,
goalward contrasts and LOIO differences) and the four tables of per-bat
scores. The fits are on the `bat-agreement-by-treatment` branch of
jgraving/unwrap-fits. The agreement for each treatment did not improve the
predictions: the LOIO difference from `full` is -5.7 (SE 4.0) with the main
prior and -1.6 (SE 2.1) with the wider one. The Pareto k of bat 7739 is above
0.7 in both `agreement` fits, and its score was not checked with an exact refit.

These scripts made the pooled and null fits in jgraving/unwrap-fits
(`fit_cache/bats_vmu_h2_{pooled,null}.nc` and their `.gate.json`) and the
per-bat tables in its `loio/bat_treatment/`, which the bat
figure reads (`figure_core.py` pins `loio_{full,pooled,null}.csv`). They were
first committed on the `bat-loio-treatment` branch (commit 320dbf3) and are
copied here; the prior on the between-bat concentration of directions now comes
from `bat_homing/models.py`.

- `common.py`: the notebook's step table (67 bats, 13,573 steps) and the vMU
  model for each coding.
- `fit.py`: loads `full` from the fit cache, or fits `pooled` / `null` with the
  notebook's sampler settings (PyMC NUTS, 4 chains, tune 2000, draws 4000,
  target_accept 0.9, seed 123), and writes the convergence gate.
- `vmu_marginal.py`: the group-marginal log-likelihood of one bat (JAX).
- `loio.py`: PSIS LOIO over the (draws × 67) marginal log-likelihood matrix
  (nested rule: sinh-mapped trapezoid over concentration and weight with
  n_t 61, Gauss–Hermite over direction with K 9; float64; thin 4).
- `exact.py`: scores one bat from an exact refit without it (`fit.py --drop-tag`).

Run from this folder, on a GPU machine (about 80 minutes per coding):

```bash
python fit.py --coding full   --out out --cache-dir /path/to/unwrap-fits/fit_cache
python fit.py --coding pooled --out out
python fit.py --coding null   --out out
python loio.py --out out --check   # quadrature checks only
python loio.py --out out

# the test of an agreement for each treatment
python fit.py --coding full      --out main --cache-dir /path/to/unwrap-fits/fit_cache
python fit.py --coding agreement --out main
python fit.py --coding full      --out wide --tag-kappa-prior 10 1.0
python fit.py --coding agreement --out wide --tag-kappa-prior 10 1.0
python loio.py --out main --codings full agreement   # and the same for wide
python agreement_report.py --out ../../../assets/bat_agreement_by_treatment main wide
```
