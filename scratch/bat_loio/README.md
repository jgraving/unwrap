# Bat treatment LOIO (scratch)

Leave-one-bat-out (PSIS, offsets integrated out) for the vMU mixture of
`notebooks/bat_homing/bat_homing.ipynb` with three treatment codings:
`full` (4-level, the published `bats_vmu_h2`), `pooled` (control vs
eye-covered) and `null` (no treatment). See the docstrings of `fit.py`,
`loio.py`, `exact.py` and `vmu_marginal.py`.

```bash
python fit.py --coding full   --out out --cache-dir ~/.cache/unwrap-data/unwrap-data/fit_cache
python fit.py --coding pooled --out out
python fit.py --coding null   --out out
python loio.py --out out --check
python loio.py --out out
```
