# A hidden Markov model of the bat flights

Do the conclusions of the bat study hold when successive steps depend on each other?

- **Mixture (vMU):** each 20 m step of a flight is directed (von Mises) or undirected (uniform),
  independently of the other steps. This is the study's model.
- **Hidden Markov model (HMM):** the same two components, but a step keeps the component of the
  previous step with probability `rho` (the persistence, ψ in the paper), and otherwise draws a new
  one. With `rho = 0` it is the mixture. The likelihood is in
  [`unwrap.hmm`](../../../../unwrap/hmm.py).

`figure.py` draws the figure of the paper's appendix,
[`assets/bat_homing/hmm`](../../../../assets/bat_homing/hmm/README.md).

## Results

Intervals are 90% HDIs. The tables are in `results/`.

- Covered eyes lower the probability of any heading within 30° of the goal by the same amount in both
  models (one effect of covered eyes: −0.11 [−0.17, −0.05] in the mixture and in the HMM).
- Both models find a lower concentration of directed headings. Only the HMM also finds fewer directed
  steps (−0.11 [−0.18, −0.03], against 0.00 [−0.04, 0.03] in the mixture).
- Both predict left-out bats best with one effect of covered eyes, by at most about 1.3 SE.
- The HMM predicts left-out bats better than the mixture by 2,448 ± 282 ELPD, but it leaves an
  autocorrelation of 0.68 between successive residuals, against 0.75. Its undirected flight is smooth
  from step to step (median turn 14°, and 90° for uniform headings) but winding over longer
  distances: the median mean resultant length of the bearings over 500 m is 0.54, against 0.91 for
  directed flight. Its undirected steps are therefore not random headings.
- The onset of directed flight from the states of the HMM lies within 100 m of the study's in 53 of 67
  bats, and directedness around it rises in the same way.

## The fits depend on their starting values

The posterior has several modes in the mean directions of some bats. The final fits pass the convergence
checks (highest R-hat 1.006, lowest bulk and tail ESS 565 and 686, no divergences), but earlier ones did
not. `results/convergence.csv` lists all of them.

- **Random directions fail.** Two of the four chains stayed at a direction of bat 7535 (about 82°) that
  is about 78 log units less probable than the best one (about −62°). R-hat was 1.74.
- **Starting near the mean heading** (`--start mean`, the default) puts each bat's direction within half
  a radian of the mean of its headings. The model with an effect of every treatment passes with it.
- **Starting near the most probable direction** (`--start mode`) uses `results/direction_modes.csv`. The
  model with one effect of covered eyes needs it, because one chain otherwise stayed at a direction of
  bat 7599 that is about 41 log units less probable.
- **More draws** (`--draws 14000`): that model and the one without treatments missed the limit for tail
  ESS (397 and 183, with a limit of 400), because chains rarely move between two plausible directions of
  bat 7586 that are 25° apart (`near_directions.py`).

`direction_modes.py` computes the likelihood of each bat's headings around the whole circle. For every
bat, the probability of a direction more than 60° from the most probable one is below 0.001.

## Files

- `steps.py`: the 13,573 steps of the study's mixture, in order and with the uninterrupted sequence that each
  belongs to
- `model.py`: both models, for NumPyro
- `fit.py`: samples a model and checks its convergence
- `saved_draws.py`: downloads the saved draws of the HMMs and of the study's mixtures
- `compare.py`: treatment effects, and the autocorrelation that each model leaves
- `group_loo.py`: prediction of whole left-out bats
- `residual_intervals.py`: the residual autocorrelation with intervals over bats
- `states.py`: the probability that each step is directed, given its whole sequence
- `onset.py`: the onset of directed flight and the directedness around it in both models, and how
  straight directed and undirected flight is
- `direction_modes.py`, `near_directions.py`: the modes of the bats' mean directions
- `recovery.py`: known parameters recovered from simulated bats
- `thin.py`: makes the saved draws from complete fits
- `figure.py`: the figure

## Running it

From this folder, with the saved draws:

```bash
pip install numpyro h5netcdf
python saved_draws.py --out fits
python states.py --fits fits --out out
python compare.py --fits fits --out out
python residual_intervals.py --fits fits --out out
python near_directions.py --fits fits --out out
python onset.py --fits fits --out out
python group_loo.py --fits fits --thin 1 --out out
python figure.py
```

`figure.py` reads `results/`. The steps are calculated from the bat tracks, which are downloaded, or read
from an unwrap-data checkout with `--data-root`.

The saved draws are 1,000 per chain. `effects.csv` in `results/` comes from every draw of the complete
fits (4,000 or 14,000 per chain), so its numbers differ slightly from those of the saved draws: means by at most 0.02
posterior SD and the limits of the intervals by at most 0.18. That is enough to move two limits across
zero: directed headings within 30° of the goal, for eye cover and + magnet, in the HMM with an effect of
every treatment.

To fit the models again, on a CPU with one core per chain (36, 152 and 86 minutes for the three HMMs):

```bash
python direction_modes.py --out results
python fit.py --out fits --coding full
python fit.py --out fits --coding pooled --start mode --draws 14000
python fit.py --out fits --coding null --draws 14000
for seed in 1 2 3; do for model in hmm mixture; do
  python fit.py --out fits --model $model --simulated $seed; done; done
python recovery.py --fits fits --seeds 1 2 3 --out results
```

## Data

The steps are calculated from the bat tracks of Goldshtein et al. (2024), which are licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We divided the tracks into steps of 20 m, kept
the steps of 67 individuals that the study's mixture was fitted to, and calculated the heading of each
step relative to the goal. Please cite the study and the data if you use them:

- Goldshtein, A., Chen, X., Amichai, E., Boonman, A., Harten, L., Yinon, O., Orchan, Y., Nathan, R.,
  Toledo, S., Couzin, I. D., and Yovel, Y. (2024). Acoustic cognitive map-based navigation in
  echolocating bats. *Science* 386(6721), 561–567.
  [doi:10.1126/science.adn6269](https://doi.org/10.1126/science.adn6269)
- Goldshtein, A., et al. (2024). Acoustic cognitive map-based navigation in echolocating bats. Mendeley
  Data, version 1. [doi:10.17632/fr48bmnhxj.1](https://doi.org/10.17632/fr48bmnhxj.1)
