"""Posterior predictive checks: the data bootstrap beside simulated headings."""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.bootstrap import bootstrap_statistic, resample_groups
from unwrap.intervals import linear_hdi

from .direction_agreement import fitted_animals


def data_cell_bootstrap(df, B=1000, ci=0.95, seed=123, n_jobs=-1, verbose=0):
    """Hierarchical bootstrap of the alignment statistic per observed
    order-density cell: resample animals (with replacement), then resample
    steps within each resampled animal; the statistic is
    ``Re(mean(exp(i*y)))`` over the resampled steps, averaged over the
    resampled animals. Returns the per-cell mean and HDI."""
    rng_master = np.random.default_rng(seed)

    records = []
    for aid, g in df.groupby("animal_id", observed=True):
        dens = float(g["density"].iloc[0])
        ordv = float(g["order"].iloc[0])
        u = np.exp(1j * g["y"].to_numpy())
        records.append({"animal_id": aid, "density": dens, "order": ordv, "u": u})
    animal_tbl = pd.DataFrame(records)

    cell_groups = {}
    for (dens, ordv), sub in animal_tbl.groupby(["density", "order"], observed=True):
        cell_groups[(float(dens), float(ordv))] = sub["animal_id"].to_numpy()

    u_by_animal = dict(zip(animal_tbl["animal_id"], animal_tbl["u"]))

    def bootstrap_one_cell(cell_key, animals, cell_seed):
        rng = np.random.default_rng(cell_seed)
        steps = [u_by_animal[aid] for aid in animals]
        boots = np.array([np.mean([u.mean() for u in resample_groups(steps, rng)]).real
                          for _ in range(B)])

        low, high = linear_hdi(boots, ci)

        return {
            "density": cell_key[0],
            "order": cell_key[1],
            "n_animals": len(animals),
            "emp_mean": float(boots.mean()),
            "emp_low": float(low),
            "emp_high": float(high),
        }

    cells = list(cell_groups.items())
    cell_seeds = rng_master.integers(0, 2**32 - 1, size=len(cells), dtype=np.uint32)

    from joblib import Parallel, delayed

    out = Parallel(n_jobs=n_jobs, prefer="threads", verbose=verbose)(
        delayed(bootstrap_one_cell)(cell_key, animals, int(cell_seeds[i]))
        for i, (cell_key, animals) in enumerate(cells)
    )

    return pd.DataFrame(out)


def model_cell_ppc(df, idata, B=600, ci=0.95, seed=2025, n_jobs=-1,
                   bootstrap_steps=True):
    """Posterior predictive version of :func:`data_cell_bootstrap`: for
    each bootstrap draw, simulate the same number of steps per animal from
    that animal's own mean direction and concentration under the full model
    and apply the identical hierarchical bootstrap to the simulated data. Returns the per-cell model mean and HDI."""
    rng_master = np.random.default_rng(seed)
    animal_tbl, direction, kappa_all = fitted_animals(idata, df)
    S_total = len(direction)
    dens_arr = animal_tbl["density"].to_numpy(float)
    order_arr = animal_tbl["order"].to_numpy(float)
    nsteps_arr = animal_tbl["n_steps"].to_numpy(int)

    cell_to_rows = {}
    for i in range(len(animal_tbl)):
        key = (float(dens_arr[i]), float(order_arr[i]))
        cell_to_rows.setdefault(key, []).append(i)

    def one_cell(cell_key, row_idx_list, cell_seed):
        rng = np.random.default_rng(cell_seed)
        rows = np.asarray(row_idx_list, dtype=int)
        nA = len(rows)
        boots = np.empty(B, dtype=float)

        for b in range(B):
            samp_rows = rows[rng.integers(0, nA, size=nA)]
            s = int(rng.integers(0, S_total))

            z_sum = 0.0 + 0.0j
            for rr in samp_rows:
                n_steps = int(nsteps_arr[rr])
                mu, kappa = direction[s, rr], kappa_all[s, rr]

                y_rep = rng.vonmises(mu, kappa, size=n_steps)
                u = np.exp(1j * y_rep)

                if bootstrap_steps:
                    idx = rng.integers(0, n_steps, size=n_steps)
                    z_sum += u[idx].mean()
                else:
                    z_sum += u.mean()

            boots[b] = float(np.real(z_sum / nA))

        low, high = linear_hdi(boots, ci)
        return {
            "density": cell_key[0],
            "order": cell_key[1],
            "n_animals": int(nA),
            "model_mean": float(boots.mean()),
            "model_low": float(low),
            "model_high": float(high),
        }

    cells = list(cell_to_rows.items())
    cell_seeds = rng_master.integers(0, 2**32 - 1, size=len(cells), dtype=np.uint32)

    from joblib import Parallel, delayed

    out = Parallel(n_jobs=n_jobs, prefer="threads", verbose=0)(
        delayed(one_cell)(cell_key, row_idx_list, int(cell_seeds[i]))
        for i, (cell_key, row_idx_list) in enumerate(cells)
    )

    return pd.DataFrame(out)


def individual_ppc(df, idata, b_boot=800, s_ppc=400, boot_seed=123,
                   ppc_seed=2025, hdp=0.95):
    """Per animal, within one order-density condition: the within-animal
    bootstrap of the alignment statistic (data) against the individual
    level posterior predictive (model: simulate the same number of steps
    from that animal's own mu/kappa). Returns a one-row-per-animal table;
    the 6x6 panel grid is drawn by the plots module."""
    animal_tbl, direction, kappa_all = fitted_animals(idata, df)
    S_total = len(direction)
    y_by_animal = {str(aid): g["y"].to_numpy()
                   for aid, g in df.groupby("animal_id", observed=True)}

    def alignment_stat(y):
        y = np.asarray(y, dtype=float)
        return float(np.real(np.exp(1j * y).mean()))

    rng_master = np.random.default_rng(ppc_seed)
    out_rows = []

    for j, row in enumerate(animal_tbl.itertuples(index=False)):
        aid = row.animal_id
        n_steps = int(row.n_steps)
        y_obs = y_by_animal[aid]

        # ---- DATA bootstrap ----
        boots = bootstrap_statistic(y_obs, alignment_stat, n_boot=b_boot, seed=boot_seed + j)
        data_mean = float(boots.mean())
        data_low, data_high = linear_hdi(boots, hdp)

        # ---- MODEL PPC ----
        draw_idx = rng_master.choice(S_total, size=min(s_ppc, S_total), replace=False)

        mu, kappa = direction[draw_idx, j], kappa_all[draw_idx, j]

        rng = np.random.default_rng(ppc_seed + 10_000 + j)
        reps = np.empty(len(draw_idx), dtype=float)
        for i in range(len(draw_idx)):
            y_rep = rng.vonmises(mu[i], kappa[i], size=n_steps)
            reps[i] = alignment_stat(y_rep)

        model_mean = float(reps.mean())
        model_low, model_high = linear_hdi(reps, hdp)

        out_rows.append({
            "animal_id": aid,
            "density": float(row.density),
            "order": float(row.order),
            "data_mean": data_mean,
            "data_low": data_low,
            "data_high": data_high,
            "model_mean": model_mean,
            "model_low": model_low,
            "model_high": model_high,
        })

    return pd.DataFrame(out_rows)


def condition_resultant_lengths(z, n, condition, min_steps=10):
    """Mean resultant length within and between animals in each condition.

    ``z`` is the mean vector of each animal's headings, (..., animal), ``n``
    its number of headings and ``condition`` its condition, numbered from 0.
    ``within`` is the mean length of the vectors of the animals with at least
    ``min_steps`` headings, and ``between`` the resultant length of all animals'
    mean directions. Returns both, (..., condition)."""
    within, between = [], []
    for c in range(condition.max() + 1):
        here = condition == c
        within.append(np.abs(z[..., here & (n >= min_steps)]).mean(-1))
        between.append(np.abs((z[..., here] / np.abs(z[..., here])).mean(-1)))
    return np.stack(within, -1), np.stack(between, -1)


def resultant_length_ppc(idata, df, n_draws=1000, min_steps=10, ci=0.9, seed=2025):
    """Posterior predictive check of the variation within and between animals.

    For each of ``n_draws`` posterior draws, simulates a new experiment from
    the density x order fit ``idata``: as many animals in each condition and as
    many headings for each as in ``df``, every animal with a new mean direction
    and a new concentration from the population. The mean resultant lengths
    (:func:`condition_resultant_lengths`) of the simulated headings are then
    comparable with those of the data. One row per level (``within`` or
    ``between``) and condition, with the ``observed`` value and the ``mean``,
    ``low`` and ``high`` of the simulations."""
    from .direction_agreement import direction_agreement_eta

    rng = np.random.default_rng(seed)
    post = idata.posterior
    animals = df.assign(z=np.exp(1j * df["y"])).groupby("animal_id", observed=True).agg(
        z=("z", "mean"), n=("z", "size"), density=("density", "first"), order=("order", "first"))
    conditions = animals.groupby(["density", "order"])
    condition, n = conditions.ngroup().to_numpy(), animals["n"].to_numpy()
    draws = rng.choice(post.sizes["chain"] * post.sizes["draw"], n_draws, replace=False)
    sigma, mu = (post[name].values.reshape(-1, 1)[draws] for name in ("sigma", "mu"))
    kappa = np.exp(direction_agreement_eta(idata, df, "kappa")[draws]
                   + sigma * rng.normal(size=(n_draws, len(n))))
    kappa_mu = np.logaddexp(0.0, direction_agreement_eta(idata, df, "kmu")[draws])
    direction = rng.vonmises(mu, kappa_mu)
    animal, first = np.repeat(np.arange(len(n)), n), np.r_[0, np.cumsum(n)[:-1]]
    z = np.empty(direction.shape, complex)
    for s in range(n_draws):
        z[s] = np.add.reduceat(
            np.exp(1j * rng.vonmises(direction[s, animal], kappa[s, animal])), first) / n
    observed = condition_resultant_lengths(animals["z"].to_numpy(), n, condition, min_steps)
    simulated = condition_resultant_lengths(z, n, condition, min_steps)
    keys = conditions.size().index.to_frame(index=False)
    tables = []
    for level, seen, reps in zip(("within", "between"), observed, simulated, strict=True):
        low, high = linear_hdi(reps, ci, axis=0)
        tables.append(keys.assign(level=level, observed=seen, mean=reps.mean(0), low=low, high=high))
    return pd.concat(tables, ignore_index=True)
