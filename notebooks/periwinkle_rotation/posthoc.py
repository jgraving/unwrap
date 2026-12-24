"""Post-hoc quantities of the periwinkle rotation example.

* :func:`convergence_gate`: R-hat, bulk ESS and divergences of every fit's
  scalar parameters (the circular R-hat and ESS for the identity-link
  intercept, which is an angle);
* :func:`mean_direction_draws`: posterior draws of the mean direction on a
  grid of distances, shown in the original frame;
* :func:`residual_bias`: per draw, the circular mean of the residuals
  (observed heading minus fitted mean direction), the model's systematic
  bias, in the original frame;
* :func:`pointwise_elpd` and :func:`elpd_diff_vs_best`: PSIS-LOO per
  observation, and each model's ELPD difference from the best model of its
  frame with the standard error of the paired difference.
"""
from __future__ import annotations

import warnings

import arviz as az
import numpy as np

from unwrap.circular import circular_mean
from unwrap.diagnostics import circular_ess, circular_rhat
from unwrap.inference import elpd_diff_from_pointwise, loo_pointwise, pareto_k_report
from unwrap.link.numpy import circular_modulo

from periwinkle_rotation import data, models

#: Gate thresholds (AGENTS.md): R-hat <= 1.01, bulk ESS >= 400, no divergences.
RHAT_MAX, ESS_MIN = 1.01, 400
#: Rotating the headings by pi/2 puts the mean directions next to the bound
#: of the 2arctan link, which the sampler can reach only by sending the
#: linear predictor towards infinity. This fit is expected not to converge
#: (no seed was ever reliable), and the figure says so.
EXPECTED_NOT_CONVERGED = {("rotated", "vm_tan2")}


def frame_offset(frame):
    """Rotation that takes ``frame`` back to the original frame."""
    return data.ROTATION if frame == "rotated" else 0.0


def _draws(idata, name):
    return idata.posterior[name].transpose("chain", "draw").values


def convergence_gate(fits):
    """``{(frame, model): {rhat, param, ess, divs, passed, should_converge}}``.

    ``fits`` is :func:`fit.load_all`'s result. Only the scalar free
    parameters are gated, not the per-observation ``mu``."""
    gate = {}
    for frame, by_model in fits.items():
        for name, (_, idata) in by_model.items():
            post = idata.posterior
            free = [k for k, v in post.data_vars.items() if set(v.dims) <= {"chain", "draw"}]
            rhat, ess = {}, {}
            for k in free:
                x = _draws(idata, k)
                if name == "vm_identity" and k == "Intercept":
                    rhat[k], ess[k] = circular_rhat(x), circular_ess(x)
                else:
                    rhat[k] = float(az.rhat(x))
                    ess[k] = float(az.ess(x, method="bulk"))
            param = max(rhat, key=rhat.get)
            divs = int(idata.sample_stats["diverging"].sum())
            ess_min = min(ess.values())
            passed = rhat[param] <= RHAT_MAX and ess_min >= ESS_MIN and divs == 0
            gate[(frame, name)] = dict(rhat=rhat[param], param=param, ess=ess_min, divs=divs,
                                       passed=passed,
                                       should_converge=(frame, name) not in EXPECTED_NOT_CONVERGED)
    return gate


def check_gate(gate):
    """Print the gate and raise if a fit that should converge did not."""
    for (frame, name), g in gate.items():
        verdict = "pass" if g["passed"] else (
            "FAIL" if g["should_converge"] else "did not converge (expected)")
        print(f"{frame:8s} {name:12s} R-hat {g['rhat']:.3f} ({g['param']}), "
              f"bulk ESS {g['ess']:.0f}, divergences {g['divs']}: {verdict}")
    bad = [k for k, g in gate.items() if g["should_converge"] and not g["passed"]]
    if bad:
        raise AssertionError(f"convergence gate failed for {bad}")


def converged(gate, frame, name):
    return gate[(frame, name)]["passed"]


def distance_grid(df, n=400):
    """Distances spanning the data, and their log1p (the predictor)."""
    d = np.linspace(df["distance"].min(), df["distance"].max(), n)
    return d, np.log1p(d)


def mean_direction_draws(frame, name, idata, x):
    """Draws ``(n_draws, len(x))`` of the mean direction at predictor
    values ``x`` (computed from the coefficients), rotated back into the original frame. Angles are not
    wrapped (:func:`unwrap.intervals.circular_band` handles the circle)."""
    mu = models.mean_direction(name, _draws(idata, "Intercept").ravel(),
                               _draws(idata, models.PREDICTOR).ravel(), x)
    return mu - frame_offset(frame)


def fitted_mu(frame, name, idata, df):
    """Draws ``(n_draws, n_obs)`` of the mean direction at the observed
    distances, rotated back into the original frame."""
    return mean_direction_draws(frame, name, idata, df[models.PREDICTOR].to_numpy())


def check_mean_direction(frame, name, idata, df, atol=1e-8):
    """Check :func:`models.mean_direction` against the fit itself: the
    likelihood evaluated at it must reproduce the stored pointwise
    log-likelihood. Returns the largest absolute difference.

    This guards against reading Bambi's own ``mu`` for the 2arctan link,
    which is the wrapped linear predictor rather than 2 arctan(eta)."""
    from scipy.stats import norm, vonmises

    y = df[data.FRAMES[frame]].to_numpy()
    mu = fitted_mu(frame, name, idata, df) + frame_offset(frame)
    ll = idata.log_likelihood[data.FRAMES[frame]].transpose("chain", "draw", ...).values
    ll = ll.reshape(-1, ll.shape[-1])
    if name == "gaussian":
        expect = norm.logpdf(y, mu, _draws(idata, "sigma").reshape(-1, 1))
    else:
        expect = vonmises.logpdf(y, _draws(idata, "kappa").reshape(-1, 1), loc=mu)
    err = float(np.abs(expect - ll).max())
    if err > atol:
        raise AssertionError(f"{frame} {name}: mean direction does not reproduce the "
                             f"stored log-likelihood (max difference {err:.3g})")
    return err


def residual_bias(frame, name, idata, df):
    """Per-draw circular mean of the residuals, in the original frame."""
    res = df["direction_unshifted"].to_numpy() - fitted_mu(frame, name, idata, df)
    return circular_mean(res, axis=1)


def pointwise_elpd(idata):
    """PSIS-LOO ``(elpd_i, pareto_k)``. With 31 observations a few k-hat
    values can exceed 0.7; they are reported by :func:`loo_table`."""
    with warnings.catch_warnings(), np.errstate(over="ignore"):
        warnings.filterwarnings("ignore", message="Estimated shape parameter of Pareto")
        elpd_i, k, _ = loo_pointwise(idata)
    return elpd_i, k


def elpd_diff_vs_best(by_model, frame=None, gate=None):
    """``({model: (diff, se)}, best)`` within one frame: each model's summed
    pointwise ELPD minus the best model's, with the standard error of the
    paired difference (:func:`unwrap.inference.elpd_diff_from_pointwise`);
    0 and 0 for the best model. With ``frame`` and ``gate``, the reference
    is the best model among the fits that converged, so a fit that is not a
    usable posterior never becomes the baseline."""
    elpd = {name: pointwise_elpd(idata)[0] for name, (_, idata) in by_model.items()}
    candidates = [n for n in elpd if gate is None or converged(gate, frame, n)]
    best = max(candidates, key=lambda n: elpd[n].sum())
    out = {}
    for name, e in elpd.items():
        out[name] = (0.0, 0.0) if name == best else elpd_diff_from_pointwise(e, elpd[best])
    return out, best


def summary(fits, df, gate=None):
    """The numbers the figure and text use, as a JSON-ready dict."""
    gate = gate if gate is not None else convergence_gate(fits)
    out = {"n": int(len(df)), "rotation_radians": float(data.ROTATION), "frames": {}}
    for frame, by_model in fits.items():
        diffs, best = elpd_diff_vs_best(by_model, frame, gate)
        rows = {}
        for name, (_, idata) in by_model.items():
            bias = residual_bias(frame, name, idata, df)
            elpd_i, k = pointwise_elpd(idata)
            g = gate[(frame, name)]
            rows[name] = {
                "converged": bool(g["passed"]),
                "rhat_max": round(g["rhat"], 4), "rhat_param": g["param"],
                "ess_bulk_min": round(g["ess"], 1), "divergences": g["divs"],
                "bias_mean": round(float(np.angle(np.mean(np.exp(1j * bias)))), 4),
                "elpd_loo": round(float(elpd_i.sum()), 3),
                "elpd_diff": round(diffs[name][0], 3), "elpd_diff_se": round(diffs[name][1], 3),
                "pareto_k_gt_0.7": pareto_k_report(k)["n_gt"],
            }
        out["frames"][frame] = {"best": best, "models": rows}
    return out


def wrap(x):
    """Wrap to [-pi, pi)."""
    return circular_modulo(np.asarray(x, float))
