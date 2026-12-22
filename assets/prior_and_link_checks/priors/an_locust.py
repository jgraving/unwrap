"""usage: an_locust.py cur|new"""
import sys, pickle
sys.path.insert(0, "WORK/priors/scripts")
from common import *
import pandas as pd, arviz as az
from unwrap.circular import linear_hdi
key = sys.argv[1]; O = "WORK/priors/out/"
if key == "new": m = patch_locust()
else: from locust_marching import models as m
from locust_marching import fit, posthoc
df = fit.load_steps(); fits = {}; gates = []; coefs = []
def summ(name, idata):
    g = posthoc.sampling_gates(idata); g["model"] = name; gates.append(g); print(g, flush=True)
    for v in idata.posterior.data_vars:
        if idata.posterior[v].ndim == 2 and v != "Intercept":
            d = idata.posterior[v].values.ravel(); coefs.append((name, v, d.mean(), *linear_hdi(d, .9)))
for q, (n, rhs) in enumerate(m.MODELS):
    model = m.hierarchical_model(df, rhs)
    i = az.from_netcdf(O+f"locust_{q}.nc") if key == "new" else fit.load_pinned(fit.candidate_name(rhs), meta=fit.candidate_meta(rhs), data=df[fit.FIT_COLUMNS])
    i = fit.uncentre_intercepts(model, i); summ(n, i); fits[n] = (model, i)
i = az.from_netcdf(O+"locust_final.nc") if key == "new" else fit.load_pinned(fit.FINAL, meta=fit.final_meta(), data=df[fit.FIT_COLUMNS])
summ("final", i)
s = {n: f[1].posterior["kappa_1|animal_id_sigma"].values.ravel() for n, f in fits.items()}
r = {"gates": pd.DataFrame(gates), "coefs": pd.DataFrame(coefs, columns=["model", "term", "mean", "lo", "hi"])}
rows = []
for n in ("Order", "Density", "Density + Order", "Density × Order"):
    v = 1 - s[n]**2/s["Intercept-only"]**2; rows.append((n, v.mean(), *linear_hdi(v, .9), 1-(s[n]**2).mean()/(s["Intercept-only"]**2).mean()))
r["var_share"] = pd.DataFrame(rows, columns=["model", "mean", "lo", "hi", "from_means"])
for k in r: print(r[k].round(4).to_string(), flush=True)
pickle.dump(r, open(O+f"an_locust_{key}.pkl", "wb"))
fits['Density × Order (final)'] = (model, i)
t, res = posthoc.loio_comparison(fits, df)
r["loio"] = t; r["elpd_i"] = {n: pd.Series(x.elpd_i, index=x.groups) for n, x in res.items()}; r["high_k"] = posthoc.high_k_individuals(res)
print(t.to_string()); print(r["high_k"].to_string())
d = r["elpd_i"]["Order"]-r["elpd_i"]["Intercept-only"]; print("order - intercept", d.sum(), np.sqrt(len(d))*d.std(ddof=1))
pickle.dump(r, open(O+f"an_locust_{key}.pkl", "wb"))
