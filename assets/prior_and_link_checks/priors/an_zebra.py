"""usage: an_zebra.py KEY  (KEY: pin | uncapped | c999 | sp99 | sp999 | ladder) -> out/an_KEY.pkl"""
import sys, pickle
sys.path.insert(0, "WORK/priors/scripts")
from common import *
import pandas as pd, arviz as az
from zebra_group_escape import fit, models, posthoc
from unwrap.circular import linear_hdi, circular_summary
key = sys.argv[1]; O = "WORK/priors/out/"
N = "+ neighbor alignment"
if key == "ladder":
    df = zebra_table(.99); res = {}
    for n in models.MODELS:
        i = fit.load_pinned(fit.fit_name(n), meta=fit.fit_meta(n, df), data=df)
        t = posthoc.loio_comparison({n: (None, i)}, df)
        res[n] = (t.attrs["elpd_i"][n], t.attrs["pareto_k"][n]); print(n, float(t.elpd_loio[0]), t.attrs["pareto_k"][n].max(), flush=True)
    pickle.dump(res, open(O+"an_ladder.pkl", "wb")); sys.exit()
cap = {"pin": .99, "uncapped": 1-1e-6, "c999": .999, "sp99": .99, "sp999": .999, "spraw": None, "lograw": None}[key]
sp = key.startswith("sp")
df = zebra_raw_table() if key in ("spraw", "lograw") else zebra_softplus_table(cap) if sp else zebra_table(cap)
idata = fit.load_pinned(fit.fit_name(N), meta=fit.fit_meta(N, df), data=df) if key == "pin" else \
    az.from_netcdf(O + {"uncapped": "zebra_uncapped", "c999": "zebra_c999", "sp99": "zsp_c99", "sp999": "zsp_c999", "spraw": "zsp_raw", "lograw": "zebra_raw"}[key] + ".nc")
kw = {}
if sp:
    posthoc.KAPPA_LINK = models.KAPPA_LINK = "softplus"
    posthoc._kappa_of = lambda e: np.logaddexp(0., e)
    kw = dict(backend="numpy")
r = {"key": key}
# gates
g = posthoc.fit_gate(idata)
s = circular_summary(idata, circ_var_names=[v for v in posthoc._STEP_ANGLES if v in idata.posterior])
s = s[[c for c in s.columns if c in ("r_hat", "ess_bulk", "ess_tail")]].astype(float)
g.update(worst_rhat=s.r_hat.idxmax(), worst_bulk=s.ess_bulk.idxmin(), min_ess_tail=s.ess_tail.min(), worst_tail=s.ess_tail.idxmin())
r["gate"] = g; print(g, flush=True)
# coefficients
sdL = df.attrs["sp_sd"] if "sp_sd" in df.attrs else float(df.LogGroupKappa.std()); r["sd_align"] = sdL
rows = []
for v in idata.posterior.data_vars:
    if v.startswith("kappa_") and idata.posterior[v].ndim == 2:
        d = idata.posterior[v].values.ravel(); lo, hi = linear_hdi(d, .9)
        rows.append((v, d.mean(), lo, hi))
        if "AlignmentZ" in v: rows.append((v+" per unit", d.mean()/sdL, lo/sdL, hi/sdL))
b = [idata.posterior[v].values.ravel() for v in ("kappa_AlignmentZ", "kappa_Approach:AlignmentZ")]
for nm, f in (("alignment slope after approach", 1.), ("alignment slope after approach per unit", 1/sdL)):
    d = (b[0]+b[1])*f; rows.append((nm, d.mean(), *linear_hdi(d, .9)))
r["coef"] = pd.DataFrame(rows, columns=["term", "mean", "lo", "hi"]); print(r["coef"].round(3).to_string(), flush=True)
# decomposition
d = posthoc.approach_decomposition(idata, df, **kw); r["dec"] = d["contrib"]; r["R"] = d["R"]
print(d["contrib"].round(3).to_string(), d["R"], flush=True)
# observed / predicted resultant length by raw alignment bin
y = df.Heading.to_numpy(float)-df.GroupHeading.to_numpy(float); a = df.GroupAlignment.to_numpy(float); x = df.Approach.to_numpy(float)
sim = posthoc._simulate_rel_heading(idata, df, 400, np.random.default_rng(1))
edges = [0, .4, .5, .7, .9, .99, .995, .999, .9999, 1.0]; rows = []
mrl = lambda t: np.abs(np.exp(1j*t).mean(-1))
for p in (0, 1):
    for lo, hi in zip(edges, edges[1:]):
        m = (x == p) & (a > lo) & (a <= hi)
        if m.sum() < 5: rows.append((p, lo, hi, m.sum(), np.nan, np.nan, np.nan, np.nan)); continue
        q = mrl(sim[:, m]); rows.append((p, lo, hi, m.sum(), mrl(y[m]), q.mean(), *linear_hdi(q, .9)))
r["bins"] = pd.DataFrame(rows, columns=["approach", "a_lo", "a_hi", "n", "obs", "pred", "lo", "hi"]); print(r["bins"].round(3).to_string(), flush=True)
pickle.dump(r, open(O+f"an_{key}.pkl", "wb"))
t = posthoc.loio_comparison({N: (None, idata)}, df)
r["elpd_i"] = t.attrs["elpd_i"][N]; r["k"] = t.attrs["pareto_k"][N]
print("LOIO", r["elpd_i"].sum(), "max k", r["k"].max(), r["k"].idxmax(), "n>0.7", (r["k"] > .7).sum())
pickle.dump(r, open(O+f"an_{key}.pkl", "wb"))
