import json, numpy as np
from scipy.special import logsumexp
import arviz as az
from loio_lib import read_rust, marg_loglik, G, N_ALL
res=json.load(open("loio_results.json"))
e=np.array([r["elpd"] for r in res]); t=np.array([r["seconds"] for r in res])
print("exact LOIO elpd", e.sum(), "se", np.sqrt(G*e.var()), "total fit s", t.sum(), "divs", sum(r["div"] for r in res), "max rhat fixed", max(r["max_rhat_fixed"] for r in res))
# PSIS leave-one-animal-out from full fit, integrated offset
A=read_rust("draws_rust_suff.bin",453).reshape(-1,453)
LL=np.stack([marg_loglik(A,i) for i in range(G)],axis=1)  # (S,G)
import xarray as xr
ll=xr.DataArray(LL.reshape(4,-1,G),dims=("chain","draw","animal"))
dt=az.from_dict({"posterior":{"x":np.zeros((4,LL.shape[0]//4))},"log_likelihood":{"y":LL.reshape(4,-1,G)}})
lo=az.loo(dt, var_name="y", pointwise=True)
print(lo)
k=np.asarray(lo.pareto_k).ravel(); ep=np.asarray(lo.elpd_i).ravel() if hasattr(lo,'elpd_i') else np.asarray(lo.loo_i).ravel()
print("PSIS elpd", ep.sum(), "k>0.7:", (k>0.7).sum(), "max k", k.max(), "max |diff| per animal", np.abs(ep-e).max(), "sum diff", (ep-e).sum())
