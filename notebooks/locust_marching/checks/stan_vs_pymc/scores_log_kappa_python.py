import sys, numpy as np, pandas as pd, arviz as az
sys.path.insert(0,"unwrap/notebooks"); sys.path.insert(0,"unwrap")
from locust_marching import posthoc
df=pd.read_pickle("df.pkl"); D="unwrap-fits/fit_cache/locust_density_own_direction_"
N={"DxO_sampled":"t_densityxt_order","Intercept_only_ta95":"intercept_ta95","Density_x_Order":"t_densityxt_order_integrated","Density_Order":"t_densitypt_order","Order":"t_order","Density":"t_density","Intercept_only":"intercept"}
def hdi(x,p=.9):
    x=np.sort(x); k=int(np.floor(p*len(x))); w=x[k:]-x[:-k]; i=w.argmin(); return x[i],x[i+k]
for nm in sys.argv[1:]:
    t=az.from_netcdf(D+N[nm]+".nc"); P=t.posterior; rows={}
    for v in P.data_vars:
        if P[v].ndim>3 or v in("z","direction") or P[v].size/ (P.sizes["chain"]*P.sizes["draw"])>10: continue
        a=P[v].values.reshape(P.sizes["chain"]*P.sizes["draw"],-1)
        for j in range(a.shape[1]):
            x=a[:,j]; l,h=hdi(x); m=np.angle(np.exp(1j*x).mean()) if v=="mu" else x.mean(); rows[v if a.shape[1]==1 and P[v].ndim==2 else f"{v}[{j+1}]"]=[m,l,h,x.std()]
    pd.DataFrame(rows,index=["mean","lo","hi","sd"]).T.to_csv(f"cmp_log/{nm}_py_est.csv")
    L=posthoc.direction_agreement_group_loo(t,df)
    if "direction" in P:
        d=P.direction.values.reshape(-1,P.direction.shape[-1]); L["direction"]=np.angle(np.exp(1j*d).mean(0))
    L.to_csv(f"cmp_log/{nm}_py_loio.csv"); print(nm,"elpd",L.elpd_i.sum(),"k>.7",(L.pareto_k>.7).sum(),"max",L.pareto_k.max(),flush=True)
