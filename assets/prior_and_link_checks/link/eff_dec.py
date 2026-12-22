import lk, numpy as np, arviz as az
from locust_decision import fit, posthoc as ph
for n,i in (("softplus",fit.load_pinned("bimodal")),("log",az.from_netcdf(lk.OUT+"dec2.nc"))):
    P=i.posterior
    if n=="log": print("exp check", float(abs(np.sort(np.exp(P.kappa_log_pop_unsorted.values),-1)-np.sort(P.kappa_pop.values,-1)).max()))
    d=ph.hypothesis_density_stats(i); c,x=d["centers"],d["xerr"]
    f,p=ph._population_mixture_logp(i); h=ph.hypothesis_elpd_individual_stats(i)["p_gt_all"][:-1]
    print(n,"uniform",round(d["p_uniform"],3),"forward/lateral density",[f"{c[k]:.4f} [{c[k]-x[0,k]:.4f}, {c[k]+x[1,k]:.4f}]" for k in (0,1)],"P(lateral>forward)",(p>f).mean(),"locusts >.9",(h>.9).sum(),"<.5",(h<.5).sum(),"<.1",(h<.1).sum())
