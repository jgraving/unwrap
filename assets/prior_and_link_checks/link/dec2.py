import lk
from locust_decision import fit
fit.SAMPLER["draws"]=2*fit.SAMPLER["draws"]; print(fit.SAMPLER, fit.SEED, flush=True)
i=fit.sample(lk.dec()[0]); i.to_netcdf(lk.OUT+"dec2.nc"); print("saved", dict(i.posterior.sizes), int(i.sample_stats.diverging.sum()))
