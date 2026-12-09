import time, cProfile, pstats, numpy as np
from common import *
from unwrap.inference import loo_group_marginal
t=time.perf_counter()
r = loo_group_marginal(idata, ids, mu=mu, kappa=kappa, y=y, concentration_sigma="kappa_1|animal_id_sigma", n_nodes=60)
print("total", time.perf_counter()-t, r)
np.savez("baseline.npz", ll=r.log_lik.values, elpd_i=r.elpd_i, k=r.pareto_k, groups=r.groups)
cProfile.run('loo_group_marginal(idata, ids, mu=mu, kappa=kappa, y=y, concentration_sigma="kappa_1|animal_id_sigma", n_nodes=60)', "prof.out")
pstats.Stats("prof.out").sort_stats("tottime").print_stats(14)
