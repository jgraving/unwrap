import sys, time, json, numpy as np, pymc as pm
backend, which = sys.argv[1], sys.argv[2]   # backend: pymc|nutpie ; which: bambi|suff
TUNE, DRAWS, CH, SEED, TA = 1000, 1000, 4, 123, 0.9
NAMES=["Intercept","t_density","t_order","t_density:t_order","kappa_Intercept","kappa_t_density","kappa_t_order","kappa_t_density:t_order","kappa_1|animal_id_sigma","kappa_1|animal_id_offset"]
if which=="bambi":
    from build import build, load; pmm=build(load()).backend.model
else:
    from pymodels import suff_model; pmm=suff_model()
out={"backend":backend,"model":which}
t0=time.perf_counter()
if backend=="nutpie":
    import nutpie
    cm=nutpie.compile_pymc_model(pmm, backend="numba")
    out["compile_s"]=time.perf_counter()-t0
    t1=time.perf_counter()
    idata=nutpie.sample(cm, draws=DRAWS, tune=TUNE, chains=CH, cores=CH, target_accept=TA, seed=SEED, progress_bar=False)
    out["sample_s"]=time.perf_counter()-t1
    steps=idata.warmup_sample_stats["n_steps"].values.sum()+idata.sample_stats["n_steps"].values.sum()
    div=int(idata.sample_stats["diverging"].values.sum())
else:
    t1=time.perf_counter()
    with pmm:
        idata=pm.sample(draws=DRAWS, tune=TUNE, chains=CH, cores=CH, target_accept=TA, random_seed=SEED, progressbar=False, compute_convergence_checks=False, discard_tuned_samples=False)
    out["sample_s"]=time.perf_counter()-t1
    out["compile_s"]=0.0
    ss=idata.sample_stats; wss=idata.warmup_sample_stats
    steps=ss["n_steps"].values.sum()+wss["n_steps"].values.sum()
    div=int(ss["diverging"].values.sum())
out["grad_evals"]=int(steps); out["divergences"]=div
post=idata.posterior
arrs=[]
for n in NAMES:
    v=np.asarray(post[n].values)
    arrs.append(v.reshape(v.shape[0],v.shape[1],-1))
A=np.concatenate(arrs,axis=2)
np.save(f"draws_{backend}_{which}.npy", A)
out["total_s"]=time.perf_counter()-t0
print(json.dumps(out)); json.dump(out, open(f"run_{backend}_{which}.json","w"))
