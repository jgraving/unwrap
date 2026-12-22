import sys, time
sys.path.insert(0, "WORK/priors/scripts")
from common import *
OUT = "WORK/priors/out/"
def done(name, idata, t):
    idata.to_netcdf(OUT+name+".nc")
    print(name, "saved", f"{(time.time()-t)/60:.1f} min", "div", int(idata.sample_stats.diverging.sum()), flush=True)
def main(job):
    t = time.time(); print(job, "start", time.strftime("%F %T"), flush=True)
    kind, arg = job.split("=")
    if kind in ("zebra", "zsp"):
        from zebra_group_escape import models
        cap = {"uncapped": 1-1e-6, "c999": .999, "c99": .99, "raw": None}[arg]
        if kind == "zebra":
            model = models.build_model("+ neighbor alignment", zebra_raw_table() if arg == "raw" else zebra_table(cap))
        else:
            model = zebra_softplus_model(zebra_raw_table() if arg == "raw" else zebra_softplus_table(cap))
        model.build(); print(model, flush=True)
        idata = model.fit(random_seed=42, progressbar=False, **models.MODEL_SAMPLING)
    else:
        m = patch_locust()
        from locust_marching import fit
        df = fit.load_steps()
        rhs = "t_density * t_order" if arg == "final" else m.MODELS[int(arg)][1]
        model = m.hierarchical_model(df, rhs); print(model, flush=True)
        if arg == "final":
            idata = model.fit(**fit.FINAL_SAMPLER, random_seed=123, progressbar=False)
        else:
            idata = fit.fit_hierarchical(model, seed=123)
    done(job.replace("=", "_"), idata, t)
if __name__ == "__main__":
    main(sys.argv[1])
