"""Log-link versions of each study's final model: only the concentration link and its priors differ."""
import inspect, sys, time, numpy as np, bambi as bmb, unwrap
assert "link-check/unwrap/unwrap" in unwrap.__file__, unwrap.__file__
OUT = "WORK/link-check/out/"
# (intercept SD, slope SD, between-animal SD) on log kappa; medians as in the softplus priors
PR = {"od": (.5, 1., 1.), "beetles": (.25, .25, .25), "beetlesw": (.5, .5, .5),
      "bats": (.25, .25, .25), "batsw": (.5, .5, .5), "dec": (.25, None, .75)}
def rep(src, pairs):
    for a, b in pairs:
        assert src.count(a) >= 1, a
        src = src.replace(a, b)
    return src
def patched(mod, fn, pairs):
    ns = dict(mod.__dict__); exec(rep(inspect.getsource(getattr(mod, fn)), pairs), ns); return ns[fn]

def od():
    from locust_marching import models as m, fit
    i, s, h = PR["od"]
    sp = {k: (v[0], s) for k, v in m.SLOPE_PRIORS.items()}
    ns_f = patched(m, "hierarchical_model", [("mu=inverse_softplus(2.0), sigma=0.5", f"mu=np.log(2.0), sigma={i}"),
        ("sigma=SIGMA_PRIOR", f"sigma={h}"), ('BAMBI_LINKS["softplus"]', '"log"')])
    ns_f.__globals__["SLOPE_PRIORS"] = sp
    df = fit.load_steps(); return ns_f(df, "t_density * t_order"), df
def beetles(k):
    from beetle_light_pollution import models as m, data
    i, s, h = PR[k]
    pri = {"Intercept": bmb.Prior("Normal", mu=np.log(5.0), sigma=i), "Light": bmb.Prior("Normal", mu=0, sigma=s),
           "1|Individual": bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=h), noncentered=True),
           "Light|Individual": bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=h), noncentered=True)}
    f = patched(m, "treatment_model", [('LINKS["softplus"]', '"log"')])
    f.__globals__["treatment_priors"] = lambda: {**m.treatment_priors(), "kappa": pri}
    df = data.load_beetle_model_table(); return f(df), df
def bat_table():
    from bat_homing import figure_core
    from pathlib import Path
    return figure_core.model_table(Path("HOME/.cache/unwrap-data/unwrap-data"), "harmonic")[1]
def bats(k):
    from bat_homing import models as m
    i, s, h = PR[k]
    f = patched(m, "vmu_model", [("mu=inverse_softplus(5.0), sigma=1.0", f"mu=np.log(5.0), sigma={i}"),
        ('pm.HalfNormal("sigma_kappa_tag", sigma=1.0)', f'pm.HalfNormal("sigma_kappa_tag", sigma={h})'),
        ('pm.Normal("kappa_treat", mu=0.0, sigma=1.0', f'pm.Normal("kappa_treat", mu=0.0, sigma={s}'),
        ("pt.softplus(eta_kappa)", "pt.exp(eta_kappa)")])
    df = bat_table(); return f(df), df
def dec():
    from locust_decision import models as m, fit
    i, _, h = PR["dec"]
    f = patched(m, "build_bimodal", [("mu=inverse_softplus(2.0),", "mu=np.log(2.0),"), ("sigma=0.5, shape=(2,))\n        pm.Deterministic(\"kappa_pop\"", f"sigma={i}, shape=(2,))\n        pm.Deterministic(\"kappa_pop\""),
        ('pm.HalfNormal("kappa_sigma_unsorted", sigma=1.5', f'pm.HalfNormal("kappa_sigma_unsorted", sigma={h}'), ("pt.softplus(", "pt.exp(")])
    df = fit.load_steps(); return f(df), df
def build(job):
    return od() if job == "od" else dec() if job == "dec" else beetles(job) if job.startswith("beetles") else bats(job)
def main(job):
    import pymc as pm
    t = time.time(); model, df = build(job); print(job, len(df), flush=True)
    if job == "od":
        from locust_marching import fit; print(model, flush=True)
        idata = fit.fit_hierarchical(model, seed=fit.SEED)
    elif job.startswith("beetles"):
        from beetle_light_pollution import fit; model.build(); print(model, flush=True)
        idata = model.fit(**fit.TREATMENT_SAMPLER, random_seed=fit.SEED, progressbar=False)
    elif job == "dec":
        from locust_decision import fit; print(model.basic_RVs, flush=True); idata = fit.sample(model)
    else:
        from bat_homing import fit; keep = [v.name for v in model.unobserved_RVs if v.name not in fit.VMU_STRIPPED_POSTERIOR]
        with model: idata = pm.sample(**fit.VMU_SAMPLER, random_seed=fit.SEED, progressbar=False, var_names=keep)
    idata.to_netcdf(OUT+job+".nc")
    print(job, "saved", f"{(time.time()-t)/60:.1f} min div", int(idata.sample_stats.diverging.sum()), "sampler", "nutpie" if "maxdepth_reached" in idata.sample_stats else "pymc", flush=True)
if __name__ == "__main__": main(sys.argv[1])
