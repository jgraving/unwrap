import inspect, sys, json, time
import numpy as np, bambi as bmb, unwrap
assert "wider-priors-zebra-order/unwrap/unwrap" in unwrap.__file__
from unwrap.link import inverse_softplus

def zebra_table(cap):
    from zebra_group_escape import data
    data.ALIGN_CLIP = (1e-3, cap)
    return data.build_zebra_step_table()

def patch_locust():
    """SLOPE_PRIORS (concentration) and the between-locust SD prior; nothing else."""
    from locust_marching import models as m
    m.SLOPE_PRIORS = {"t_density": (0.5*np.pi, 2.0), "t_order": (0.5*np.pi, 2.0),
                      "t_density:t_order": (0.25*np.pi, 2.0)}
    src = inspect.getsource(m.hierarchical_model)
    old = '''sigma=bmb.Prior("Normal", mu=inverse_softplus(1.0), sigma=0.3,
                            transform=LogExpM1())'''
    assert src.count(old) == 1
    exec(src.replace(old, 'sigma=bmb.Prior("HalfNormal", sigma=2.0)'), m.__dict__)
    return m

# softplus-link zebra variant
SP_PRIOR = dict(intercept=5.0, approach=5.0, slope=5.0, sd_int=5.0, sd_slope=5.0)
def zebra_softplus_table(cap):
    from zebra_group_escape import data
    df = zebra_table(cap)
    v = np.asarray(inverse_softplus(np.exp(df["LogGroupKappa"].to_numpy(float))))
    df["AlignmentZ"] = (v - v.mean())/v.std(ddof=1)
    df.attrs["sp_mean"], df.attrs["sp_sd"] = float(v.mean()), float(v.std(ddof=1))
    return df

def zebra_softplus_model(df, wide=True):
    from zebra_group_escape import models as m
    from unwrap.link import BAMBI_LINKS
    resp, mu, kr, _ = m.MODELS["+ neighbor alignment"]
    pri = m.model_priors(mu, kr); k = pri["kappa"]; P = SP_PRIOR
    k["Intercept"] = bmb.Prior("Normal", mu=float(inverse_softplus(2.0)), sigma=P["intercept"] if wide else 1.0)
    if wide:
        for t in list(k):
            if t == "Intercept": continue
            if t.endswith("|Track"):
                k[t] = bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=P["sd_int"] if t=="1|Track" else P["sd_slope"]), noncentered=True)
            else:
                k[t] = bmb.Prior("Normal", mu=0, sigma=P["approach"] if t=="Approach" else P["slope"])
    return bmb.Model(bmb.Formula(f"{resp} ~ {mu}", f"kappa ~ {kr}"), df, family="vonmises", priors=pri,
                     link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
                     center_predictors=False, dropna=True, noncentered=False)

def zebra_raw_table():
    """AlignmentZ = standardized raw alignment R (no kappa conversion, no cap)."""
    df = zebra_table(1-1e-6)
    a = df["GroupAlignment"].to_numpy(float)
    df["AlignmentZ"] = (a - a.mean())/a.std(ddof=1)
    df.attrs["sp_mean"], df.attrs["sp_sd"] = float(a.mean()), float(a.std(ddof=1))
    return df
