import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))
NB=_os.path.join(HERE,"..","..","notebooks")
import sys, numpy as np, pandas as pd, bambi as bmb, pymc as pm
sys.path.insert(0, NB)
from unwrap.link import inverse_softplus
from unwrap.link.bambi import circular_modulo, softplus
from pymc.distributions.transforms import LogExpM1 as Softplus

def build(df):
    formula = bmb.Formula("y ~ t_density * t_order",
                          "kappa ~ t_density * t_order + (1 | animal_id)")
    priors = {
        "Intercept": bmb.Prior("VonMises", mu=0.0, kappa=3.0),
        "t_density": bmb.Prior("Normal", mu=0.0, sigma=0.5*np.pi),
        "t_order":   bmb.Prior("Normal", mu=0.0, sigma=0.5*np.pi),
        "t_density:t_order": bmb.Prior("Normal", mu=0.0, sigma=0.25*np.pi),
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=0.5),
            "t_density": bmb.Prior("Normal", mu=0.0, sigma=0.6),
            "t_order":   bmb.Prior("Normal", mu=0.0, sigma=0.6),
            "t_density:t_order": bmb.Prior("Normal", mu=0.0, sigma=0.4),
            "1|animal_id": bmb.Prior("Normal", mu=0.0,
                sigma=bmb.Prior("Normal", mu=inverse_softplus(1.0), sigma=0.3, transform=Softplus())),
        },
    }
    m = bmb.Model(formula=formula, data=df, family="vonmises", priors=priors,
                  link={"mu": circular_modulo, "kappa": softplus},
                  center_predictors=True, categorical="animal_id", dropna=True)
    m.build()
    return m

def load():
    return pd.read_pickle(_os.path.join(HERE,"fit_table.pkl"))

if __name__ == "__main__":
    df = load()
    m = build(df)
    pmm = m.backend.model
    print(m)
    print(pmm.free_RVs, pmm.value_vars)
    print(pmm.initial_point())
    print({k: v.shape for k, v in pmm.initial_point().items()})
    print("obs", pmm.observed_RVs, [np.asarray(pmm.rvs_to_values[r].data if hasattr(pmm.rvs_to_values[r],'data') else 0).shape for r in pmm.observed_RVs])
    print(pmm.point_logps())
    import pytensor; 
    for d in pmm.deterministics: print(d)
    pytensor.dprint(pmm.logp(), depth=8)
