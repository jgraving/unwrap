import sys, json, numpy as np, pandas as pd
sys.path.insert(0,"unwrap/notebooks"); sys.path.insert(0,"unwrap")
import unwrap; print(unwrap.__file__)
from locust_marching import data, models, posthoc
from unwrap.datasets import load_locust_marching
df=posthoc.fit_table(data.rediscretize_locust_marching(load_locust_marching())); df.to_pickle("df.pkl")
m=models.direction_agreement_model(df,integrate=True); X=models.animal_predictors(df); ids=X.index.astype(str)
R=pd.read_csv("locusts.csv").set_index("id"); print("ids equal",sorted(ids)==sorted(R.index.astype(str))); R.index=R.index.astype(str); g=df.groupby("animal_id",observed=True)["y"]
print("max diff C,S,n",abs(g.apply(lambda y:np.cos(y).sum()).to_numpy()-R.C.loc[ids].to_numpy()).max(),abs(g.apply(lambda y:np.sin(y).sum()).to_numpy()-R.S.loc[ids].to_numpy()).max(),abs(g.size().to_numpy()-R.n.loc[ids].to_numpy()).max())
f=m.compile_logp(jacobian=False); r=np.random.default_rng(1); pts=[]; print([v.name for v in m.value_vars])
for s in range(6):
    p=dict(mu=r.uniform(-3,3) if s else 0.1,kappa_intercept=r.normal(.5,1),kappa_slope=r.normal(0,2,3),sigma=abs(r.normal(0,2)),z=r.normal(0,1,444),kmu_intercept=r.normal(.5,1),kmu_slope=r.normal(0,2,3))
    v={}
    for n in m.value_vars:
        k=n.name; v[k]=np.asarray(p["mu"] if k.startswith("mu") else np.log(p["sigma"]) if k.startswith("sigma") else p[k])
    zi=dict(zip(ids,p["z"])); q={k:np.asarray(x).tolist() for k,x in p.items()}; q["z"]=[zi[i] for i in pd.read_csv("locusts.csv").id.astype(str)]; q["lp"]=float(f(v)); pts.append(q)
json.dump(pts,open("points.json","w")); print([q["lp"] for q in pts])
