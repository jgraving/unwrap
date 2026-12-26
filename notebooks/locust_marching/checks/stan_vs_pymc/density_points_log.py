# points.json has the shared parameter values; adds PyMC densities for the log link with both priors
import sys,json,numpy as np,pandas as pd,types
sys.path.insert(0,"unwrap/notebooks"); sys.path.insert(0,"unwrap")
import subprocess
from locust_marching import models
import importlib.util, unwrap.bessel
def load(name):
    src=subprocess.check_output(["git","-C","unwrap","show",f"origin/locust-own-direction:notebooks/locust_marching/{name}.py"],text=True)
    m=types.ModuleType("locust_marching."+name); m.__file__="unwrap/notebooks/locust_marching/x.py"; m.__package__="locust_marching"; sys.modules[m.__name__]=m; import locust_marching; setattr(locust_marching,name,m); exec(compile(src,name,"exec"),m.__dict__); return m
full_model=load("own_direction"); L=load("own_direction_link")
df=pd.read_pickle("df.pkl"); t=full_model.individual_table(df); csv=pd.read_csv("locusts.csv",dtype={"id":str}).id.tolist()
r=np.random.default_rng(2); pts=[]
for prior,sd in L.PRIORS.items():
    m=L.build(t,sd); f=m.compile_logp(jacobian=False)
    for s in range(3):
        p=dict(mu=r.uniform(-3,3),kappa_intercept=r.normal(.7,.4),kappa_slope=r.normal(0,.8,3),sigma=abs(r.normal(0,.8)),z=r.normal(0,1,444),kmu_intercept=r.normal(.7,.4),kmu_slope=r.normal(0,.8,3))
        v={}
        for n in m.value_vars:
            k=n.name; v[k]=np.asarray(p["mu"] if k.startswith("mu") else np.log(p["sigma"]) if k.startswith("sigma") else p[k])
        zi=dict(zip(t.index.astype(str),p["z"])); q={k:np.asarray(x).tolist() for k,x in p.items()}; q["z"]=[zi[i] for i in csv]; q["lp"]=float(f(v)); q["prior"]=prior; pts.append(q)
json.dump(pts,open("points_log.json","w")); print([q["lp"] for q in pts],[v.name for v in m.value_vars])
