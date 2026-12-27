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
import pymc as pm, pytensor.tensor as pt
def build(t):
    T=L.TERMS; X=(t[T]-full_model.centre(t,T)).to_numpy(); n,C,S=(t[c].to_numpy(float) for c in("n","C","S")); I0=lambda x: pt.log(pt.ive(0,x))+x
    with pm.Model(coords={"locust":t.index.astype(str),"term":T}) as m:
        lin=lambda a,c,s,b: pm.Normal(a+"_intercept",c,s)+pt.dot(X,pm.Normal(a+"_slope",0,b,dims="term"))
        e=lin("kappa",np.log(2),.5,1.); sg=pm.HalfNormal("sigma",1.); k=pt.exp(e+sg*pm.Normal("z",0,1,dims="locust"))
        q=pt.softplus(lin("kmu",np.log(np.expm1(2)),1.,2.)); mu=pm.VonMises("mu",0,3)
        pm.Potential("h",I0(pt.sqrt((k*C+q*pt.cos(mu))**2+(k*S+q*pt.sin(mu))**2+1e-12))-I0(q)-n*(I0(k)+np.log(2*np.pi)))
    return m
r=np.random.default_rng(3); pts=[]
for prior in ("medium",):
    m=build(t); f=m.compile_logp(jacobian=False)
    for s in range(6):
        p=dict(mu=r.uniform(-3,3),kappa_intercept=r.normal(.7,.4),kappa_slope=r.normal(0,.8,3),sigma=abs(r.normal(0,.8)),z=r.normal(0,1,444),kmu_intercept=r.normal(.7,.4),kmu_slope=r.normal(0,.8,3))
        v={}
        for n in m.value_vars:
            k=n.name; v[k]=np.asarray(p["mu"] if k.startswith("mu") else np.log(p["sigma"]) if k.startswith("sigma") else p[k])
        zi=dict(zip(t.index.astype(str),p["z"])); q={k:np.asarray(x).tolist() for k,x in p.items()}; q["z"]=[zi[i] for i in csv]; q["lp"]=float(f(v)); q["prior"]=prior; pts.append(q)
json.dump(pts,open("points_mixed.json","w")); print([q["lp"] for q in pts],[v.name for v in m.value_vars])

# LOIO code: the Python marginal likelihood at the same draws, links exp and softplus
P=pts; T=L.TERMS; X=(t[T]-full_model.centre(t,T)).to_numpy()
g=lambda n: np.array([p[n] for p in P])
eta=g("kappa_intercept")[:,None]+g("kappa_slope")@X.T; q=np.logaddexp(0,g("kmu_intercept")[:,None]+g("kmu_slope")@X.T)
ll=L.marginal_log_lik(t,np.repeat(g("mu")[:,None],len(t),1),eta,np.maximum(g("sigma"),.3),q,"log")
pd.DataFrame(ll.T,index=t.index.astype(str)).to_csv("ll_mixed_py.csv")
