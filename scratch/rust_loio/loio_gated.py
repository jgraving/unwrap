"""Exact leave-one-animal-out with a per-fold convergence gate.
Settings: nuts-rs low-rank mass matrix, 4 chains x (1000 tune + 1000 draws), target_accept 0.9.
Gate (all 453 parameters): R-hat <= 1.01, bulk ESS >= 400, tail ESS >= 400, 0 divergences.
A failing fold is refit exactly once with a new seed and 2000 draws; if it still fails it is recorded as failed."""
import subprocess, json, time, os, sys, numpy as np
from scipy.special import logsumexp
from loio_lib import read_rust, marg_loglik, G
from gate import gate
B="locust_rs/target/release/locust_rs"
SPECS=[("Density × Order","111"),("Density + Order","110"),("Order","010"),("Density","100"),("Intercept-only","000")]
def fit(i, mask, seed, draws):
    env=dict(os.environ, LOCUST_MASK=mask, LOCUST_LOWRANK="1")
    r=json.loads(subprocess.run([B,"sample","data.bin","suff",str(i),"1000",str(draws),"4",str(seed),"0.9","/tmp/fg.bin"],capture_output=True,text=True,check=True,env=env).stdout)
    g=gate("/tmp/fg.bin"); g["div"]=sum(r["divergences"]); g["seconds"]=r["seconds"]; g["ok"]=g["ok"] and g["div"]==0
    return g
for name,mask in SPECS:
    fn=f"gated_{mask}.json"
    res=json.load(open(fn)) if os.path.exists(fn) else []
    mvec=np.array([int(c) for c in mask],float); t0=time.time()
    for i in range(len(res), G):
        g=fit(i,mask,1000+i,1000); attempt=1
        if not g["ok"]:
            g=fit(i,mask,50000+i,2000); attempt=2
        A=read_rust("/tmp/fg.bin",453).reshape(-1,453); A[:,1:4]*=mvec; A[:,5:8]*=mvec
        ll=marg_loglik(A,i)
        res.append(dict(animal=i, elpd=float(logsumexp(ll)-np.log(len(ll))), attempt=attempt, **{k:(float(v) if not isinstance(v,bool) else v) for k,v in g.items()}))
        json.dump(res, open(fn,"w"))
        if i%25==0: print(name, i, round(time.time()-t0), res[-1], flush=True)
    print(name, "DONE", round(time.time()-t0), "failed:", sum(not r["ok"] for r in res), "elpd", sum(r["elpd"] for r in res), flush=True)
print("ALLDONE")
