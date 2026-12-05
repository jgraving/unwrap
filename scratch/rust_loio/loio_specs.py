import subprocess, json, time, os, numpy as np, arviz as az
from scipy.special import logsumexp
import loio_lib
from loio_lib import read_rust, marg_loglik, G
B="locust_rs/target/release/locust_rs"
SPECS={"Intercept-only":"000","Density":"100","Order":"010","Density + Order":"110"}
for name,mask in SPECS.items():
    mvec=np.array([int(c) for c in mask],float)
    res=[]; t0=time.time(); env=dict(os.environ, LOCUST_MASK=mask)
    for i in range(G):
        out=subprocess.run([B,"sample","data.bin","suff",str(i),"1000","1000","4",str(1000+i),"0.9","/tmp/fold2.bin"],capture_output=True,text=True,check=True,env=env).stdout
        r=json.loads(out); A=read_rust("/tmp/fold2.bin",453).reshape(-1,453)
        A[:,1:4]*=mvec; A[:,5:8]*=mvec   # excluded terms contribute nothing to prediction
        ll=marg_loglik(A,i)
        Ar=A.reshape(4,-1,453)
        rh=max(float(az.rhat(Ar[:,:,j])) for j in [0,4,8]+[1+k for k in range(3) if mvec[k]]+[5+k for k in range(3) if mvec[k]])
        res.append(dict(animal=i, elpd=float(logsumexp(ll)-np.log(len(ll))), seconds=r["seconds"], div=sum(r["divergences"]), max_rhat_fixed=rh))
    json.dump(res, open(f"loio_results_{mask}.json","w"))
    print(name, "done", time.time()-t0, sum(x["elpd"] for x in res), flush=True)
print("ALLDONE")
