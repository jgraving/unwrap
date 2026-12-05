import subprocess, json, time, numpy as np, arviz as az
from scipy.special import logsumexp
from loio_lib import read_rust, marg_loglik, G
B="locust_rs/target/release/locust_rs"
res=[]; t0=time.time()
for i in range(G):
    out=subprocess.run([B,"sample","data.bin","suff",str(i),"1000","1000","4",str(1000+i),"0.9","/tmp/fold.bin"],capture_output=True,text=True,check=True).stdout
    r=json.loads(out); A=read_rust("/tmp/fold.bin",453)
    ll=marg_loglik(A.reshape(-1,453), i)
    elpd=float(logsumexp(ll)-np.log(len(ll)))
    rh=max(float(az.rhat(A[:,:,j])) for j in range(9))
    res.append(dict(animal=i, elpd=elpd, seconds=r["seconds"], div=sum(r["divergences"]), max_rhat_fixed=rh))
    if i%20==0: print(i, round(time.time()-t0,1), res[-1], flush=True)
json.dump(res, open("loio_results.json","w"))
print("DONE", time.time()-t0)
