import numpy as np, json
from scipy.special import i0e
D=np.load("data.npz"); y,Xc,g=D["y"],D["Xc"],D["g"]
L2P=np.log(2*np.pi)
def norm(x,m,s): return -0.5*((x-m)/s)**2-np.log(s)-0.5*L2P
def logp(x):
    b0=np.arctan2(np.sin(x[0]),np.cos(x[0])); b=x[1:4]; a0=x[4]; a=x[5:8]; u=x[8]; off=x[9:]
    sig=np.logaddexp(0,u)
    lp = 3*np.cos(b0) - L2P - np.log(i0e(3.0)) - 3
    lp += norm(b[0],0,np.pi/2)+norm(b[1],0,np.pi/2)+norm(b[2],0,np.pi/4)
    lp += norm(a0,np.log(np.expm1(2.0)),0.5)+norm(a[0],0,.6)+norm(a[1],0,.6)+norm(a[2],0,.4)
    lp += norm(sig, np.log(np.expm1(1.0)), 0.3) - np.logaddexp(0,-u)
    lp += norm(off,0,1).sum()
    mu = b0 + Xc@b
    k = np.logaddexp(0, a0 + Xc@a + sig*off[g])
    lp += np.sum(k*np.cos(y-mu) - L2P - np.log(i0e(k)) - k)
    return lp
for p in json.load(open("valid_points.json")):
    print(logp(np.array(p["x"])), p["logp"])
