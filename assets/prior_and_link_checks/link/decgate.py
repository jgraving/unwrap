import lk, numpy as np, arviz as az
from locust_decision import fit
for n,i in (("sp",fit.load_pinned("bimodal")),("log",az.from_netcdf(lk.OUT+"dec.nc"))):
    P=i.posterior; m=P.mu.values; z=np.exp(1j*m).mean((0,1)); r=np.angle(np.exp(1j*(m-np.angle(z)))); 
    import xarray as xr
    d=xr.Dataset({"mu":(("chain","draw","a","c"),r)}); t=az.ess(d,method="tail").mu.values; b=az.ess(d,method="bulk").mu.values; h=az.rhat(d).mu.values
    w=np.argwhere(t<700); print(n,"mu tail<700:",[(tuple(map(int,q)),round(float(t[tuple(q)])),round(float(b[tuple(q)])),round(float(h[tuple(q)]),4),"R",round(float(abs(z[tuple(q)])),2),"w",round(float(P.weights.values[...,q[0],q[1]].mean()),3)) for q in w])
    print(n,"chains sd mu[42,0]",r[:,:,42,0].std(1).round(2), "wrap frac |r|>3:",(abs(r[:,:,42,0])>3).mean())
