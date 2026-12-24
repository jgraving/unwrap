import sys,numpy as np,pandas as pd,arviz as az,json
def hdi(x,p=.9):
    x=np.sort(x);k=int(np.floor(p*len(x)));w=x[k:]-x[:-k];i=w.argmin();return x[i],x[i+k]
D="unwrap-fits/fit_cache/"
NAMES={"every2":"t_densityxt_order_integrated_every2","every2_other":"t_densityxt_order_integrated_every2_other"}
NAMES.update({f"{t}_every3":f"{t}_integrated_every3" for t in ("t_densityxt_order","t_densitypt_order","t_order","t_density","intercept")})
for r,f in NAMES.items():
    g=[D+"hac_locust_density_own_direction_"+f+".nc"]
    P=az.from_netcdf(g[0]).posterior; M=json.load(open(g[0][:-3]+".meta.json")); a=pd.read_csv(f"cmp_log/thin_{r}_est.csv",index_col=0); rows={}
    for v in P.data_vars:
        x=P[v].values.reshape(P.sizes["chain"]*P.sizes["draw"],-1)
        if x.shape[1]>10: continue
        for j in range(x.shape[1]):
            y=x[:,j]; rows[v if P[v].ndim==2 else f"{v}[{j+1}]"]=[np.angle(np.exp(1j*y).mean()) if v=="mu" else y.mean(),*hdi(y),y.std()]
    b=pd.DataFrame(rows,index=["mean","lo","hi","sd"]).T; c=a.join(b,rsuffix="_py",how="inner"); z=((c["mean"]-c["mean_py"])/c["sd_py"]).abs()
    print(r,g[0].split("/")[-1],f"{len(c)}/{len(a)} params, max mean diff {z.max():.3f} SD ({z.idxmax()}), HDI edge max {max(((c.lo-c.lo_py)/c.sd_py).abs().max(),((c.hi-c.hi_py)/c.sd_py).abs().max()):.2f} SD")
