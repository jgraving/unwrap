import pandas as pd,numpy as np
N=["Density_x_Order","Density_Order","Order","Density","Intercept_only"]; R={};P={}
w=0
for n in N:
    r=pd.read_csv(f"cmp/{n}_loio.csv",dtype={"id":str}).set_index("id"); p=pd.read_csv(f"cmp/{n}_py_loio.csv",dtype={0:str}); p=p.set_index(p.columns[0]); assert set(r.index)==set(p.index); p=p.loc[r.index]
    R[n],P[n]=r.elpd,p.elpd_i; dd=abs(np.angle(np.exp(1j*(r.direction-p.direction)))) if "direction" in p else pd.Series([np.nan])
    a=pd.read_csv(f"cmp/{n}_est.csv",index_col=0); b=pd.read_csv(f"cmp/{n}_py_est.csv",index_col=0); c=a.join(b,rsuffix="_py",how="inner"); z=((c["mean"]-c["mean_py"])/c.sd_py).abs()
    print(f"{n:16s} elpd R {r.elpd.sum():.2f} py {p.elpd_i.sum():.2f} max|locust diff| {abs(r.elpd-p.elpd_i).max():.3f} max k {r.pareto_k.max():.2f}/{p.pareto_k.max():.2f} dir max {np.degrees(dd.max()):.2f} deg; {len(c)}/{len(a)} params, max mean diff {z.max():.3f} SD ({z.idxmax()}), HDI edge max {max(abs(c.lo-c.lo_py).div(c.sd_py).max(),abs(c.hi-c.hi_py).div(c.sd_py).max()):.2f} SD; missing {set(a.index)-set(c.index)} {set(b.index)-set(c.index)}")
for S,l in((R,"R"),(P,"py")):
    for n in N[1:]:
        d=S[n]-S[N[0]]; print(l,n,round(d.sum(),1),"±",round((len(d)*d.var(ddof=1))**.5,1))
