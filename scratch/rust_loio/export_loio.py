import json, os, sys, numpy as np, pandas as pd
from build import build, load
out=sys.argv[1]; os.makedirs(out, exist_ok=True)
df=load(); d=build(df).data
cats=d["animal_id"].cat.categories
first=d.groupby("animal_id",observed=True).first()
n=d.groupby("animal_id",observed=True).size()
NAMES={"000":"intercept_only","100":"density","010":"order","110":"density_plus_order","111":"density_x_order"}
for mask,nm in NAMES.items():
    f=f"gated_{mask}.json"
    if not os.path.exists(f): continue
    r=pd.DataFrame(json.load(open(f)))
    r["animal_id"]=[cats[i] for i in r.animal]
    r["fname"]=[first.loc[cats[i],"fname"] for i in r.animal]
    r["density"]=[first.loc[cats[i],"density"] for i in r.animal]
    r["order"]=[first.loc[cats[i],"order"] for i in r.animal]
    r["n_headings"]=[int(n.loc[cats[i]]) for i in r.animal]
    r=r.rename(columns={"elpd":"elpd_loio","seconds":"fit_seconds","div":"divergences","min_bulk":"min_ess_bulk","min_tail":"min_ess_tail"})
    r[["animal","animal_id","fname","density","order","n_headings","elpd_loio","fit_seconds","divergences","max_rhat","min_ess_bulk","min_ess_tail","attempt","ok"]].to_csv(f"{out}/loio_{nm}.csv", index=False)
    print(nm, len(r), r.elpd_loio.sum())
