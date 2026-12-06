import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))
NB=_os.path.join(HERE,"..","..","notebooks")
import numpy as np, pandas as pd, json
from build import build, load
df = load()
m = build(df)
pmm = m.backend.model
d = m.data  # after dropna
print(len(d), d.y.isna().sum())
codes = d["animal_id"].cat.codes.to_numpy()
print("ncat", len(d["animal_id"].cat.categories), codes.max()+1)
td, to = d.t_density.to_numpy(), d.t_order.to_numpy()
X = np.column_stack([td, to, td*to]); Xc = X - X.mean(0)
y = d.y.to_numpy()
np.savez(_os.path.join(HERE,"data.npz"), y=y, Xc=Xc, g=codes.astype(np.int64))
# check condition constant within animal
g = pd.DataFrame({"g":codes,"td":td,"to":to})
print("max within-animal sd:", g.groupby("g")[["td","to"]].std().max().max())
# validation points
f = pmm.compile_logp(); df_ = pmm.compile_dlogp()
from pymc.blocking import DictToArrayBijection
ip = pmm.initial_point()
rng = np.random.default_rng(0)
pts=[]
for k in range(5):
    pt = {n: v + rng.normal(0, 0.3, size=np.shape(v)) for n,v in ip.items()}
    x = DictToArrayBijection.map(pt).data
    pts.append(dict(x=x.tolist(), logp=float(f(pt)), grad=df_(pt).tolist()))
json.dump(pts, open(_os.path.join(HERE,"valid_points.json"),"w"))
print([v.name for v in pmm.value_vars])
print(pts[0]["logp"])
