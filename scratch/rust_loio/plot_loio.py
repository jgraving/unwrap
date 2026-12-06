import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))
NB=_os.path.join(HERE,"..","..","notebooks")
import sys, json, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, NB)
import locust_density_plots as plots
plots.set_style()
plt.rcParams["font.family"]="Arial"; plt.rcParams["pdf.fonttype"]=42
SPECS=[("Intercept-only","000",[]),("Density","100",["t_density"]),("Order","010",["t_order"]),
       ("Density + Order","110",["t_density","t_order"]),("Density × Order","111",["t_density","t_order","t_density:t_order"])]
L={}; rows=[]
for name,mask,terms in SPECS:
    f=f"gated_{mask}.json"
    if not os.path.exists(f): continue
    L[name]=np.array([r["elpd"] for r in json.load(open(f))])
for name,mask,terms in SPECS:
    if name in L: rows.append(dict(pretty_name=name, terms=terms, elpd=L[name].sum(), se_elpd=np.sqrt(len(L[name])*L[name].var(ddof=1))))
df=pd.DataFrame(rows); best=df.loc[df.elpd.idxmax(),"pretty_name"]
d=[L[n]-L[best] for n in df.pretty_name]
df["delta_elpd"]=[x.sum() for x in d]; df["se_delta_elpd"]=[np.sqrt(len(x)*x.var(ddof=1)) if np.any(x) else 0.0 for x in d]
df["has_order"]=df.terms.apply(lambda t:any("t_order" in s for s in t)); df["best_model"]=best
df=df.sort_values("delta_elpd",ascending=False).reset_index(drop=True)
print(df[["pretty_name","elpd","se_elpd","delta_elpd","se_delta_elpd"]].to_string(index=False))
df.drop(columns="terms").to_csv("loio_model_selection.csv",index=False)
out=sys.argv[1]
plots.FIG_DIR=out
plt.show=lambda *a,**k:None
fig_path="order_density_model_selection_loio.pdf"
plots.plot_model_selection(df, save=False)
fig=plt.gcf()
for lg in list(fig.legends): lg.remove()
fig.axes[0].legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False)  # keep the legend off the top tick label
for ext in ["pdf","png"]:
    fig.savefig(f"{out}/order_density_model_selection_loio.{ext}", dpi=300, bbox_inches="tight")
