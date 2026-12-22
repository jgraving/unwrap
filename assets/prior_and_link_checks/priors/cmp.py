import pickle,os,numpy as np
O="WORK/priors/out/"
p=pickle.load(open(O+"an_pin.pkl","rb"))
for k in ("uncapped","c999","sp99","sp999","spraw","lograw"):
    if not os.path.exists(O+f"an_{k}.pkl"): continue
    r=pickle.load(open(O+f"an_{k}.pkl","rb"))
    if "elpd_i" not in r: continue
    d=r["elpd_i"]-p["elpd_i"]; print(k,f"minus pin {d.sum():.1f} +/- {np.sqrt(len(d))*d.std(ddof=1):.1f}; better {(d>0).sum()}, worse {(d<0).sum()} of {len(d)}; max k {r['k'].max():.2f} n>.7 {(r['k']>.7).sum()}; largest", d.sort_values().iloc[[0,1,2,-3,-2,-1]].round(1).to_dict())
