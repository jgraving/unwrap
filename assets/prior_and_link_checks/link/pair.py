import pickle,sys,numpy as np
L=lambda k: pickle.load(open(f"WORK/link-check/out/s_{k}.pkl","rb"))
for q in sys.argv[1:]:
    a,b=[L(k) for k in q.split(":")]; d=a["elpd"]-b["elpd"]; bad=sorted(set(a["k"].index[a["k"]>.7])|set(b["k"].index[b["k"]>.7])); e=d.drop(bad)
    print(q,f"{d.sum():.1f} +/- {np.sqrt(len(d))*d.std(ddof=1):.1f}, better {(d>0).sum()}/{len(d)}; without k>.7 {bad}: {e.sum():.1f} +/- {np.sqrt(len(e))*e.std(ddof=1):.1f}; extremes",d.sort_values().iloc[[0,1,-2,-1]].round(1).to_dict())
