import pickle,numpy as np
C,N=[pickle.load(open(f"out/an_locust_{k}.pkl","rb")) for k in ("cur","new")]
f=lambda r,n=2:f"{r['mean']:.{n}f} [{r['lo']:.{n}f}, {r['hi']:.{n}f}]"
e=lambda s:str(s).replace("|","\\|")
L=["# Locust order and density: wider concentration priors","","Same 23,740 steps, samplers and seed (123) as the current fits. Intervals are 90% HDIs. Nothing pinned or in the paper was changed.","","| Prior | Current | New |","|---|---|---|","| Concentration slopes, order and density | Normal(0, 0.6) | Normal(0, 2) |","| Concentration interaction | Normal(0, 0.4) | Normal(0, 2) |","| Between-locust SD of the concentration intercept | Normal(inverse_softplus(1), 0.3), positive | HalfNormal(2) |","","'final' is density x order with the published fit's sampler; the other rows use nutpie.","","## Sampling (limits: 0 divergences, R-hat 1.01, ESS 400)","","| Fit | | Divergences | Max R-hat (parameter) | Min bulk ESS | Min tail ESS | Passed |","|---|---|---|---|---|---|---|"]
for i in range(6):
    for t,R in (("current",C),("new",N)):
        g=R["gates"].iloc[i]; L.append(f"| {g.model} | {t} | {g.divergences} | {g.max_rhat:.4f} ({e(g.max_rhat_param)}) | {g.min_ess_bulk:.0f} | {g.min_ess_tail:.0f} | {'yes' if g.passed else 'NO'} |")
L+=["","The new 'final' fit fails on R-hat (kappa_Intercept). It was not rerun, and its estimates are left out below.","","## Estimates","","| Fit | Term | Current | New |","|---|---|---|---|"]
c=C["coefs"].set_index(["model","term"]);n=N["coefs"].set_index(["model","term"])
for k in c.index: L.append(f"| {k[0]} | {e(k[1])} | {f(c.loc[k],3)} | {'failed sampling checks' if k[0]=='final' else f(n.loc[k],3)} |")
L+=["","## Share of between-locust variance explained (1 - sigma^2 / sigma0^2, against intercept-only)","","| Fit | Current | New |","|---|---|---|"]
for i in range(4): L.append(f"| {C['var_share'].model[i]} | {f(C['var_share'].iloc[i])} | {f(N['var_share'].iloc[i])} |")
def D(R,a,b):
    d=R["elpd_i"][a]-R["elpd_i"][b]; return f"{d.sum():.1f} ± {np.sqrt(len(d))*d.std(ddof=1):.1f}"
I="Density × Order"
L+=["","## Leave-one-individual-out (LOIO)","","Differences in ELPD, nutpie fits throughout, current and new scored with the same code.","","| Comparison | Current | New |","|---|---|---|"]
for m in ("Order","Density + Order","Intercept-only","Density"): L.append(f"| {m} minus density x order | {D(C,m,I)} | {D(N,m,I)} |")
L.append(f"| Order minus intercept-only | {D(C,'Order','Intercept-only')} | {D(N,'Order','Intercept-only')} |")
L+=["","New minus current, same specification:",""]
for m in ("Intercept-only","Density","Order","Density + Order",I):
    d=N["elpd_i"][m]-C["elpd_i"][m]; L.append(f"- {m}: {d.sum():.1f} ± {np.sqrt(len(d))*d.std(ddof=1):.1f}")
L+=["","| Fit | Current: max Pareto k | Current: locusts with k > 0.7 | New: max Pareto k | New: locusts with k > 0.7 |","|---|---|---|---|---|"]
q=lambda R,m:(R["loio"].set_index("pretty_name").loc[m,"pareto_k_max"],", ".join(R["high_k"].animal_id[R["high_k"].model==m].astype(str)))
for m in ("Intercept-only","Density","Order","Density + Order",I):
    a,b=q(C,m),q(N,m); L.append(f"| {m} | {a[0]:.2f} | {a[1]} | {b[0]:.2f} | {b[1]} |")
L+=["","The LOIO estimates for locusts with k above 0.7 are unreliable, under both sets of priors."]

import pandas as pd
P=[("Order","Intercept-only"),("Order",I),("Density + Order","Order")]
def flagged(R,a,b):
    h=R["high_k"]; return sorted(set(h.animal_id[h.model.isin([a,b])].astype(str)),key=int)
def dd(R,a,b): 
    x,y=[R["elpd_i"][m].copy() for m in (a,b)]; x.index=x.index.astype(str); y.index=y.index.astype(str); return x-y
sm=lambda d:f"{d.sum():.1f} ± {np.sqrt(len(d))*d.std(ddof=1):.1f}"
L+=["","### Without the locusts whose estimates are unreliable","","Each comparison leaves out every locust with Pareto k above 0.7 in either of its two specifications (nutpie fits). Nothing was refitted: the full-data fits still include those locusts.","","| Comparison | Priors | All locusts | Left out | Without them | Locusts better / worse |","|---|---|---|---|---|---|"]
rows=[]
for a,b in P:
    for t,R in (("current",C),("wider",N)):
        d=dd(R,a,b); g=flagged(R,a,b); k=d.drop(g); assert len(k)==len(d)-len(g)
        L.append(f"| {a} minus {b.lower()} | {t} | {sm(d)} ({len(d)}) | {len(g)}: {', '.join(g)} | {sm(k)} ({len(k)}) | {(k>0).sum()} / {(k<0).sum()} |")
        h=R["high_k"].copy(); h["animal_id"]=h.animal_id.astype(str); h=h.set_index(["model","animal_id"]).pareto_k
        for z in g: rows.append(f"| {a} minus {b.lower()} | {t} | {z} | {d[z]:.1f} | "+" | ".join(f"{h[(m,z)]:.2f}" if (m,z) in h.index else "up to 0.7" for m in (a,b))+" |")
L+=["","Contribution of each locust left out:","","| Comparison | Priors | Locust | ELPD difference | Pareto k, first model | Pareto k, second model |","|---|---|---|---|---|---|"]+rows
open("locust_order_density_comparison.md","w").write("\n".join(L)+"\n")
