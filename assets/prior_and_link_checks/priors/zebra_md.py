import pickle,numpy as np
O="out/an_"; K=[("pin","Current: log link, log κ, cap 0.99"),("c999","Log link, log κ, cap 0.999"),("uncapped","Log link, log κ, no cap"),("lograw","Log link, plain alignment"),("sp99","Softplus, inv-softplus κ, cap 0.99"),("sp999","Softplus, inv-softplus κ, cap 0.999"),("spraw","Softplus, plain alignment")]
R={k:pickle.load(open(O+k+".pkl","rb")) for k,_ in K}; P=R["pin"]
f=lambda m,l,h,n=2:f"{m:.{n}f} [{l:.{n}f}, {h:.{n}f}]"
L=["# Zebra comparison fits","","All seven are '+ neighbor alignment' on the same 5,862 steps, seed 42, 4 x 2,000 draws, tune 2,000, target_accept 0.95. Intervals are 90% HDIs. Nothing pinned or in the paper was changed.","","Softplus priors on the concentration: intercept Normal(inverse_softplus(2), 5), all slopes, interactions and the approach Normal(0, 5), all between-zebra SDs HalfNormal(5). The log-link priors (SD 1 to 2) carried over unchanged would keep 95% of prior κ below about 10. So the softplus fits differ from the current one in link and priors. Direction priors are the same everywhere.","","## Sampling and leave-one-individual-out (LOIO)","","| Fit | Divergences | Max R-hat (parameter) | Min bulk ESS | Min tail ESS | LOIO ELPD | vs current (SE by zebra) | Zebras better / worse | Max Pareto k | k > 0.7 |","|---|---|---|---|---|---|---|---|---|---|"]
e=P["elpd_i"]
for k,n in K:
    r=R[k];g=r["gate"];d=r["elpd_i"]-e
    L.append(f"| {n} | {g['divergences']} | {g['max_r_hat']:.4f} ({str(g['worst_rhat']).replace('|',chr(92)+'|')}) | {g['min_ess_bulk']:.0f} | {g['min_ess_tail']:.0f} | {r['elpd_i'].sum():.1f} | "+("0" if k=="pin" else f"{d.sum():.1f} ± {np.sqrt(len(d))*d.std(ddof=1):.1f}")+f" | {'-' if k=='pin' else f'{(d>0).sum()} / {(d<0).sum()}'} | {r['k'].max():.2f} | {', '.join(r['k'].index[r['k']>.7]) or 'none'} |")
lad=pickle.load(open(O+"ladder.pkl","rb"))["+ others' motion"][0]
L+=["","Gain over the pinned \"+ others' motion\" fit (no alignment predictor, log link):",""]
for k,n in K:
    d=R[k]["elpd_i"]-lad; L.append(f"- {n}: {d.sum():.1f} ± {np.sqrt(len(d))*d.std(ddof=1):.1f}, {(d>0).sum()} of {len(d)} zebras")
L+=["","For the two softplus κ fits and the plain softplus fit this mixes the link with the predictor, because no softplus fit without alignment was run.","","## Approach decomposition (density at the neighbor direction, per radian)","","| Fit | Before | After | Total | Direct | Speed | Neighbor distance | Neighbor alignment |","|---|---|---|---|---|---|---|---|"]
for k,n in K:
    c=R[k]["dec"].set_index("factor"); q=lambda x:f(*c.loc[x,["mean","lo","hi"]])
    L.append(f"| {n} | {R[k]['R']['pre'][0]:.2f} | {R[k]['R']['post'][0]:.2f} | "+" | ".join(q(x) for x in ("Total","Direct","Speed","Neighbor distance","Neighbor alignment"))+" |")
L+=["","## Population slopes and between-zebra SDs on the concentration","","Slopes are per SD of each predictor, on the link's own scale, so compare log with log and softplus with softplus only. 'Per unit' divides by the SD of the unstandardized alignment predictor of that fit.",""]
T=list(P["coef"].term); L+=["| Term | "+" | ".join(n for _,n in K)+" |","|"+"---|"*(len(K)+1),"| SD of the alignment predictor | "+" | ".join(f"{R[k]['sd_align']:.4f}" for k,_ in K)+" |"]
for t in T: L.append(f"| {t.replace('|',chr(92)+'|')} | "+" | ".join(f(*R[k]["coef"].set_index("term").loc[t],3) for k,_ in K)+" |")
L+=["","## Observed and predicted mean resultant length of the heading relative to the neighbors","","Pooled steps in each bin of raw alignment; 400 posterior predictive draws (mean and 90% HDI).","","| Approach | Alignment | Steps | Observed | "+" | ".join(n for _,n in K)+" |","|"+"---|"*(len(K)+4)]
for i in range(len(P["bins"])):
    b=P["bins"].iloc[i]; L.append(f"| {'after' if b.approach else 'before'} | {b.a_lo:g}-{b.a_hi:g} | {int(b.n)} | {b.obs:.3f} | "+" | ".join(f(*R[k]["bins"].iloc[i][["pred","lo","hi"]],3) for k,_ in K)+" |")
open("zebra_comparison.md","w").write("\n".join(L)+"\n")
