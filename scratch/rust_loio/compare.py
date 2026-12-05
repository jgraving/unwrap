import json, os, numpy as np, arviz as az
from loio_lib import read_rust
runs = {}
for m in ["suff","obsg","obs"]:
    r=json.load(open(f"run_rust_{m}.json")); runs[f"rust_{m}"]=(read_rust(f"draws_rust_{m}.bin",453), r["seconds"], 0.0, r["grad_evals"], sum(r["divergences"]))
for b,w in [("nutpie","suff"),("nutpie","bambi"),("pymc","bambi")]:
    f=f"run_{b}_{w}.json"
    if os.path.exists(f):
        r=json.load(open(f)); runs[f"{b}_{w}"]=(np.load(f"draws_{b}_{w}.npy"), r["sample_s"], r["compile_s"], r["grad_evals"], r["divergences"])
ref = runs["nutpie_bambi"][0].reshape(-1,453)
rm, rs = ref.mean(0), ref.std(0)
rows=[]
for k,(A,t,c,ge,dv) in runs.items():
    ess = np.array([az.ess(A[:,:,j]) for j in range(453)], dtype=float)
    ess = np.array([float(np.asarray(e)) if not hasattr(e,'item') else float(e) for e in ess])
    rhat = np.array([float(az.rhat(A[:,:,j])) for j in range(453)])
    F=A.reshape(-1,453)
    dz = np.abs(F.mean(0)-rm)/rs; sdr = F.std(0)/rs
    rows.append(dict(run=k, sample_s=round(t,2), compile_s=round(c,1), grad_evals=ge, us_per_grad=round(t*4/ge*1e6,1), div=dv,
        min_ess=round(ess.min()), med_ess=round(np.median(ess)), min_ess_per_s=round(ess.min()/t,1), max_rhat=round(rhat.max(),4),
        max_abs_dmean_over_sd=round(dz.max(),3), sd_ratio_range=(round(sdr.min(),3), round(sdr.max(),3)),
        fixed_means=np.round(F.mean(0)[:9],3).tolist()))
for r in rows: print(json.dumps(r))
json.dump(rows, open("compare.json","w"), indent=1)
