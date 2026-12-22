import sys
from beetle_light_pollution import data as bd, fit as bf, models as bm
from locust_decision import fit as lf
df=bd.load_beetle_model_table(); i=bf.load_pinned(bf.TREATMENT,meta=bf.treatment_meta(),data=df[bf.TREATMENT_COLUMNS])
import numpy as np
def s(i,sel):
    for v in i.posterior.data_vars:
        x=i.posterior[v]
        if sel(v,x): a=x.values.reshape(x.shape[0]*x.shape[1],-1); print(v,x.shape[2:],a.mean(0).round(3),np.percentile(a,[5,95],axis=0).round(3).tolist())
print(i.sample_stats.attrs.get("inference_library"),list(i.sample_stats)[:4]); s(i,lambda v,x:x.ndim==2)
i=lf.load_pinned("bimodal"); print(lf.SAMPLER,lf.SEED,list(i.sample_stats)[:5]); s(i,lambda v,x: "pop" in v or "sigma" in v or v=="mu_kappa")
d=lf.load_steps(); print(len(d),d.animal_id.nunique())
