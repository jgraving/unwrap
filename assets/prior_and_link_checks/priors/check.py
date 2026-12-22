import numpy as np, unwrap, pandas as pd
print(unwrap.__file__)
from zebra_group_escape import data, fit, models
print(data.__file__, data.ALIGN_CLIP, data.NEIGHBOR_K)
t={}
for c in (0.99,0.999,1-1e-6):
    data.ALIGN_CLIP=(1e-3,c); t[c]=data.build_zebra_step_table()
    a=t[c]["GroupAlignment"].to_numpy(float)
    print(c,len(a),"touched hi",(a>c).sum(),"lo",(a<1e-3).sum(),"max",a.max(),"sd",t[c].LogGroupKappa.std(),"mean",t[c].LogGroupKappa.mean(), "maxZ",t[c].AlignmentZ.max(),"minZ",t[c].AlignmentZ.min())
b=t[0.99]
for c in (0.999,1-1e-6):
    print(c,"differing cols",[k for k in b if not b[k].equals(t[c][k])])
from unwrap.fit_cache import data_fingerprint
print(data_fingerprint(b), fit.ZEBRA_STEP_TABLE_SHA256)
data.ALIGN_CLIP=(1e-3,.99)
i=fit.load_pinned(fit.fit_name("+ neighbor alignment"),meta=fit.fit_meta("+ neighbor alignment",b),data=b)
print(i.posterior.attrs); print(i.sample_stats.attrs, i.sample_stats)
from locust_marching import fit as lf
df=lf.load_steps(); print(len(df))
for n,m in ((lf.FINAL,lf.final_meta()),(lf.candidate_name("t_density * t_order"),lf.candidate_meta("t_density * t_order"))):
    i=lf.load_pinned(n,meta=m,data=df[lf.FIT_COLUMNS]); print(n,i.posterior.attrs,list(i.sample_stats)); print(list(i.posterior))
