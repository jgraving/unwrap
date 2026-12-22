import sys, glob, lk, numpy as np, pandas as pd, arviz as az
from scipy.stats import vonmises; from scipy.special import expit
KEY=sys.argv[1]; log=not KEY.endswith("_sp")
i=az.from_netcdf(lk.OUT+KEY+".nc" if log else glob.glob("bat_softplus/*.nc")[0]).posterior
f=lambda v:(lambda a:a.reshape((-1,)+a.shape[2:]))(i[v].values); inv=np.exp if log else (lambda x:np.logaddexp(0,x))
c=lambda v,t:0. if t==0 else f(v)[:,t-1]
L=["control","eye cover","+magnet","+anosmia"]; R=[]; Q={}
def add(q,x):
    lo,hi=az.hdi(x,prob=.9); R.append((q,x.mean(),lo,hi))
for t in range(4):
    mu=f("mu0")+c("mu_treat",t); k=inv(f("eta_kappa0")+c("kappa_treat",t)); w=expit(f("logit_p0")+c("beta_treat",t))
    P=lambda d:vonmises.cdf(np.radians(d)-mu,k)-vonmises.cdf(-np.radians(d)-mu,k)
    Q[t]={"kappa":k,"omega":w,"within 30":P(30),"within 90":P(90)}
    for q,x in Q[t].items(): add(f"{q}, {L[t]}",x)
for q in Q[0]:
    for t in (1,2,3): add(f"{q}, {L[t]} minus control",Q[t][q]-Q[0][q])
for t in (1,2,3): add(f"direction shift (deg), {L[t]}",np.degrees(f("mu_treat")[:,t-1]))
d=pd.DataFrame(R,columns=["q","mean","lo","hi"]); print(KEY); print(d.round(3).to_string()); d.to_pickle(lk.OUT+f"eff_{KEY}.pkl")
