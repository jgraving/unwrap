import sys; sys.path.insert(0,"scripts")
from common import *
d=zebra_softplus_table(.99); print("inv-softplus group kappa mean/sd",d.attrs, "Z range",d.AlignmentZ.min(),d.AlignmentZ.max())
r=np.random.default_rng(0); n=20000; i=r.integers(0,len(d),n)
Z=d[["SpeedZ","NeighborSpeedZ","DistanceZ","AlignmentZ"]].to_numpy()[i]; A=d.Approach.to_numpy(float)[i]
sp=lambda x: np.logaddexp(0,x)
l=zebra_table(.99)[["SpeedZ","NeighborSpeedZ","DistanceZ","AlignmentZ"]].to_numpy()[i]
def eta(mu,si,sa,ss,s1,s2,Z):
    e=r.normal(mu,si,n)+A*r.normal(0,sa,n)
    e+=(Z*(r.normal(0,ss,(n,4))+A[:,None]*r.normal(0,ss,(n,4)))).sum(1)
    e+=r.normal(size=n)*np.abs(r.normal(0,s1,n))+A*r.normal(size=n)*np.abs(r.normal(0,s2,n))
    e+=(Z*r.normal(size=(n,4))*np.abs(r.normal(0,s2,(n,4)))).sum(1); return e
q=[2.5,25,50,75,97.5]
b=float(inverse_softplus(2.0))
print("current log       ",np.percentile(np.exp(eta(np.log(2),1,2,1,2,1,l)),q).round(3))
print("softplus, same num",np.percentile(sp(eta(b,1,2,1,2,1,Z)),q).round(3))
print("softplus, wide 5  ",np.percentile(sp(eta(b,5,5,5,5,5,Z)),q).round(3))
m=zebra_softplus_model(d); m.build(); print(m)
