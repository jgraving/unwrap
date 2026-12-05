import numpy as np, arviz as az
from loio_lib import read_rust
def gate(path, chains=4):
    A=read_rust(path,453,chains)
    R=np.array([float(az.rhat(A[:,:,j])) for j in range(453)])
    B=np.array([float(az.ess(A[:,:,j])) for j in range(453)])
    T=np.array([min(float(az.ess(A[:,:,j],method="quantile",prob=0.05)),float(az.ess(A[:,:,j],method="quantile",prob=0.95))) for j in range(453)])
    return dict(max_rhat=R.max(), min_bulk=B.min(), min_tail=T.min(), worst=int(np.argmax(R)), weakest=int(np.argmin(B)), ok=bool(R.max()<=1.01 and B.min()>=400 and T.min()>=400))
