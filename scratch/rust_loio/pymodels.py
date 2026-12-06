import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))
NB=_os.path.join(HERE,"..","..","notebooks")
import numpy as np, pymc as pm, pytensor.tensor as pt
from pymc.distributions.transforms import LogExpM1
from pymc.distributions.dist_math import i0e

def suff_stats(holdout=-1):
    D=np.load(_os.path.join(HERE,"data.npz")); y,Xc,g=D["y"],D["Xc"],D["g"]
    G=g.max()+1
    keep = g!=holdout
    n=np.bincount(g[keep],minlength=G).astype(float)
    C=np.bincount(g[keep],np.cos(y[keep]),minlength=G); S=np.bincount(g[keep],np.sin(y[keep]),minlength=G)
    Xa=np.zeros((G,3)); Xa[g]=Xc
    return n,C,S,Xa

def suff_model(holdout=-1):
    n,C,S,Xa = suff_stats(holdout)
    G=len(n)
    with pm.Model() as m:
        nD=pm.Data("n",n); CD=pm.Data("C",C); SD=pm.Data("S",S)
        b0=pm.VonMises("Intercept",0.0,3.0)
        b1=pm.Normal("t_density",0,0.5*np.pi); b2=pm.Normal("t_order",0,0.5*np.pi); b3=pm.Normal("t_density:t_order",0,0.25*np.pi)
        a0=pm.Normal("kappa_Intercept",np.log(np.expm1(2.0)),0.5)
        a1=pm.Normal("kappa_t_density",0,0.6); a2=pm.Normal("kappa_t_order",0,0.6); a3=pm.Normal("kappa_t_density:t_order",0,0.4)
        sig=pm.Normal("kappa_1|animal_id_sigma",np.log(np.expm1(1.0)),0.3,transform=LogExpM1())
        off=pm.Normal("kappa_1|animal_id_offset",0,1,shape=G)
        mu=b0+Xa[:,0]*b1+Xa[:,1]*b2+Xa[:,2]*b3
        k=pt.softplus(a0+Xa[:,0]*a1+Xa[:,1]*a2+Xa[:,2]*a3+sig*off)
        pm.Potential("lik", pt.sum(k*(CD*pt.cos(mu)+SD*pt.sin(mu)) - nD*(np.log(2*np.pi)+pt.log(i0e(k))+k)))
    return m
