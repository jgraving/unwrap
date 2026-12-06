import numpy as np
from scipy.special import i0e, logsumexp
from pymodels import suff_stats
GH_X, GH_W = np.polynomial.hermite_e.hermegauss(60)   # probabilists' Hermite: weight exp(-z^2/2)
GH_LW = np.log(GH_W) - 0.5*np.log(2*np.pi)
N_ALL, C_ALL, S_ALL, XA = suff_stats()
G = len(N_ALL)

def read_rust(path, dim, chains=4):
    A = np.fromfile(path, dtype="<f8").reshape(chains, -1, dim)
    A = A.copy(); A[...,0] = np.arctan2(np.sin(A[...,0]), np.cos(A[...,0])); A[...,8] = np.logaddexp(0, A[...,8])
    return A   # constrained: Intercept wrapped, sigma

def marg_loglik(P, i):
    """log p(y_i | theta) integrating the animal's kappa offset over N(0, sigma^2); P: (S, 453) constrained."""
    x = XA[i]
    mu = P[:,0] + P[:,1:4] @ x
    eta0 = P[:,4] + P[:,5:8] @ x
    sig = P[:,8]
    eta = eta0[:,None] + sig[:,None]*GH_X[None,:]
    k = np.logaddexp(0, eta)
    r = (C_ALL[i]*np.cos(mu) + S_ALL[i]*np.sin(mu))[:,None]
    ll = k*r - N_ALL[i]*(np.log(2*np.pi) + np.log(i0e(k)) + k)
    return logsumexp(ll + GH_LW[None,:], axis=1)
