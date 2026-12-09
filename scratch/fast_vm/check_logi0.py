import numpy as np, numba as nb
from scipy.special import i0e
import fast
@nb.njit
def v(x, A, B):
    o = np.empty_like(x)
    for i in range(x.size): o[i] = fast.log_i0(x[i], A, B)
    return o
x = np.r_[0, np.geomspace(1e-8, 700, 200000)]
ref = np.log(i0e(x)) + x
got = v(x, fast._A, fast._B)
print("max abs err", np.max(np.abs(got-ref)), "max rel", np.max(np.abs(got-ref)/np.maximum(1,np.abs(ref))))
