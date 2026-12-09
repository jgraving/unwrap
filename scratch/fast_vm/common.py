import numpy as np, arviz as az
D = np.load("arrays.npz", allow_pickle=True)
row, ids, y = D["row"], D["ids"], D["y"]
mu_c, kappa_c, sigma_c = D["mu"], D["kappa"], D["sigma"]
nc, nd = sigma_c.shape
mu = mu_c[..., row]; kappa = kappa_c[..., row]
idata = az.from_dict({"posterior": {"kappa_1|animal_id_sigma": sigma_c}})
