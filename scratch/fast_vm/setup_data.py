"""Build df, model and the pinned locust_density_hier fit; cache mu/kappa/sigma arrays."""
import os, sys, time
import numpy as np, pandas as pd, arviz as az
REPO = os.environ.get("UNWRAP_REPO", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, os.path.join(REPO, "notebooks"))
DATA = os.environ["UNWRAP_DATA_ROOT"]  # a clone of jgraving/unwrap-data
from unwrap.datasets import load_density_order
from locust_density_preprocess import rediscretize_density_order
import locust_density_posthoc as posthoc

t=time.time()
dfXY = load_density_order(data_root=DATA)
merged = rediscretize_density_order(dfXY); del dfXY
df = posthoc.fit_table(merged)
print("df", df.shape, df.animal_id.nunique(), time.time()-t)
df.to_parquet("df.parquet")
model = posthoc.hierarchical_model(df, "t_density * t_order")
idata = az.from_netcdf(os.path.join(DATA, "fit_cache", "locust_density_hier.nc"))
print(idata)
ids = df["animal_id"].astype(str).to_numpy()
first = df.groupby(ids, sort=False).head(1)
pred = model.predict(idata, data=first, kind="response_params", include_group_specific=False, inplace=False)
row = pd.Index(first["animal_id"].astype(str)).get_indexer(ids)
np.savez("arrays.npz", mu=pred.posterior["mu"].values, kappa=pred.posterior["kappa"].values,
         row=row, ids=ids, y=df["y"].to_numpy(), sigma=idata.posterior["kappa_1|animal_id_sigma"].values)
print("done", time.time()-t)
