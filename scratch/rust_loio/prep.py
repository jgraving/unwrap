import os as _os
HERE=_os.path.dirname(_os.path.abspath(__file__))
NB=_os.path.join(HERE,"..","..","notebooks")
import sys, os, time
sys.path.insert(0, NB)
from unwrap.datasets import load_density_order
from locust_density_preprocess import rediscretize_density_order
import locust_density_posthoc as posthoc
t=time.time()
dfXY = load_density_order(data_root=_os.environ.get("UNWRAP_DATA_ROOT"))
merged = rediscretize_density_order(dfXY)
df = posthoc.fit_table(merged)
print(df.shape, df["animal_id"].nunique(), time.time()-t)
print(df.head()); print(df.dtypes)
df.to_pickle(_os.path.join(HERE,"fit_table.pkl"))
