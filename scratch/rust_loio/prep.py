import sys, os, time
sys.path.insert(0, "/home/user/unwrap/notebooks")
from unwrap.datasets import load_density_order
from locust_density_preprocess import rediscretize_density_order
import locust_density_posthoc as posthoc
t=time.time()
dfXY = load_density_order(data_root="/home/user/jgraving/unwrap-data")
merged = rediscretize_density_order(dfXY)
df = posthoc.fit_table(merged)
print(df.shape, df["animal_id"].nunique(), time.time()-t)
print(df.head()); print(df.dtypes)
df.to_pickle("/home/user/bench/fit_table.pkl")
