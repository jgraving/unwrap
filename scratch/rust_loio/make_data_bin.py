"""Write data.bin (Rust input) and valid_points.txt from data.npz / valid_points.json (made by export.py)."""
import numpy as np, json, os
HERE=os.path.dirname(os.path.abspath(__file__))
D=np.load(os.path.join(HERE,"data.npz")); y,Xc,g=D["y"],D["Xc"],D["g"]
np.concatenate([[len(y), g.max()+1], y, g.astype(float), Xc.ravel()]).astype("<f8").tofile(os.path.join(HERE,"data.bin"))
with open(os.path.join(HERE,"valid_points.txt"),"w") as f:
    for p in json.load(open(os.path.join(HERE,"valid_points.json"))):
        f.write(" ".join(map(repr,p["x"]))+"\n"+repr(p["logp"])+"\n"+" ".join(map(repr,p["grad"]))+"\n")
