import time, json, numpy as np, pytensor
from pymc.blocking import DictToArrayBijection
from build import build, load
from pymodels import suff_model
pts=json.load(open("valid_points.json"))
res={}
for name, pmm in [("bambi_graph", build(load()).backend.model), ("suff_graph", suff_model())]:
    ip=pmm.initial_point()
    # check logp agreement
    f=pmm.compile_logp()
    x=np.array(pts[0]["x"]); pt_=DictToArrayBijection.rmap(DictToArrayBijection.map(ip)._replace(data=x))
    print(name, "logp", f(pt_), "ref", pts[0]["logp"])
    for mode in ["NUMBA","FAST_RUN"]:
        fn=pmm.logp_dlogp_function(ravel_inputs=True, mode=mode)
        fn.set_extra_values({})
        fn(x); n=300; t=time.perf_counter()
        for i in range(n): fn(x)
        us=(time.perf_counter()-t)/n*1e6
        res[f"{name}_{mode}"]=us; print(name, mode, f"{us:.1f} us/eval")
json.dump(res, open("evalbench.json","w"))
