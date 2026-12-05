import subprocess, json, sys, time
from gate import gate
B="locust_rs/target/release/locust_rs"
tune, draws = sys.argv[1], sys.argv[2]
for ho in [-1, 0, 100, 200, 300, 400]:
    for seed in ([1000+max(ho,0), 7] if len(sys.argv)<4 else [1000+max(ho,0)]):
        out=json.loads(subprocess.run([B,"sample","data.bin","suff",str(ho),tune,draws,"4",str(seed),"0.9","/tmp/t.bin"],capture_output=True,text=True,check=True).stdout)
        g=gate("/tmp/t.bin"); print(f"tune {tune} draws {draws} holdout {ho} seed {seed} t={out['seconds']}s div={sum(out['divergences'])}", {k:(round(v,4) if isinstance(v,float) else v) for k,v in g.items()}, flush=True)
