cd /home/user/bench
P=/home/user/venv/bin/python; B=locust_rs/target/release/locust_rs
for m in suff obsg obs; do $B sample data.bin $m -1 1000 1000 4 123 0.9 draws_rust_$m.bin > run_rust_$m.json; cat run_rust_$m.json; done
$P sample_py.py nutpie suff 2>&1 | tail -1
$P sample_py.py nutpie bambi 2>&1 | tail -1
$P sample_py.py pymc bambi 2>&1 | tail -1
echo ALLDONE
