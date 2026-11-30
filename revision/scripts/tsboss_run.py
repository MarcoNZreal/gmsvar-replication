# tsboss_run.py -- run TS-BOSS (src/tsboss of github.com/irenecastillo/TS-BOSS, commit d0cf643) on the exported window matrices.
# pd=2 is the BIC (penalty log N per parent); pd = 2*lambda/log N gives our extended-BIC penalty lambda = log N + 2*gamma*log(m-1).
import sys, json, time, csv, numpy as np
import os
# path to src/ of a clone of https://github.com/irenecastillo/TS-BOSS at commit d0cf643 (environment variable TSBOSS_SRC)
sys.path.insert(0, os.environ.get("TSBOSS_SRC", "TS-BOSS/src"))
from tsboss.ts_boss import TSBOSS
base = "results/tsboss"; done = set()   # run from revision/
try:
    for l in open(f"{base}/tsboss_fits.jsonl"): z = json.loads(l); done.add((z["id"], z["penalty"]))
except FileNotFoundError: pass
sel = sys.argv[1] if len(sys.argv) > 1 else ""
out = open(f"{base}/tsboss_fits.jsonl", "a")
for row in csv.DictReader(open(f"{base}/meta.csv")):
    if sel and not row["id"].startswith(sel): continue
    W = np.loadtxt(f"{base}/series/{row['id']}.csv", delimiter=",")
    for pen, pd in (("BIC", float(row["pd_bic"])), ("EBIC", float(row["pd_ebic"]))):
        if (row["id"], pen) in done: continue
        seed = int.from_bytes(row["id"].encode(), "little") % 2**31
        mdl = TSBOSS(lag_max=int(row["p"]), pd=2, rng=np.random.default_rng(seed)); mdl.pd = pd   # the constructor truncates pd to an integer
        t0 = time.perf_counter(); mdl.run_tsboss(W, iid_data=True); sec = time.perf_counter() - t0
        out.write(json.dumps({"id": row["id"], "penalty": pen, "seconds": sec, "parents": {str(k): [int(x) for x in v] for k, v in mdl.parents_.items()}}) + "\n"); out.flush()
