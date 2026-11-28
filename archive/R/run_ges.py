# GES (causal-learn) on the window data; skeleton errors on scored cells, same series/truth as run_tigramite.py
import numpy as np, sys, time, pandas as pd
from causallearn.search.ScoreBased.GES import ges
cfg = {"M1":(3,2,[500,2000],20), "M2":(7,3,[500,2000],10), "K15":(15,2,[1000],5)}
which = sys.argv[1:] or list(cfg); rows=[]
for mn in which:
    k,p,ns,reps = cfg[mn]; m=k*(p+1); T=np.loadtxt(f"tig/truth_{mn}.txt").astype(int)
    cells=[(a,b) for a in range(m) for b in range(a+1,m) if a<k or b<k]; truth=np.array([T[a,b] for a,b in cells])
    for n in ns:
        errs=[]; tmr=[]
        for r in range(1,reps+1):
            X=np.loadtxt(f"tig/{mn}_n{n}_r{r}.txt").reshape(n,k)
            G=np.hstack([X[p-l:n-l,:] for l in range(p+1)])
            t0=time.time(); res=ges(G,score_func='local_score_BIC'); tmr.append(time.time()-t0)
            g=res['G'].graph; A=((g!=0)|(g.T!=0)).astype(int)
            est=np.array([A[a,b] for a,b in cells]); errs.append(int((est!=truth).sum()))
        rows.append(dict(model=mn,n=n,reps=reps,skel_err=float(np.mean(errs)),sec=float(np.mean(tmr)))); print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv("results/ges_"+"_".join(which)+".csv",index=False)
