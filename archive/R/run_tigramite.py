import numpy as np, sys, time, itertools, pandas as pd
from tigramite import data_processing as pp
from tigramite.pcmci import PCMCI
from tigramite.independence_tests.parcorr import ParCorr
cfg = {"M1":(3,2,[500,2000],20), "R7":(7,3,[500,2000],20), "K15":(15,2,[1000,3000],10)}
which = sys.argv[1:] or list(cfg)
rows=[]
for mn in which:
    k,p,ns,reps = cfg[mn]; m=k*(p+1)
    tfile=lambda r: f"tig/truth_R7_{r}.txt" if mn=="R7" else f"tig/truth_{mn}.txt"
    cells=[(a,b) for a in range(m) for b in range(a+1,m) if a<k or b<k]
    for n in ns:
        for alpha in (0.01,0.05):
            errs=[];tmr=[]
            for r in range(1,reps+1):
                T=np.loadtxt(tfile(r)).astype(int); truth=np.array([T[a,b] for a,b in cells])
                X=np.loadtxt(f"tig/{mn}_n{n}_r{r}.txt").reshape(n,k)
                df=pp.DataFrame(X,var_names=[str(i) for i in range(k)])
                t0=time.time(); pc=PCMCI(dataframe=df,cond_ind_test=ParCorr(),verbosity=0)
                res=pc.run_pcmciplus(tau_min=0,tau_max=p,pc_alpha=alpha)
                tmr.append(time.time()-t0); g=res['graph']; A=np.zeros((m,m),int)
                for i in range(k):
                    for j in range(k):
                        for tau in range(p+1):
                            if g[j,i,tau]!='':
                                a=i; b=(tau*k+j)
                                if tau==0 and a==b: continue
                                A[a,b]=A[b,a]=1
                est=np.array([A[a,b] for a,b in cells]); errs.append(int((est!=truth).sum()))
            rows.append(dict(model=mn,n=n,alpha=alpha,reps=reps,skel_err=np.mean(errs),sec=np.mean(tmr)))
            print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv("results/tigramite_"+"_".join(which)+".csv",index=False)
