"""DYNOTEARS (Pamfil et al. 2020; implementation: causalnex 0.12.2, structure/dynotears.py, unmodified) on the exported series
of Table 2.  Usage (from the archive directory): python3 run_dynotears.py M1|R7|K15 -> out/dynotears_<model>.csv
Fits lambda_w = lambda_a in {0.01, 0.03, 0.1}, on raw (centred) and on standardised columns, true lag order; thresholds
on |weight| in {0, 0.01, 0.03, 0.05, 0.1} are applied afterwards (identical to the w_threshold argument)."""
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, "py")
from load_dynotears import from_numpy_dynamic
cfg = {"M1": (3, 2, [500], 20), "R7": (7, 3, [500, 2000], 20), "K15": (15, 2, [1000], 10)}
mn = sys.argv[1]; k, p, ns, reps = cfg[mn]; m = k * (p + 1)
cells = [(a, b) for a in range(m) for b in range(a + 1, m) if a < k or b < k]
lams = [0.01, 0.03, 0.1]; thrs = [0.0, 0.01, 0.03, 0.05, 0.1]; rows = []
for n in ns:
    for r in range(1, reps + 1):
        T = np.loadtxt(f"../archive/tig/truth_R7_{r}.txt" if mn == "R7" else f"../archive/tig/truth_{mn}.txt").astype(int); truth = np.array([T[a, b] for a, b in cells])
        D = np.loadtxt(f"../archive/tig/truthdir_R7_{r}.txt" if mn == "R7" else f"../archive/tig/truthdir_{mn}.txt").astype(int)   # D[i, j] = 1: j -> i
        X0 = np.loadtxt(f"../archive/tig/{mn}_n{n}_r{r}.txt").reshape(n, k); X0 = X0 - X0.mean(0)
        for scale in ("raw", "standardised"):
            Xs = X0 / X0.std(0) if scale == "standardised" else X0
            X = Xs[p:]; Xl = np.hstack([Xs[p - l:n - l] for l in range(1, p + 1)])
            for lam in lams:
                t0 = time.time(); sm = from_numpy_dynamic(X, Xl, lambda_w=lam, lambda_a=lam, w_threshold=0.0); sec = time.time() - t0
                Wm = np.zeros((k, k)); Am = np.zeros((p, k, k))          # Wm[i, j]: weight of j -> i; Am[l-1, i, j]: weight of X_j,t-l -> X_i,t
                for u, v, w in sm.edges(data="weight"):
                    ju, lu = u.split("_lag"); iv, lv = v.split("_lag"); ju = int(ju); lu = int(lu); iv = int(iv)
                    if int(lv) != 0: continue
                    if lu == 0: Wm[iv, ju] = w
                    else: Am[lu - 1, iv, ju] = w
                for thr in thrs:
                    W = np.abs(Wm) > thr if thr > 0 else Wm != 0; A = np.abs(Am) > thr if thr > 0 else Am != 0
                    E = np.zeros((m, m), int)
                    for i in range(k):
                        for j in range(k):
                            if W[i, j]: E[i, j] = E[j, i] = 1
                            for l in range(1, p + 1):
                                if A[l - 1, i, j]: E[i, l * k + j] = E[l * k + j, i] = 1
                    est = np.array([E[a, b] for a, b in cells]); iscc = np.array([b < k for a, b in cells])
                    right = int((W & (D == 1)).sum()); wrong = int((W.T & (D == 1)).sum())
                    rows.append(dict(model=mn, n=n, rep=r, scale=scale, lam=lam, thr=thr, err=int((est != truth).sum()), cc_err=int((est != truth)[iscc].sum()), cl_err=int((est != truth)[~iscc].sum()),
                                     FP=int(((est == 1) & (truth == 0)).sum()), FN=int(((est == 0) & (truth == 1)).sum()), cc_true=int(D.sum()), dir_right=right, dir_wrong=wrong, sec=sec))
        pd.DataFrame(rows).to_csv(f"results/dynotears_{mn}.csv", index=False); print(mn, n, r, flush=True)
