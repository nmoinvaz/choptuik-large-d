"""#1201 extra: the power-law family at fixed p.  For p on a grid and each analytic-correction order K, the weighted fit of
eps^p (a_0 + ... + a_K eps^K) (double-double) with its chi2 and exact LOO; the best K per p.  Also the pure law A eps^p
(K = 0, p free) and the published Ecker et al. curve 3.878 eps^0.15 against the rows.   Arguments: window, error model, output directory (table from LOWD_TABLE)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
window, em, OUT = float(sys.argv[1]), sys.argv[2], sys.argv[3]
sys.argv = [sys.argv[0]]
import numpy as np
import fitlib, part2 as Q

eps, y, sig = Q.load(window, em)
out = dict(window=window, errmodel=em, n=len(eps), profile=[], pure=None)
for p in [0.02, 0.03, 0.05, 0.075, 0.1, 0.125, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5]:
    best = None
    for K in range(0, 7):
        if len(eps) - (K + 1) < 3:
            continue
        des = lambda th, e, K=K: np.column_stack([(e / window) ** (p + k) for k in range(K + 1)])
        try:
            f = fitlib.fit_fixed(des, 0.0, eps, y, sig, "dd")
        except Exception:
            continue
        rec = dict(p=p, K=K, chi2=f.chi2, loo=f.loo_hat)
        if best is None or rec["loo"] < best["loo"]:
            best = rec
    out["profile"].append(best)
    print(f"p {p:5.3f} best K {best['K']} chi2 {best['chi2']:.4g} LOO {best['loo']:.4g}", flush=True)
# pure power law A eps^p, p free
des0 = lambda th, e: np.column_stack([(e / window) ** th])
f0 = fitlib.fit_profile(des0, (0.02, 1.2), eps, y, sig, "dd")
out["pure"] = dict(p=f0.theta, chi2=f0.chi2, A=float(f0.coef[0]) / window ** f0.theta, loo=f0.loo_hat)
res = y - 3.878 * eps ** 0.15
out["ecker"] = {"max_abs_residual": float(np.max(np.abs(res))), "residual_at_D3.031": float(res[np.argmin(np.abs(eps - 0.031))]), "residual_at_smallest_eps": float(res[np.argmin(eps)]), "chi2": float(np.sum((res / sig) ** 2))}
print(json.dumps(out["pure"]), json.dumps(out["ecker"]))
json.dump(out, open(f"{OUT}/pprofile_{window}_{em}.json", "w"), indent=1)
