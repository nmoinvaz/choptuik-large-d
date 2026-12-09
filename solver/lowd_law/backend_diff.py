#!/usr/bin/env python3
"""Float64 (numpy QR) against double-double (la.lstsq) on the pipeline's own fits, which fit_audit.py cannot see inside: it
instruments numpy.linalg.lstsq, polyfit and solve, and the f64 backend factors with numpy.linalg.qr.

    python3 backend_diff.py TABLE.csv [--out FILE.json]

For each error model and window, every (family, K, j) with a design the f64 backend accepts (cond <= 1e9), at the nonlinear
parameter of the dd fit: the largest relative difference of the coefficients (|c64 - cdd|_max / |cdd|_max), the difference of
chi2 relative to chi2, and of the prediction at D 3 relative to its value.  Fits the f64 backend refuses are counted.
"""
import argparse
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import part2  # noqa: E402
import fitlib  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("table")
ap.add_argument("--out")
a = ap.parse_args()
os.environ["LOWD_TABLE"] = a.table
part2.TABLE = a.table
rows = []
for em in "RCS":
    for w in (0.05, 0.1, 0.2, 0.4, 0.7):
        eps, y, sig = part2.load(w, em, "none")
        allr = part2.analyze(eps, y, sig, w, "dd", "hat")
        for r in allr:
            des = part2.design(r["fam"], r["K"], r["j"], w)
            try:
                f64 = fitlib.fit_fixed(des, r["theta"] if r["fam"] in "PQ" else 0.0, eps, y, sig, "f64")
            except fitlib.Refused:
                rows.append(dict(em=em, w=w, fam=r["fam"], K=r["K"], j=r["j"], refused=True))
                continue
            cdd, c64 = np.array(r["coef"]), f64.coef
            p3dd = float(part2.predict(r, np.array([0.0]), w)[0]) if r["fam"] in "FL" else None
            rows.append(dict(em=em, w=w, fam=r["fam"], K=r["K"], j=r["j"], refused=False, cond=f64.cond,
                             coef_rel=float(np.abs(c64 - cdd).max() / np.abs(cdd).max()),
                             chi2_rel=float(abs(f64.chi2 - r["chi2"]) / max(r["chi2"], 1e-300)),
                             loo_rel=float(abs(f64.loo_hat - r["loo"]) / r["loo"]) if np.isfinite(f64.loo_hat) else None))
ok = [r for r in rows if not r["refused"]]
print(f"{len(rows)} fits, {len(rows) - len(ok)} refused by the f64 backend (cond > 1e9), {len(ok)} compared")
for k in ("coef_rel", "chi2_rel", "loo_rel"):
    v = np.array([r[k] for r in ok if r[k] is not None])
    print(f"  {k}: median {np.median(v):.2e}  95% {np.percentile(v, 95):.2e}  max {v.max():.2e}  ({len(v)} fits)")
print(f"  cond of the compared designs: max {max(r['cond'] for r in ok):.2e}")
if a.out:
    json.dump(rows, open(a.out, "w"), indent=0)
