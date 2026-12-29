#!/usr/bin/env python3
"""indep_fit.py: a1 from the finite-e eigenvalues of indep_a1.py, against the adjoint a1 of the same run (#1326 review).

    indep_fit.py OUT.csv --target=VALUE --sol=N A.json [B.json ...] [--tol=1e-5] [--mutate=shift]

The rows (e, lam near 2) of all the given files are fitted as (lam - 2)/e = a1 + a2 e + a3 e^2 (exact through three rows, least squares through more).  The adjoint a1
is the one of the file with the smallest eps of its central difference, extrapolated in eps^2 from the three eps of the run.  Writes one row to OUT.csv:
sol, e's, a1 from the fit, a1 adjoint, target (the note's value), differences.  Exit 1 when the fit and the adjoint differ by more than --tol, or the fit and
the target by more than 10 tol; --mutate=shift adds 1e-3 to the fit and must exit 1.  The ± here is not an error bar: the fit's difference from the adjoint is the
truncation in e of a polynomial of degree 2 (about a4 e^3 / e = a4 e^3 with a4 of order 10^3 at e = 10^-4, i.e. 1e-9)."""
import json
import os
import sys

import numpy as np

kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in sys.argv[1:] if v.startswith("--"))
args = [v for v in sys.argv[1:] if not v.startswith("--")]
out = args[0]; rows = []; adj = None; meta = None
for f in args[1:]:
    d = json.load(open(f)); meta = d
    for r in d["rows"]:
        if abs(r["lam2"][0][1]) < 1e-9: rows.append((r["e"], r["lam2"][0][0], r["lam0"][0][0], r["lam1"][0][0] - 1))
    vals = [d["adjoint"][k] for k in ("0.0001", "5e-05", "2.5e-05")]
    adj = (4 * vals[2] - vals[1]) / 3 if adj is None else adj
rows = sorted(set(rows), reverse=True)
e = np.array([r[0] for r in rows]); y = np.array([(r[1] - 2) / r[0] for r in rows])
deg = min(2, len(rows) - 1); c = np.polyfit(e, y, deg)[::-1]
a1 = c[0] + (1e-3 if kw.get("mutate") == "shift" else 0.0)
target = float(kw["target"]); tol = float(kw.get("tol", 1e-5))
known = max(max(abs(r[2]) for r in rows), max(abs(r[3]) for r in rows))
print(f"sol {kw.get('sol')}: rows e = {', '.join(f'{x:.3g}' for x in e)}; (lam-2)/e = {', '.join(f'{v:.8f}' for v in y)}")
print(f"  fit degree {deg}: a1 = {a1:.8f}, a2 = {c[1] if deg > 0 else float('nan'):.3f}; adjoint a1 = {adj:.8f}; the note's {target:.8f}; known modes 0 and 1 off by at most {known:.1e}")
bad = abs(a1 - adj) > tol or abs(a1 - target) > 10 * tol or known > 1e-8
new = not os.path.exists(out)
with open(out, "a") as h:
    if new: h.write("solution,state,M,J,NP,e_values,a1_fit,a2_fit,a1_adjoint,a1_note,fit_minus_adjoint,fit_minus_note,known_modes_off_by\n")
    h.write(f"{kw.get('sol')},{meta['state']},{meta['M']},{meta['J']},{meta['NP']},{'|'.join(f'{x:.3g}' for x in e)},{a1:.8f},{c[1] if deg > 0 else float('nan'):.3f},{adj:.8f},{target:.8f},{a1 - adj:+.2e},{a1 - target:+.2e},{known:.1e}\n")
print("FAIL" if bad else "ok")
sys.exit(1 if bad else 0)
