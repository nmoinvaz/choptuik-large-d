#!/usr/bin/env python3
"""Pointwise comparison of layer_tau.py's tau-periodic solution with CSS solutions at the same kappa (#359, item 3).

The layer of notes/SUPERCRITICAL.md 3.3 says that at each tau the non-CSS solution is, in the comoving variable
l = ln(beta x) and up to corrections that vanish as n grows, the CSS solution with
kappa = kt(tau) = f beta^2/(beta + beta').
This script solves the non-CSS problem (layer_tau.py's default profile, NNLO outer data) and, for every tau_j, the CSS
problem with kappa = kt_j (beta = 1, f = kt_j) and, as the control, with the instantaneous kappa = f beta_j, all with
layer_tau.py, and reports per n
    E_y = max over tau_j and |theta| < 5 of |y(l, tau_j) / y_CSS(l; kappa_j) - 1|,   theta = sqrt(n) kappa_j l,
    E_s = the same for |s - s_CSS| / kappa_j  (s = p + m).
Criteria (fixed before the first run, #359): E_y with kt falls with n (log-log slope over n = 400..6400 < -0.3) and
is < 0.02 at n = 6400; the control's E_y stays above 0.1 at every n. Exit 1 otherwise. Two processes at a time.
With n = 25600 added, the prediction posted before that run was E_y = 0.0122 (0.010-0.014).

    python3 layer_tau_cmp.py <scratch directory> [n list, default 100,400,1600,6400]
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.interpolate import CubicSpline

d = sys.argv[1]
NS = [int(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [100, 400, 1600, 6400]
here = os.path.dirname(os.path.abspath(__file__))


def run(extra, out):
    p = subprocess.run([sys.executable, os.path.join(here, "layer_tau.py"), "--ns=" + ",".join(map(str, NS)),
                        f"--save={out}", *extra], capture_output=True, text=True, cwd=here)
    return out, p.returncode, p.stdout


main = os.path.join(d, "main.npz")
_, rc, txt = run([], main)
print(f"non-CSS run (layer_tau.py, exit {rc}; its own criteria are reported in its log):")
print("\n".join("   " + L for L in txt.splitlines() if L.startswith(("layer_tau", "   kappa"))))
A = np.load(main)
tau, kt, kc = A["tau"], A["kt"], A["kc"]
kaps = sorted(set(float(v) for v in np.round(np.concatenate([kt, kc]), 12)))
jobs = [([f"--amp=0", "--ntau=1", "--beta0=1", f"--f={k!r}"], os.path.join(d, f"css_{k!r}.npz")) for k in kaps]
with ThreadPoolExecutor(max_workers=2) as ex:
    res = list(ex.map(lambda a: run(*a), jobs))
css = {}
for (out, rc_, _), k in zip(res, kaps):
    css[k] = np.load(out)
ok = True
tab = {}
for n in NS:
    if f"n{n}_lm" not in A.files:
        print(f"n = {n}: no non-CSS solution")
        ok = False
        continue
    lm, y, s = A[f"n{n}_lm"], A[f"n{n}_y"], A[f"n{n}_s"]
    row = {}
    for tag, kap in (("kt", kt), ("kc", kc)):
        ey = es = 0.0
        for j in range(len(tau)):
            C = css[float(np.round(kap[j], 12))]
            if f"n{n}_lm" not in C.files:
                print(f"n = {n}: no CSS solution at kappa = {kap[j]}")
                ok = False
                continue
            lc_, yc, sc = C[f"n{n}_lm"], C[f"n{n}_y"][:, 0], C[f"n{n}_s"][:, 0]
            m = (np.abs(np.sqrt(n) * kap[j] * lm) < 5) & (lm >= lc_[0]) & (lm <= lc_[-1])
            ey = max(ey, np.max(np.abs(y[m, j] / CubicSpline(lc_, yc)(lm[m]) - 1)))
            es = max(es, np.max(np.abs(s[m, j] - CubicSpline(lc_, sc)(lm[m]))) / kap[j])
        row[tag] = (ey, es)
    tab[n] = row
    print(f"n = {n:5d}: vs CSS at kt: E_y = {row['kt'][0]:.3e}, E_s = {row['kt'][1]:.3e};   "
          f"control, vs CSS at f beta: E_y = {row['kc'][0]:.3e}, E_s = {row['kc'][1]:.3e}", flush=True)
big = [n for n in NS if n >= 400 and n in tab]
if len(big) >= 3:
    sl = np.polyfit(np.log(big), np.log([tab[n]["kt"][0] for n in big]), 1)[0]
    p1 = bool(sl < -0.3 and tab[6400]["kt"][0] < 0.02) if 6400 in tab else False
    p2 = all(tab[n]["kc"][0] > 0.1 for n in tab)
    print(f"E_y with kt falls like n^{sl:.3f} (n = {big[0]}..{big[-1]}), {tab[6400]['kt'][0]:.3e} at n = 6400 -> "
          f"{'pass' if p1 else 'FAIL'};  control E_y > 0.1 at every n -> {'yes, as required' if p2 else 'NO'}")
    ok &= p1 and p2
else:
    ok = False
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
