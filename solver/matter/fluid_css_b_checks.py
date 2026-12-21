"""Controls of a continued fluid solution (fluid_css_ec_cont.py records, fluid_css_ec_fixk.py JSONs).
usage: fluid_css_b_checks.py SOL.json ZMFRAC [ZMFRAC ...]      (env: ECZA, ECSWITCHY as for the continuation; JSON from fixk)
C2: Newton in (y, ln R0) at fixed k with the matching point z_m = ZMFRAC z_s: y and R0 must agree with the JSON to 1e-9 (relative).
C3: the defect F at y + 1e-6 (same k, R0) must exceed 1e-8 (the defect can fail).   Exit 0 when both hold."""
import os
import sys
import json
import math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_css_ec_cont as ec
from fluid_css_core import use_precision
use_precision()
from flint import arb

os.environ.setdefault('ECH', '1e-10')
d = json.load(open(sys.argv[1]))
k = arb(d['k'])
y0 = arb(d['ys_z'])
l0 = arb(d['lnR0'])
ok = True
quiet = lambda s: None
for zm in map(float, sys.argv[2:]):
    u = [k, y0 + arb('3e-7'), l0 + arb('-4e-7')]           # start off the solution
    un, f0, info, good = ec.solve_newton(u, zm, ([1.0, 0.0, 0.0], u), quiet, tol=1e-18, maxit=30)
    dy = abs(float((un[1] - y0).mid())) / float(y0.mid())
    dR = abs(math.exp(float(un[2].mid())) - math.exp(float(l0.mid()))) / math.exp(float(l0.mid()))
    g = good and dy < 1e-9 and dR < 1e-9
    ok &= g
    print('C2 k=%s z_m = %.2f z_s: Newton converged %s, |dy|/y = %.2e, |dR0|/R0 = %.2e (tolerance 1e-9) -> %s' % (d['k'][:8], zm, good, dy, dR, 'ok' if g else 'FAIL'))
F, _ = ec.Fvec([k, y0 + arb('1e-6'), l0], 0.5)
bad = max(abs(t) for t in F)
F0, _ = ec.Fvec([k, y0, l0], 0.5)
good0 = max(abs(t) for t in F0)
g = bad > 1e-8 and good0 < 1e-12
ok &= g
print('C3 defect at the stored (y, R0): %.2e (< 1e-12), at y + 1e-6: %.2e (> 1e-8) -> %s' % (good0, bad, 'ok' if g else 'FAIL'))
print('RESULT %s' % ('PASS' if ok else 'FAIL'))
sys.exit(0 if ok else 1)
