"""Series orders of the continuation's F: Newton at fixed k (y and ln R0 free) from a stored solution with the sonic series NS and the Taylor-step series NSTEP set
to the given values; prints y and R0 and their differences to the stored ones.   usage: fluid_css_b_orders.py SOL.json NS NSTEP [ZMFRAC]
(env: ECPREC bits, ECROOT, ECZA, ECHMIN as for the continuation)"""
import os
import sys
import json
import math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fluid_css_ec_cont as ec
from fluid_css_core import use_precision
use_precision()
from flint import arb

d = json.load(open(sys.argv[1]))
ec.NS, ec.NSTEP = int(sys.argv[2]), int(sys.argv[3])
zm = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
os.environ.setdefault('ECH', '1e-11')
k, y0, l0 = arb(d['k']), arb(d['ys_z']), arb(d['lnR0'])
u = [k, y0 + arb('1e-8'), l0 - arb('1e-8')]
un, f0, info, ok = ec.solve_newton(u, zm, ([1.0, 0.0, 0.0], u), lambda *_: None, tol=1e-18, maxit=30)
dy = float((un[1] - y0).mid())
dl = float((un[2] - l0).mid())
print('k=%s NS=%d NSTEP=%d: converged %s  y = %.14f (stored %.14f, diff %+.2e)  ln R0 diff %+.2e  |F| = %.1e' % (d['k'][:8], ec.NS, ec.NSTEP, ok, float(un[1].mid()), float(y0.mid()), dy, dl, max(abs(t) for t in f0)))
