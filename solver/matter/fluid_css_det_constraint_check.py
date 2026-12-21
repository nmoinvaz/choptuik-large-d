"""The regular centre solution y_c(x; kappa) of fluid_css_det.py satisfies the momentum constraint kappa a1 = Hm . y identically
(it is the exponent-0 solution; the constraint residual obeys c' = g c with g ~ -1/x at the centre, so only the exponent -1 solution can violate it).
Prints the relative residual |kappa a1 - Hm . y| / max|y| of y_c at several x and kappa; exits 1 if any exceeds 1e-8 (a mutated mode equation, --mutate=NAME, must fail).
    python3 fluid_css_det_constraint_check.py SOL.json [--mutate=NAME]
"""
import os
import sys
import numpy as np
import fluid_css_det as fd
from fluid_css_core import use_precision
use_precision()
import fluid_css_modes as fm

solfile = sys.argv[1]
mut = None
for a in sys.argv[2:]:
    if a.startswith('--mutate='):
        mut = a.split('=')[1]
m, _ = fd.build_model(solfile, 'R1', mut, 10.0)
lin = fm.linear_system()
worst = 0.0
for kap in (0.5, 1.7, 2.81, 3 + 2j, 6 - 4j):
    for x in (0.01 * m.xa * 10, 0.5 * m.xa * 2, m.xa):
        yc, _ = m.centre_solution(np.array([kap], dtype=complex), x)
        y = yc[0]
        R, V, a, A, Rx, Vx = fm.to_fields(x, m.bg.eval(x))
        co = lin(x, R, V, a, A, Rx, Vx, m.k)
        res = abs(kap * y[2] - co['Hm'] @ y) / np.abs(y).max()
        worst = max(worst, res)
print('largest relative constraint residual of y_c over 5 kappa and 3 x: %.2e (threshold 1e-8) -> %s' % (worst, 'PASS' if worst < 1e-8 else 'FAIL'))
sys.exit(0 if worst < 1e-8 else 1)
