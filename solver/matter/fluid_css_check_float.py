"""Independent float64 check of a stored solution: outward integration with scipy (DOP853, rtol 1e-13) of the (alpha, a, R, V)
ODEs that sympy solves out of the brute-force PDE residuals (fluid_css_modes.pde_system, with R_tau = V_tau = 0), from the
centre series at x0 to 0.97 x_s, against the arb Taylor series of the sonic point (fluid_css_core).  Shares with the main
code only the equations (both come from fluid_css.brute()); no series, no polynomial forms, no w, z, q variables.

    python3 fluid_css_check_float.py SOL.json [--mutate]      --mutate moves R0 by 1e-4 (the check must then fail)
"""
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import fluid_css_modes as fm


def main():
    solfile = sys.argv[1]
    mutate = '--mutate' in sys.argv
    bg, sol, r = fm.build(solfile)
    d = fm.pde_system()
    x, A, a, R, V, Rx, Vx, k = d['x'], d['A'], d['a'], d['R'], d['V'], d['Rx'], d['Vx'], d['k']
    sl = sp.solve([d['Rt'], d['Vt']], [Rx, Vx], dict=True)[0]
    f = sp.lambdify((x, R, V, a, A, k), [sl[Rx], sl[Vx], d['ax'], d['Ax']], 'numpy')
    kv = bg.k

    def rhs(xx, y):
        Rv, Vv, av, Av = y
        dR, dV, da, dA = f(xx, Rv, Vv, av, Av, kv)
        return [dR, dV, da, dA]
    x0 = 0.02 * bg.xs
    ev = bg.eval(x0)
    R0v, V0v, a0v, A0v, _, _ = fm.to_fields(x0, ev)
    y0 = np.array([R0v, V0v, a0v, A0v])
    if mutate:
        y0[0] *= 1 + 1e-4
    x1 = 0.97 * bg.xs
    out = solve_ivp(rhs, [x0, x1], y0, method='DOP853', rtol=1e-13, atol=1e-16)
    yf = out.y[:, -1]
    ref = np.array(fm.to_fields(x1, bg.eval(x1))[:4])
    rel = np.abs(yf - ref) / np.abs(ref)
    print('k = %g, R0 = %.8g, integrate x = %.4g -> %.6g (0.97 x_s) in %d steps' % (kv, float(r['R0'].mid()), x0, x1, out.t.size))
    print('float64 (R, V, a, alpha):', yf)
    print('Taylor series          :', ref)
    print('relative differences   :', rel)
    ok = bool(np.max(rel) < 1e-7)
    print('PASS' if ok else 'FAIL', '(max relative difference %.2e, threshold 1e-7)' % np.max(rel))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
