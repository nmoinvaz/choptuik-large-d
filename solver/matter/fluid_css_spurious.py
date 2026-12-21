"""Is the spurious eigenvalue of the collocation (Re > 0, constraint residual 1e-2, moving with N) a zero of the mode determinant?

    python3 fluid_css_spurious.py LABEL K SOL.json OUT.csv [N ...]

For each N the collocation spectrum (fluid_css_modes.report) is split into eigenvalues with a small constraint residual (genuine) and
a large one (spurious), for Re kappa > 0.3 and |kappa| < 60.  For every spurious one: the argument-principle count of W~ in the square of
half-width 0.1 around it (0 means no zero within 0.1), ln|W| at it against ln|W| on the real axis between the two nearest real zeros,
and the relative size of a1 at the node nearest the centre (a regular mode has a1 ~ x^2 there).  The same count is made for each
genuine eigenvalue (it must be 1, the control).
"""
import sys
import csv
import numpy as np

import fluid_css_modes as fm
import fluid_css_det as fd
from fluid_css_core import use_precision
use_precision()
import fluid_css_count as cnt


def main():
    label, k, solfile, out = sys.argv[1:5]
    Ns = [int(a) for a in sys.argv[5:]] or [80, 120, 160, 200]
    bg, sol, r = fm.build(solfile)
    m, _ = fd.build_model(solfile, 'R1', None, 40.0)
    poles = m.poles(400)
    rows = []
    for N in Ns:
        w, vr, xn, info = fm.eigenvalues(bg, N, bg.k)
        for i, z in enumerate(w):
            if not np.isfinite(z) or abs(z) > 60 or z.real <= 0.3:
                continue
            y = vr[:, i]
            real = abs(z.imag) < 1e-9 * max(1, abs(z))
            zz = z.real if real else z
            yy = (y.real if np.max(np.abs(y.real)) >= np.max(np.abs(y.imag)) else y.imag) if real else y
            c = fm.constraint_residual(bg, yy, zz, xn, info)
            res = float(np.max(np.abs(c)) / np.max(np.abs(yy)))
            Y = yy.reshape(4, -1)
            # nodes run from the sonic point (j = 0) to the centre (j = N); a1 relative to its own maximum at the 3 nodes nearest the centre
            a1 = np.abs(Y[2]) / np.max(np.abs(Y[2]))
            kind = 'spurious' if res >= 1e-5 else 'genuine'
            hw = 0.1
            box = cnt.Box(m, z.real - hw, z.real + hw, hw, poles, [], [], yc=z.imag)
            rc = cnt.count_box(box)
            ln_here, = [cnt.eval_W(m, np.array([zz + 0j]))[1][0]] if real else [cnt.eval_W(m, np.array([z]))[1][0]]
            rows.append(dict(solution=label, k=k, N=N, kappa='%.6f%+.6fi' % (z.real, z.imag), kind=kind, constraint_residual='%.2e' % res,
                             zeros_of_W_in_square_0p1=rc['count'], lnW_at_kappa='%.2f' % ln_here, a1_centre_nodes='%.2e %.2e %.2e' % tuple(a1[-3:])))
            print(rows[-1], flush=True)
    new = False
    try:
        open(out).close()
    except FileNotFoundError:
        new = True
    with open(out, 'a', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        if new:
            wr.writeheader()
        wr.writerows(rows)


if __name__ == '__main__':
    main()
