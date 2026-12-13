"""Is the large-D echo shrinking to a sinusoid (a Hopf cycle at D = infinity) or tending to a finite harmonic content?
Fits the non-first-harmonic power fraction 1 - P1 of hp/data/echo_shapes.csv (D >= 40) by f_inf + c/D and by c D^-p,
and compares f_inf with (F3/F1)^2 from LARGE_D.md's extrapolated ratio 0.055 (D = infinity value of |F3/F1|).
Run it from anywhere: python3 solver/harmony/dss_explosions/shape_limit.py [--plant [--mutate=offset]]
The fits go through solver/proof/la.py (multidouble's double-double, requirements-dd.txt).
On the data, exit 0 means the f_inf + c/D fit returns f_inf > 0.0015, not that a finite limit is decided: three points and
two parameters leave one degree of freedom, and c D^-p fits them too (see the residuals it prints).
--plant: replace the data by an exact c/D law (a Hopf-like decay to 0); the fitted f_inf must come out 0 (|f_inf| < 1e-6).
--plant --mutate=offset: the control, c/D + 0.002 (a finite limit): the same check must fail (exit 1)."""
import csv
import os
import sys

import numpy as np

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'solver', 'proof'))
import la  # noqa: E402


def fits(plant=False, mutate=False):
    """the two fits of 1 - P1 on the states at D >= 40 (or of the planted law), as a dict"""
    with open(os.path.join(ROOT, 'hp', 'data', 'echo_shapes.csv')) as fh:
        rows = [r for r in csv.reader(l for l in fh if not l.startswith('#'))]
    hdr, data = rows[0], rows[1:]
    D = np.array([float(r[0]) for r in data]); P1 = np.array([float(r[4]) for r in data]); A = np.array([float(r[3]) for r in data])
    m = D >= 40
    D, f, A = D[m], 1 - P1[m], A[m]
    if plant:
        f = 0.36 / D + (0.002 if mutate else 0.0)
    X = np.vstack([np.ones_like(D), 1 / D]).T
    fit = la.lstsq(X, f, cov=False)
    finf, c = fit.x
    p, lc = la.polyfit(np.array([la.flog(float(v)) for v in D]), np.array([la.flog(float(v)) for v in f]), 1)
    return dict(D=D, f=f, A=A, finf=finf, c=c, cond=fit.cond, resid=np.max(np.abs(X @ [finf, c] - f)),
                rel1=np.max(np.abs(X @ [finf, c] - f) / f), p=-p, relp=np.max(np.abs(np.exp(lc) * D ** p - f) / f))


def main():
    args = sys.argv[1:]
    if any(a not in ('--plant', '--mutate=offset') for a in args) or ('--mutate=offset' in args and '--plant' not in args):
        sys.exit('usage: shape_limit.py [--plant [--mutate=offset]]')
    plant, mutate = '--plant' in args, '--mutate=offset' in args
    r = fits(plant, mutate)
    print("D:", r['D'], " 1-P1:", r['f'], " A*sqrt(D):", r['A'] * np.sqrt(r['D']))
    print("fit f_inf + c/D: f_inf = %.5f, c = %.4f, max resid %.1e (relative %.1e), cond %.1e" % (
        r['finf'], r['c'], r['resid'], r['rel1'], r['cond']))
    print("fit c D^-p: p = %.3f, max relative resid %.1e" % (r['p'], r['relp']))
    print("(F3/F1)^2 with |F3/F1| -> 0.055 (LARGE_D.md): %.5f;  with 0.055 and |F5/F3| = 0.059: %.5f" % (0.055 ** 2, 0.055 ** 2 * (1 + 0.059 ** 2)))
    ok = r['finf'] > 0.0015 if not plant else abs(r['finf']) < 1e-6
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
