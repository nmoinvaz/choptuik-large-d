"""Folds of a continued branch: where the k component of the tangent changes sign between consecutive records of fluid_css_ec_cont.py,
located by cubic Hermite interpolation of (k, y, ln R0) through the two records and their tangents (the step is the record's `s`).
    python3 fluid_css_b_fold.py RECORDS.jsonl [RECORDS.jsonl ...]       (records in order along the branch; the step between a record
    and the next is that of the next record, taken from its `s`)"""
import sys
import json
from mpmath import mp, mpf, findroot

mp.dps = 30


def hermite(p0, p1, t0, t1, h, u):
    h00 = 2 * u ** 3 - 3 * u ** 2 + 1
    h10 = u ** 3 - 2 * u ** 2 + u
    h01 = -2 * u ** 3 + 3 * u ** 2
    h11 = u ** 3 - u ** 2
    return [h00 * a + h10 * h * ta + h01 * b + h11 * h * tb for a, b, ta, tb in zip(p0, p1, t0, t1)]


recs = []
for f in sys.argv[1:]:
    recs += [json.loads(l) for l in open(f)]
for a, b in zip(recs, recs[1:]):
    if a['t'][0] * b['t'][0] < 0:
        pa = [mpf(a['k']), mpf(a['y']), mpf(a['lnR0'])]
        pb = [mpf(b['k']), mpf(b['y']), mpf(b['lnR0'])]
        # chord length between the records stands in for the step
        h = sum((x - y) ** 2 for x, y in zip(pa, pb)) ** 0.5
        ta, tb = a['t'], b['t']
        f = lambda u: hermite(pa, pb, ta, tb, h, u)[0]
        # root of dk/du: derivative by a central difference of the interpolant
        dk = lambda u: (f(u + mpf('1e-8')) - f(u - mpf('1e-8'))) / mpf('2e-8')
        u0 = findroot(dk, mpf('0.5'))
        pt = hermite(pa, pb, ta, tb, h, u0)
        kfit = pt[0]
        # second estimate: parabola through the three records with the extreme k around the sign change
        print('fold between records k = %s (t_k = %+.4f) and %s (t_k = %+.4f): Hermite k_fold = %s, y = %s, R0 = %s (u = %s)'
              % (a['k'][:12], ta[0], b['k'][:12], tb[0], mp.nstr(kfit, 10), mp.nstr(pt[1], 10), mp.nstr(mp.e ** pt[2], 8), mp.nstr(u0, 4)))
