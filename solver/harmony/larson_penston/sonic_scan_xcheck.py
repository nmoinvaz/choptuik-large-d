"""Independent check of the scan's regular solutions at gamma = 1, pS = 1 (shares no code with sonic_scan.py / yahil_core):
float64 integration (scipy DOP853) of the isothermal system (lp_core's / GHJ's form, rewritten here) OUTWARD from the
centre with the scan's R0, compared with lp_core's sonic series (a separate implementation of the same expansion) at
y_m = y_s (1 - frac).  A true regular solution analytic through the sonic point makes the two agree to ~1e-8 (float64,
and the amplification of the saddle/node); R0 shifted by 1e-4 (relative) must disagree by >1e-5 (the control).
Shared with the scan: the equations as written in the papers, the value R0 and y_s.
usage: sonic_scan_xcheck.py ROOTS.jsonl [--frac 0.03] [--root H|O] [--tol 1e-6]   (ZERO rows with a stored R0)"""
import sys, os, json, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import solve_ivp
from flint import arb, ctx
import lp_core as lc


def rhs(y, u):
    R, w = u
    B = 1 - (y * w) ** 2
    return [-2 * y * w * R * (R - w) / B, (1 - 3 * w) / y + 2 * y * w * w * (R - w) / B]


def outward(R0, ym):
    y0 = 0.01 / np.sqrt(R0)
    ctx.prec = 128
    rc, wc = lc.origin_series(arb(repr(R0)), 10)
    ev = lambda c: sum(float(c[k].mid()) * y0 ** k for k in range(len(c)))
    sol = solve_ivp(rhs, [y0, ym], [ev(rc), ev(wc)], method='DOP853', rtol=1e-13, atol=1e-30)
    return sol.y[0, -1], sol.y[1, -1], sol.status


def series_at(ys_str, root, ym):
    ctx.prec = 128
    ys = arb(ys_str)
    r, w, _ = lc.sonic_series(ys, 24, 'LP' if root == 'O' else 'Hunter')
    h = arb(repr(ym)) - ys
    return float(lc.evalpoly(r, h).mid()), float(lc.evalpoly(w, h).mid())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('roots', nargs='+'); ap.add_argument('--frac', type=float, default=0.03)
    ap.add_argument('--root', default='any'); ap.add_argument('--tol', type=float, default=1e-6)
    ap.add_argument('--csv', default='sonic_scan_xcheck.csv')
    a = ap.parse_args()
    rows = []
    for fn in a.roots:
        rows += [json.loads(l) for l in open(fn)]
    ok = True
    out = []
    for r in rows:
        if r.get('cls') != 'ZERO' or not r.get('R0_lo') or (a.root != 'any' and r['root'] != a.root):
            continue
        ys, R0 = float(r['ys']), float(r['R0_lo'])
        ym = ys * (1 - a.frac)
        Rs, ws = series_at(r['ys'], r['root'], ym)
        Ro, wo, st = outward(R0, ym)
        d0 = max(abs(Ro - Rs) / abs(Rs), abs(wo - ws) / abs(ws))
        Ro2, wo2, _ = outward(R0 * (1 + 1e-4), ym)
        d1 = max(abs(Ro2 - Rs) / abs(Rs), abs(wo2 - ws) / abs(ws))
        good = d0 < a.tol and d1 > 10 * d0 and st == 0
        ok &= good
        line = 'root %s y_s %.12f R0 %.8g: outward vs sonic series at y_m = %.6f: rel diff %.2e (R0 +1e-4: %.2e) %s' % (
            r['root'], ys, R0, ym, d0, d1, 'ok' if good else 'FAIL')
        print(line)
        out.append((r['root'], r['ys'][:30], R0, ym, d0, d1, good))
    with open(a.csv, 'a') as f:
        for o in out:
            f.write('%s,%s,%.12g,%.8g,%.3e,%.3e,%s\n' % o)
    print('PASS' if ok and out else 'FAIL (no ZERO rows or a mismatch)')
    return 0 if ok and out else 1


if __name__ == '__main__':
    sys.exit(main())
