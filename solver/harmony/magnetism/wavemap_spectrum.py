"""l = 0 linearized spectrum of the explicit wave map f0 = 2 arctan(r/sqrt(d-2)) (corotational R^(d+1) -> S^d), any real d > 2.

Mode u = f0 + (T-t)^(-lam) v, v = r H(z), z = r^2, regular at 0 and smooth at the light cone z = 1 (Heun in z, singular points
0, 1, -(d-2), infinity; wavemap_symbolic.py checks the form against the mode equation of wavemap_ss.py):
  4 z (1-z) H'' + (2d + 4 - (4 lam + 10) z) H' - [(lam+1)(lam+2) - 8 (d-1)(d-2)/(d-2+z)^2] H = 0.
Left Frobenius series at z = 0 (H(0) = 1, exponents 0 and -d/2) and right series at z = 1 (exponent 0; the other exponent is
q = (d-1)/2 - lam, resonant at q = 1, 2, ..., i.e. lam = (d-3)/2 - k), both from the polynomial form of the equation, matched at z = zm:
W = H_L H_R' - H_L' H_R (not normalized, so that it keeps its poles). F(lam) = W prod_k (2k - (d-3-2 lam)) over the poles in the region
is entire; its zeros are the eigenvalues (a zero sitting on a pole is the resonance case, flagged). Unstable: Re lam > 0.
  wavemap_spectrum.py run --ds 3,4,12,100 --dps 40 --N 150 --zm 0.5 --out FILE [--procs 4] [--mutate=coef]
  wavemap_spectrum.py compare FILE_A FILE_B                      (A2: two precisions)
  wavemap_spectrum.py winding --ds 3,6,12 [--dps 30 --N 120]     (A4: argument principle on two boxes)
  wavemap_spectrum.py csv FILE_A FILE_B --out data/wavemap_spectrum.csv   (every real root on the scanned interval, run B value, |A - B|)
  wavemap_spectrum.py crosscheck --ds 3,4,6 [--dps 40 --n 140]  (A3: wavemap_ss.py machinery, numerical f0)
  --mutate=coef multiplies the potential by 1.01 (the gauge mode lam = 1 stops being exact: every check of it fails; the winding counts do not change).
  --mutate=pole (winding only) drops the pole factor of F: the poles of W in the box change the count, so it must exit 1.
"""
import sys, os, json, time, argparse
import mpmath as mp
from fractions import Fraction
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))


def parse_d(s):
    fr = Fraction(Decimal(str(s)))
    return mp.mpf(fr.numerator) / fr.denominator


class Prob:
    """Polynomial data of the z-equation for a given d (exact decimal) and potential factor kappa."""

    def __init__(self, d, dps, N, zm, kappa=1):
        mp.mp.dps = dps
        self.d = parse_d(d); self.dps = dps; self.N = N; self.zm = mp.mpf(zm)
        self.kappa = mp.mpf(kappa)
        self.a = self.d - 2

    def polys(self, lam):
        """(P2, P1, P0) in z, coefficient lists, for P2 H'' + P1 H' + P0 H = 0."""
        d, a = self.d, self.a
        q = [a * a, 2 * a, mp.mpf(1)]                    # (a + z)^2
        P2 = pmul([0, 4, -4], q)
        P1 = pmul([2 * d + 4, -(4 * lam + 10)], q)
        P0 = [-(lam + 1) * (lam + 2) * c for c in q]
        P0[0] += self.kappa * 8 * (d - 1) * (d - 2)
        return P2, P1, P0


def pmul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def pcompose_1mx(p):
    """coefficients of p(1 - x) in x."""
    out = [0] * len(p)
    for i, c in enumerate(p):
        for j in range(i + 1):
            out[j] += c * mp.binomial(i, j) * (-1)**j
    return out


def frob(Q2, Q1, Q0, N):
    """Series c_0 = 1, c_1.. of Q2 u H'' + ... with Q2[0] = 0: recurrence for the coefficient of u^n.
    c_{n+1} (n+1)(q2_1 n + q1_0) = -[ sum_{i>=2} q2_i (n+2-i)(n+1-i) c_{n+2-i} + sum_{i>=1} q1_i (n+1-i) c_{n+1-i} + sum_i q0_i c_{n-i} ]."""
    c = [mp.mpf(1) if not isinstance(Q1[0], mp.mpc) else mp.mpc(1)]
    for n in range(N - 1):
        acc = 0
        for i in range(2, len(Q2)):
            j = n + 2 - i
            if j >= 0: acc += Q2[i] * j * (j - 1) * c[j]
        for i in range(1, len(Q1)):
            j = n + 1 - i
            if j >= 0: acc += Q1[i] * j * c[j]
        for i in range(0, len(Q0)):
            j = n - i
            if j >= 0: acc += Q0[i] * c[j]
        den = (n + 1) * (Q2[1] * n + Q1[0])
        c.append(-acc / den)
    return c


def horner(c, x):
    v = 0; dv = 0
    for k in range(len(c) - 1, -1, -1):
        v = v * x + c[k]
    for k in range(len(c) - 1, 0, -1):
        dv = dv * x + k * c[k]
    return v, dv


def left_series(P, lam):
    P2, P1, P0 = P.polys(lam)
    return frob(P2, P1, P0, P.N)


def right_series(P, lam):
    """exponent-0 series in x = 1 - z: Q2 H_xx - Q1 H_x + Q0 H = 0 with Q = P(1-x)."""
    P2, P1, P0 = P.polys(lam)
    Q2 = pcompose_1mx(P2); Q1 = [-c for c in pcompose_1mx(P1)]; Q0 = pcompose_1mx(P0)
    return frob(Q2, Q1, Q0, P.N)


def pole_product(P, lam, lam_lo):
    """prod over k with (d-3)/2 - k >= lam_lo - 1 of (2k - (d-3-2 lam)): the poles of the right series in lam."""
    out = mp.mpf(1); k = 0
    while (P.d - 3) / 2 - k >= lam_lo - 1:
        out *= (2 * k - (P.d - 3 - 2 * lam)); k += 1
    return out


def Wron(P, lam):
    cL = left_series(P, lam); cR = right_series(P, lam)
    zm = P.zm
    vL, dvL = horner(cL, zm)
    vR, dvx = horner(cR, 1 - zm)
    return vL * (-dvx) - dvL * vR


def Ffun(P, lam, lam_lo=-12):
    """F is entire; at a pole of W exactly the recurrence divides by zero, so F is taken at lam + 10^-(dps-8) (F is smooth there and the
    relative accuracy of W x product does not degrade: the huge W and the tiny factor are both formed to full relative precision)."""
    try:
        return Wron(P, lam) * pole_product(P, lam, lam_lo)
    except ZeroDivisionError:
        lam = lam + mp.mpf(10)**(-(P.dps - 8))
        return Wron(P, lam) * pole_product(P, lam, lam_lo)


def gauge_left_err(P):
    """relative error of the left series at lam = 1 (values and slopes at zm and zm/2) against the exact r f0': H = 1/(1 + z/(d-2))."""
    c = left_series(P, mp.mpf(1))
    # the coefficients themselves are ill-conditioned (the exact series decays like a^-n, the rounding noise like 1^n), so the values
    # and slopes are compared at z = zm and zm/2, where the noise is summed against zm^n
    err = 0
    for z in (P.zm, P.zm / 2):
        v, dv = horner(c, z)
        ve = 1 / (1 + z / P.a); dve = -ve * ve / P.a
        err = max(err, abs(v - ve) / abs(ve), abs(dv - dve) / abs(dve))
    return err


def scan_roots(P, lo, hi, step, offset=mp.mpf('0.0123')):
    """sign changes of the real function F on a grid, refined by Illinois; flags roots within 1e-12 of a pole."""
    roots = []
    xs = []
    x = mp.mpf(lo) + offset
    while x < hi:
        xs.append(x); x += mp.mpf(step)
    vals = []
    for x in xs:
        try:
            vals.append(mp.re(Ffun(P, x)))
        except ZeroDivisionError:
            vals.append(None)
    for i in range(len(xs) - 1):
        if vals[i] is None or vals[i + 1] is None: continue
        if vals[i] * vals[i + 1] < 0:
            f = lambda t: mp.re(Ffun(P, t))
            r = mp.findroot(f, (xs[i], xs[i + 1]), solver='illinois', tol=mp.mpf(10)**(-(P.dps - 4)), maxsteps=200, verify=False)
            roots.append(r)
    return roots


def run_one(args):
    d, dps, N, zm, kappa, lo, hi, step = args
    t0 = time.time()
    P = Prob(d, dps, N, zm, kappa)
    rec = {'d': str(d), 'dps': dps, 'N': N, 'zm': str(zm), 'kappa': str(kappa)}
    rec['gauge_left_err'] = mp.nstr(gauge_left_err(P), 3)
    roots = scan_roots(P, lo, hi, step)
    out = []
    for r in roots:
        poles = [(P.d - 3) / 2 - k for k in range(0, 80)]
        near_pole = any(abs(r - p) < mp.mpf('1e-12') for p in poles)
        out.append({'lam': mp.nstr(r, dps - 6), 'near_pole': bool(near_pole)})
    rec['roots'] = out
    # root nearest 1, if the grid brackets it
    rec['seconds'] = round(time.time() - t0, 1)
    return rec


def cmd_run(a):
    kappa = '1.01' if a.mutate == 'coef' else '1'
    ds = a.ds.split(',')
    tasks = [(d, a.dps, a.N, a.zm, kappa, a.lo, a.hi, a.step) for d in ds]
    if a.procs > 1:
        import multiprocessing as m
        with m.get_context('spawn').Pool(a.procs) as pool:
            recs = pool.map(run_one, tasks, chunksize=1)
    else:
        recs = [run_one(t) for t in tasks]
    for r in recs:
        print('d = %-6s gauge_left_err %s  roots: %s  (%.0f s)' % (
            r['d'], r['gauge_left_err'], ' '.join(mp.nstr(mp.mpf(x['lam']), 16) + ('*' if x['near_pole'] else '') for x in r['roots']), r['seconds']), flush=True)
    if a.out:
        json.dump(recs, open(a.out, 'w'), indent=1)
    # A1 pass rule: left-series gauge error below 10^-(dps-10) at every d
    mp.mp.dps = 30
    bad = [r['d'] for r in recs if mp.mpf(r['gauge_left_err']) > mp.mpf(10)**(-(a.dps - 10))]
    ok1 = not bad
    # root nearest 1 equals 1 (not at odd d >= 5 where lam = 1 is a pole of the right series)
    ok2 = True
    for r in recs:
        d = parse_d(r['d'])
        res = (d - 3) / 2
        at_pole = abs(res - mp.nint(res)) < mp.mpf('1e-30') and mp.nint(res) >= 1
        rs = [mp.mpf(x['lam']) for x in r['roots'] if 0.9 < mp.mpf(x['lam']) < 1.1]
        if at_pole:
            continue
        good = bool(rs) and abs(rs[0] - 1) < mp.mpf(10)**(-int(0.6 * a.dps))
        if not good:
            ok2 = False; bad.append('root1@' + r['d'])
    print('A1 left-series gauge test (< 1e-%d):' % (a.dps - 10), 'PASS' if ok1 else 'FAIL', '| root nearest 1 equals 1 (< 1e-%d, not at poles):' % int(0.6 * a.dps),
          'PASS' if ok2 else 'FAIL', bad if bad else '')
    sys.exit(0 if (ok1 and ok2) else 1)


def tracked(rec, n=3):
    """gauge root (near 1) and the n largest roots below 0."""
    mp.mp.dps = 60
    rs = [mp.mpf(x['lam']) for x in rec['roots']]
    neg = sorted([r for r in rs if r < 0], reverse=True)[:n]
    return neg


def cmd_compare(a):
    mp.mp.dps = 60
    A = json.load(open(a.A)); B = json.load(open(a.B))
    ok = True
    print('A2: tracked stable roots, two precisions; pass: |A - B| < 1e-25 at every d, same number of roots found')
    for ra, rb in zip(A, B):
        ta, tb = tracked(ra, 4), tracked(rb, 4)
        n = min(len(ta), len(tb))
        diffs = [abs(ta[i] - tb[i]) for i in range(n)]
        good = n >= 3 and all(x < mp.mpf('1e-25') for x in diffs) and len(ra['roots']) == len(rb['roots'])
        ok &= good
        print('d = %-6s roots %d/%d  |A-B| = %s  values %s  %s' % (ra['d'], len(ra['roots']), len(rb['roots']), ' '.join(mp.nstr(x, 3) for x in diffs),
                                                         ' '.join(mp.nstr(x, 15) for x in tb[:3]), 'ok' if good else 'FAILED'))
    print('A2', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def winding_box(P, re0, re1, im1, m, lam_lo):
    pts = []
    for i in range(m): pts.append(mp.mpc(re0 + (re1 - re0) * i / m, -im1))
    for i in range(m): pts.append(mp.mpc(re1, -im1 + 2 * im1 * i / m))
    for i in range(m): pts.append(mp.mpc(re1 - (re1 - re0) * i / m, im1))
    for i in range(m): pts.append(mp.mpc(re0, im1 - 2 * im1 * i / m))
    vals = [Ffun(P, z, lam_lo) for z in pts]
    ph = [mp.arg(vals[(i + 1) % len(vals)] / vals[i]) for i in range(len(vals))]
    return sum(ph) / (2 * mp.pi), max(abs(x) for x in ph)


def cmd_winding(a):
    kappa = '1.01' if a.mutate == 'coef' else '1'
    ok = True
    print('A4: winding of F; boxes X = Re in [-6, 0.5] x |Im| <= 4, Y = Re in [0.25, 14] x |Im| <= 7, Z = Re in [1.5, 14] x |Im| <= 7 (no lam = 1)')
    for d in a.ds.split(','):
        P = Prob(d, a.dps, a.N, a.zm, kappa)
        lo = mp.mpf(-8)
        llo = 1000 if a.mutate == 'pole' else -12            # --mutate=pole drops the pole factor: poles of W inside a box change the count
        wx, mx = winding_box(P, mp.mpf(-6), mp.mpf('0.5'), mp.mpf(4), a.m, llo)
        wy, my = winding_box(P, mp.mpf('0.25'), mp.mpf(14), mp.mpf(7), a.m, llo)
        wz, mz = winding_box(P, mp.mpf('1.5'), mp.mpf(14), mp.mpf(7), a.m, llo)
        # real roots in X from the scan
        rts = [r for r in scan_roots(P, -6, 0.5, 0.05) if -6 < r < 0.5]
        good = (abs(wx - len(rts)) < 0.01 and abs(wy - 1) < 0.01 and abs(wz) < 0.01 and max(mx, my, mz) < 1)
        ok &= good
        print('d = %-6s X: %s (real roots %d)  Y: %s  Z: %s  max phase step %s  %s' % (
            d, mp.nstr(wx, 5), len(rts), mp.nstr(wy, 5), mp.nstr(wz, 5), mp.nstr(max(mx, my, mz), 3), 'ok' if good else 'FAILED'))
    print('A4', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


def cmd_crosscheck(a):
    """wavemap_ss.py machinery: f0 solved numerically (Newton from a perturbed start), left Taylor-stepped path, cone series; raw Wronskian
    times the full pole product (its own pole_factor stops at positive poles and its W is normalized, so neither is used)."""
    sys.path.insert(0, HERE)
    import wavemap_ss as ss
    ok = True
    mut = (a.mutate == 'coef')
    refs = json.load(open(a.ref)) if a.ref else None
    for d in a.ds.split(','):
        ss.configure(d, a.dps, a.n, mutate=mut)
        rec, nodes, g = ss.run('f0', ss.f0_start())
        # the repo's own control: f0 recovered
        e = ss.f0_exact()
        ctrl = abs(mp.mpf(rec['a']) - e['a']) < mp.mpf(10)**(-(a.dps // 2)) and abs(mp.mpf(rec['b']) - e['b']) < mp.mpf(10)**(-(a.dps // 2))
        P = Prob(d, a.dps, 10, '0.5')                  # only for the pole product
        rm = ss.RM

        def F(lam):
            vL, vpL = ss.left_mode(nodes, lam, ss.N, rm)
            vr = ss.lin_cone(g, lam, ss.N)
            vR, dvx = ss.evalser(vr, 1 - rm)
            return mp.re((vL * (-dvx) - vpL * vR) * pole_product(P, lam, -12))
        # start from my roots (file) if given, else scan
        starts = []
        if refs:
            for r in refs:
                if r['d'] == str(d):
                    starts = sorted([mp.mpf(x['lam']) for x in r['roots'] if mp.mpf(x['lam']) < 0], reverse=True)[:a.nroots]
        res = []
        for s in starts:
            try:
                lam = mp.findroot(F, (s + mp.mpf('1e-4'), s + mp.mpf('2e-4')), solver='secant', tol=mp.mpf(10)**(-(a.dps - 4)), verify=False, maxsteps=30)
                res.append((s, lam))
            except Exception as ex:
                res.append((s, None))
        good = ctrl and len(res) > 0 and all(l is not None and abs(l - s) < mp.mpf(a.tol) for s, l in res)
        ok &= good
        print('d = %-4s ss f0 control %s | ' % (d, ctrl) + ' '.join('(%s ss %s diff %s)' % (mp.nstr(s, 12), mp.nstr(l, 12) if l is not None else None, mp.nstr(abs(l - s), 3) if l is not None else None) for s, l in res),
              'ok' if good else 'FAILED', flush=True)
    print('A3', 'PASS' if ok else 'FAIL', '(pass: f0 control ok and |ss - own| < %s for the tracked roots)' % a.tol)
    sys.exit(0 if ok else 1)


def cmd_csv(a):
    import csv
    mp.mp.dps = 60
    A = json.load(open(a.A)); B = json.load(open(a.B))
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['d', 'rank_below_0', 'lambda', 'abs_diff_runs', 'at_pole', 'dps', 'N', 'source'])
        for ra, rb in zip(A, B):
            rs = [(mp.mpf(x['lam']), x['near_pole']) for x in rb['roots']]
            ra_s = [mp.mpf(x['lam']) for x in ra['roots']]
            neg = sorted([(l, p, i) for i, (l, p) in enumerate(rs) if l < 0], reverse=True)
            for n, (l, p, i) in enumerate(neg, 1):
                w.writerow([rb['d'], n, mp.nstr(l, 40), mp.nstr(abs(l - ra_s[i]), 3), p, rb['dps'], rb['N'],
                            'wavemap_spectrum.py run --dps %d --N %d --zm %s' % (rb['dps'], rb['N'], rb['zm'])])
            gl = [l for l, p in rs if l > 0.5]
            w.writerow([rb['d'], 'gauge', mp.nstr(gl[0], 40), mp.nstr(abs(gl[0] - [x for x in ra_s if x > 0.5][0]), 3), False, rb['dps'], rb['N'], 'lam = 1 exact'])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('cmd', choices=['run', 'compare', 'winding', 'crosscheck', 'csv'])
    ap.add_argument('A', nargs='?'); ap.add_argument('B', nargs='?')
    ap.add_argument('--ds', default='3,4,6'); ap.add_argument('--dps', type=int, default=40); ap.add_argument('--N', type=int, default=150)
    ap.add_argument('--zm', default='0.5'); ap.add_argument('--out', default=''); ap.add_argument('--procs', type=int, default=1)
    ap.add_argument('--lo', type=float, default=-8); ap.add_argument('--hi', type=float, default=6); ap.add_argument('--step', type=float, default=0.05)
    ap.add_argument('--mutate', default=''); ap.add_argument('--n', type=int, default=140)
    ap.add_argument('--m', type=int, default=60, help='points per side of a winding box'); ap.add_argument('--ref', default=''); ap.add_argument('--nroots', type=int, default=2); ap.add_argument('--tol', default='1e-20')
    a = ap.parse_args()
    a.mutate = a.mutate.replace('--mutate=', '')
    {'run': cmd_run, 'compare': cmd_compare, 'winding': cmd_winding, 'crosscheck': cmd_crosscheck, 'csv': cmd_csv}[a.cmd](a)


if __name__ == '__main__':
    main()
