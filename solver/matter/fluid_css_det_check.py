"""Controls of the mode determinant and its contour count (K1 to K10).  Each prints its deciding lines and exits 0 on
pass, 1 on fail; the mutated runs are expected to exit 1.

    python3 fluid_css_det_check.py k1 [--mutate=NAME]       EC k = 1/3: gauge zero 1 (1e-7), growing zero 2.8105525488 (1e-8), count 2 in S
    python3 fluid_css_det_check.py k2                       boxes isolating each EC zero: 1, 1, 0, 0
    python3 fluid_css_det_check.py k3                       planted zeros raise the count by exactly their number, inside the box only
    python3 fluid_css_det_check.py k4                       planted pole lowers the count by 1 inside the box only
    python3 fluid_css_det_check.py k6 [SOL.json]           candidate poles are poles: W alone winds -1 round the first, residues finite and equal on both sides
    python3 fluid_css_det_check.py k7 COUNTS.csv            R1 and R2 zeros agree to 1e-8
    python3 fluid_css_det_check.py k8 COUNTS.csv TABLE...   zeros against step 1's collocation tables (1e-6 relative)
"""
import sys
import os
import csv
import json
import numpy as np

import fluid_css_det as fd
from fluid_css_core import use_precision
use_precision()
import fluid_css_count as cnt
from scipy.optimize import brentq

# FCS_RAW is a clone of the raw-data repository (default beside this checkout)
RAW = os.environ.get('FCS_RAW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'choptuik-large-d-raw'))
EC = os.path.join(RAW, 'AC78-sprite2', 'ec', 'ec_k13_za05_d20.json')
KAPPA_EC = 2.8105525488


def zeros_real(m, poles, a, b, n=400):
    box = cnt.Box(m, a, b, 1.0, poles)
    ks = np.linspace(a, b, n)
    u, l, _, _ = box.tilde(ks.astype(complex))
    sg = u.real
    out = []
    for i in range(n - 1):
        if sg[i] * sg[i + 1] < 0:
            m2, _ = fd.build_model(EC, m.res_name, m.mutate, 1.4 * ks[i + 1] + 3.0, bg=m.bg)
            bx = cnt.Box(m2, a, b, 1.0, poles)
            lref = max(bx.tilde(np.array([ks[i], ks[i + 1]], dtype=complex))[1])
            out.append(brentq(lambda x: float(bx.tilde(np.array([x + 0j]))[0][0].real * np.exp(bx.tilde(np.array([x + 0j]))[1][0] - lref)),
                              ks[i], ks[i + 1], xtol=1e-14, rtol=1e-14))
    return out


def model(res, mutate=None, kmax=18.0, sol=None):
    m, _ = fd.build_model(sol or EC, res, mutate, kmax)
    m.res_name = res
    return m


def opt(args, name):
    for a in args:
        if a.startswith('--%s=' % name):
            return a.split('=')[1]
    return None


def k1(args):
    mut = opt(args, 'mutate')
    ok = True
    for res in ('R1', 'R2'):
        m = model(res, mut)
        poles = m.poles(400)
        zs = zeros_real(m, poles, 0.02, 14.0)
        r = cnt.count_box(cnt.Box(m, 0.02, 14.0, 7.0, poles))
        print('K1 %s mutate=%s real zeros in (0.02, 14): %s ; count in S = %d' % (res, mut, ['%.10f' % z for z in zs], r['count']))
        g = [z for z in zs if abs(z - 1) < 0.2]
        e = [z for z in zs if abs(z - KAPPA_EC) < 0.2]
        good = len(zs) == 2 and g and e and abs(g[0] - 1) < 1e-7 and abs(e[0] - KAPPA_EC) < 1e-8 and r['count'] == 2
        print('   gauge zero error %s ; EC zero error %s ; %s' % (('%.2e' % abs(g[0] - 1)) if g else 'no zero near 1',
                                                              ('%.2e' % abs(e[0] - KAPPA_EC)) if e else 'no zero near 2.81', 'PASS' if good else 'FAIL'))
        ok = ok and bool(good)
    return ok


def counts_in(m, poles, a, b, y, **kw):
    return cnt.count_box(cnt.Box(m, a, b, y, poles, **kw))['count']


def k2(args):
    m = model('R1')
    poles = m.poles(400)
    cases = [((0.5, 1.5, 3.0), 1), ((2.0, 3.5, 3.0), 1), ((1.5, 2.0, 3.0), 0), ((3.5, 14.0, 7.0), 0)]
    ok = True
    for (a, b, y), want in cases:
        c = counts_in(m, poles, a, b, y)
        print('K2 box [%g, %g] x [-%g, %g]: count %d (expected %d) %s' % (a, b, y, y, c, want, 'ok' if c == want else 'FAIL'))
        ok = ok and c == want
    return ok


def k3(args):
    m = model('R1')
    poles = m.poles(400)
    ok = True
    base = counts_in(m, poles, 0.02, 14.0, 7.0)
    print('K3 base count in S: %d' % base)
    for zs, want_in in [([3.4 + 0j], 1), ([6.5 + 1.5j, 6.5 - 1.5j], 2), ([20 + 0j], 0), ([3.4 + 0j, 8 + 0j, 6.5 + 1.5j, 6.5 - 1.5j], 4), ([-0.1 + 0j], 0)]:
        c = counts_in(m, poles, 0.02, 14.0, 7.0, extra_zeros=zs)
        print('K3 planted %s: count %d (expected %d) %s' % (zs, c, base + want_in, 'ok' if c == base + want_in else 'FAIL'))
        ok = ok and c == base + want_in
    # planted zero seen in the other contour too
    c = counts_in(m, poles, -0.3, 0.02, 7.0, extra_zeros=[-0.1 + 0j])
    print('K3 planted -0.1 in Z: count %d (expected 1) %s' % (c, 'ok' if c == 1 else 'FAIL'))
    ok = ok and c == 1
    return ok


def k4(args):
    m = model('R1')
    poles = m.poles(400)
    base = counts_in(m, poles, 0.02, 14.0, 7.0)
    ok = True
    for ps, want in [([6.5 + 1.5j], base - 1), ([20 + 0j], base), ([6.5 + 1.5j, 6.5 - 1.5j], base - 2)]:
        c = counts_in(m, poles, 0.02, 14.0, 7.0, extra_poles=ps)
        print('K4 planted pole %s: count %d (expected %d) %s' % (ps, c, want, 'ok' if c == want else 'FAIL'))
        ok = ok and c == want
    return ok


def k6(args):
    m = model('R1', None, 4.0, args[0] if args else None)
    poles = m.poles(400)
    kp = poles[0]
    # a box that holds the pole and no zero (the nearest zero is 0.09 away in the Hunter B k = 0.1 case)
    box = cnt.Box(m, kp - 0.05, kp + 0.05, 0.5, poles)
    r = cnt.count_box(box)
    print('K6 first candidate pole kappa_1 = %.6f: wind(W alone) = %d, zeros of W~ = %d (expected -1 and 0)' % (kp, r['wind_W'], r['count']))
    ok = r['wind_W'] == -1 and r['count'] == 0
    rels = []
    for eps in (1e-3, 1e-4):
        s_, l = m.W(np.array([kp - eps, kp + eps], dtype=complex))
        w = s_.real * np.exp(l)
        res = np.array([w[0] * (-eps), w[1] * eps])
        rel = abs(res[0] - res[1]) / abs(res[1])
        rels.append(rel)
        print('   residue W (kappa - kappa_1) at kappa_1 -+ %g: %.6e and %.6e, relative difference %.2e' % (eps, res[0], res[1], rel))
    # the two sides of a simple pole give the same residue up to O(eps): the difference must shrink in proportion to eps
    good = rels[1] < 1e-2 and abs(res[1]) > 1e-12 and (rels[0] / rels[1] > 5 or rels[1] < 1e-9)
    print('   difference ratio for eps 1e-3 / 1e-4: %.1f (a simple pole: about 10) %s' % (rels[0] / max(rels[1], 1e-300), 'ok' if good else 'FAIL'))
    return ok and good


def parse_zeros(s):
    return [float(t) for t in s.split(';') if t]


def k7(args):
    rows = list(csv.DictReader(open(args[0])))
    ok = True
    worst = 0.0
    for r in rows:
        if r['res'] != 'R1':
            continue
        r2 = [q for q in rows if q['res'] == 'R2' and q['solution'] == r['solution'] and q['k'] == r['k'] and q['contour'] == r['contour']][0]
        z1, z2 = parse_zeros(r['zeros']), parse_zeros(r2['zeros'])
        if len(z1) != len(z2) or r['count'] != r2['count']:
            print('K7 %s k=%s %s: different counts/zeros R1 %s R2 %s FAIL' % (r['solution'], r['k'], r['contour'], r['count'], r2['count']))
            ok = False
            continue
        for a, b in zip(z1, z2):
            worst = max(worst, abs(a - b))
    print('K7 largest |zero(R1) - zero(R2)| over all rows of %s: %.2e (threshold 1e-8) %s' % (args[0], worst, 'ok' if worst < 1e-8 else 'FAIL'))
    return ok and worst < 1e-8


def k8(args):
    rows = list(csv.DictReader(open(args[0])))
    ok = True
    worst = 0.0
    ref = {}
    for tf in args[1:]:
        lab = 'A' if 'kappa_A' in tf else 'B'
        for r in json.load(open(tf)):
            kk = float('%.4g' % float(r['k']))
            ref.setdefault((lab, kk), []).extend(r['growing_b'])
    for r in rows:
        if r['res'] != 'R1' or r['contour'] != 'L' or r['solution'] == 'EC':
            continue
        kk = float(r['k'])
        zs = [z for z in parse_zeros(r['zeros']) if z > 1.5]
        want = sorted(ref[(r['solution'], kk)])
        got = sorted(zs)
        if len(want) != len(got):
            print('K8 %s k=%s: %d zeros above 1.5 against %d collocation modes FAIL' % (r['solution'], r['k'], len(got), len(want)))
            ok = False
            continue
        for a, b in zip(got, want):
            rel = abs(a - b) / b
            worst = max(worst, rel)
            print('K8 %s k=%s: determinant %.10f, collocation (N=160/200) %.10f, relative difference %.1e' % (r['solution'], r['k'], a, b, rel))
    print('K8 largest relative difference %.2e (threshold 1e-6) %s' % (worst, 'ok' if worst < 1e-6 else 'FAIL'))
    return ok and worst < 1e-6


if __name__ == '__main__':
    cmd = sys.argv[1]
    f = dict(k1=k1, k2=k2, k3=k3, k4=k4, k6=k6, k7=k7, k8=k8)[cmd]
    ok = f(sys.argv[2:])
    print('RESULT %s: %s' % (cmd, 'PASS' if ok else 'FAIL'))
    sys.exit(0 if ok else 1)
