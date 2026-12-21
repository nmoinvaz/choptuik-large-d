"""Contour counts of the mode determinant for one stored solution at one resolution, on the contours Z, S, L of CONTOURS (below).

    python3 fluid_css_counts_run.py LABEL K SOL.json RES OUT.csv [--mutate=NAME] [--zero=RE,IM] [--pole=RE,IM]

Appends one row per contour: solution, k, contour, N (sonic terms), res, count, wind_W, zeros (real zeros of W~ by sign changes
refined by brentq; complex ones are reported as a number only), accuracy check (largest |W/W_partner - 1| on 40 boundary
points, partner = the other numerics at the same matching point), largest phase step, halving mismatches.
"""
import sys
import csv
import json
import time
import numpy as np

import os
from flint import ctx
import fluid_css_det as fd
from fluid_css_core import use_precision
use_precision()
import fluid_css_count as cnt

ctx.prec = int(os.environ.get('FCS_PREC', ctx.prec))     # bits of the arb background (128 unless set)

CONTOURS = {'Z': (-0.3, 0.02, 7.0), 'S': (0.02, 14.0, 7.0), 'L': (0.02, 64.0, 24.0),
             'Y': (-0.3, 14.0, 7.0),      # Z and S in one box: no gap between them when a pole pushes the edge at 0.02
             'Y2': (-0.3, 20.0, 7.0)}     # the same, wide enough for the large Hunter B mode on leg 3 (up to about 20)


def partner_res(res):
    other = 'R2' if res == 'R1' else 'R1'
    r = dict(fd.RES[other])
    r.update(xm=fd.RES[res]['xm'], lfrac=fd.RES[res]['lfrac'], tn=fd.RES[res]['tn'])
    fd.RES[other + 'p'] = r
    return other + 'p'


def refine_zeros(solfile, res, mutate, bg, poles, grid_zeros, ez, ep):
    from scipy.optimize import brentq
    out = []
    for (a, b) in grid_zeros:
        m, _ = fd.build_model(solfile, res, mutate, 1.4 * abs(b) + 3.0, bg=bg)
        box = cnt.Box(m, a - 1.0, b + 1.0, 1.0, poles, ez, ep)
        u, l, _, _ = box.tilde(np.array([a, b], dtype=complex))
        lref = max(l)

        def g(x):
            uu, ll, _, _ = box.tilde(np.array([x + 0j]))
            return float(uu[0].real * np.exp(ll[0] - lref))
        out.append(brentq(g, a, b, xtol=1e-14, rtol=1e-14))     # raises if the refining model has no sign change there
    return out


def main():
    label, k, solfile, res, outcsv = sys.argv[1:6]
    mutate, ez, ep = None, [], []
    only = None
    for a in sys.argv[6:]:
        if a.startswith('--mutate='):
            mutate = a.split('=')[1]
        elif a.startswith('--zero='):
            re_, im_ = a.split('=')[1].split(',')
            ez.append(complex(float(re_), float(im_)))
        elif a.startswith('--pole='):
            re_, im_ = a.split('=')[1].split(',')
            ep.append(complex(float(re_), float(im_)))
        elif a.startswith('--only='):
            only = a.split('=')[1].split(',')
    t0 = time.time()
    kmax = float(np.hypot(64.0, 24.0)) + 3.0
    m, sol = fd.build_model(solfile, res, mutate, kmax)
    pres = partner_res(res)
    mp, _ = fd.build_model(solfile, pres, mutate, kmax)
    poles = m.poles(400)
    print('%s k=%s res %s built in %.1f s; kappa_m (first 4) %s; steps %d' % (label, k, res, time.time() - t0, np.round(poles[:4], 4), len(m.steps)), flush=True)
    rows = []
    for name, (a, b, y) in CONTOURS.items():
        if only and name not in only:
            continue
        t1 = time.time()
        # real-axis scan for the zero list (on this contour's range)
        box = cnt.Box(m, a, b, y, poles, ez, ep)
        n = int(min(1500, max(200, (b - a) * 12)))
        ks = np.linspace(a, b, n)
        u, l, uw, lw = box.tilde(ks.astype(complex))
        sg, bad = u.real, np.abs(u.imag) > 1e-6
        grid = [(ks[i], ks[i + 1]) for i in range(n - 1) if not bad[i] and not bad[i + 1] and sg[i] * sg[i + 1] < 0]
        zs = refine_zeros(solfile, res, mutate, m.bg, poles, grid, ez, ep)
        # keep the vertical edges 0.03 away from the zeros and poles
        a2, b2 = a, b
        for p in list(zs) + [p for p in poles if a - 0.1 < p < b + 0.1]:
            if abs(a2 - p) < 0.03:
                a2 = p + 0.03 if p > a2 else p - 0.03
            if abs(b2 - p) < 0.03:
                b2 = p + 0.03
        box = cnt.Box(m, a2, b2, y, poles, ez, ep)
        r = cnt.count_box(box)
        # accuracy: same matching point, other numerics
        pts = r['pts'][::max(1, len(r['pts']) // 40)]
        s1, l1 = cnt.eval_W(m, pts)
        s2, l2 = cnt.eval_W(mp, pts)
        acc = float(np.max(np.abs(s1 * np.exp(l1 - l2) / s2 - 1)))
        nreal = len([z for z in zs if a2 < z < b2])
        row = dict(solution=label, k=k, contour=name, box='[%g,%g]x[-%g,%g]' % (a2, b2, y, y), res=res, N=fd.RES[res]['ns'],
                   count=r['count'], wind_W=r['wind_W'], poles_inside=r['n_poles'], npts=r['npts'], maxstep=round(r['maxstep'], 3),
                   halving_mismatch=r['halving_mismatch'], acc_vs_partner='%.1e' % acc, n_real_zeros=nreal,
                   n_complex=r['count'] - nreal, zeros=';'.join('%.10f' % z for z in zs if a2 < z < b2),
                   lnW_max=round(r['lnW_range'][1], 1), mutate=mutate or '', planted=';'.join('%g%+gi' % (z.real, z.imag) for z in ez),
                   planted_poles=';'.join('%g%+gi' % (z.real, z.imag) for z in ep), seconds=round(time.time() - t1, 1))
        rows.append(row)
        print(json.dumps(row), flush=True)
        write_header = False
        try:
            open(outcsv).close()
        except FileNotFoundError:
            write_header = True
        with open(outcsv, 'a', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(row.keys()))
            if write_header:
                w.writeheader()
            w.writerow(row)


if __name__ == '__main__':
    main()
