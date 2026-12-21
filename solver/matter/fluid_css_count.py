"""Argument-principle count of the zeros of the mode determinant W(kappa) of fluid_css_det.py in rectangles of the kappa plane.

    python3 fluid_css_count.py count SOL.json --res=R1 --box=A,B,Y [--mutate=NAME] [--zero=RE,IM ...] [--pole=RE,IM ...]
    python3 fluid_css_count.py zeros SOL.json --res=R1 --range=A,B

W~ = W prod_{kappa_m inside} (kappa - kappa_m) is entire in the box (the sonic-resonance poles removed; W alone winds by
-(number of poles inside) + zeros).  --zero / --pole multiply / divide W~ by (kappa - kappa_0): the planted-truth controls.
Sampling (notes/MODE_COUNT.md): every interval is bisected until the phase step of W~ is at most pi/4, the change of ln|W~|
at most pi/2 and (alias rule) interval length x the largest local scale |d ln|W~|| / h over 3 intervals each side at most
pi/2; every interval with a step above pi/8 is then halved once and the two halves must add up to the whole.
"""
import sys
import json
import numpy as np

import fluid_css_det as fd

CHUNK = 300


def eval_W(model, pts):
    """(unit phase, ln|W|) of W at the complex points."""
    sg = np.empty(len(pts), dtype=complex)
    lg = np.empty(len(pts))
    for i in range(0, len(pts), CHUNK):
        s, l = model.W(pts[i:i + CHUNK])
        sg[i:i + CHUNK] = s
        lg[i:i + CHUNK] = l
    return sg, lg


class Box:
    def __init__(self, model, a, b, y, poles, extra_zeros=(), extra_poles=(), yc=0.0):
        self.m = model
        self.a, self.b, self.y, self.yc = a, b, y, yc
        self.poles_in = [p for p in poles if a < p < b]
        self.ez = list(extra_zeros)
        self.ep = list(extra_poles)

    def tilde(self, pts):
        """(unit phase of W~, ln|W~|, unit phase of W alone, ln|W|) at pts"""
        sg, lg = eval_W(self.m, pts)
        u, l = sg.copy(), lg.copy()
        for p in self.poles_in:
            d = pts - p
            u = u * d / np.abs(d)
            l = l + np.log(np.abs(d))
        for z in self.ez:
            d = pts - z
            u = u * d / np.abs(d)
            l = l + np.log(np.abs(d))
        for z in self.ep:
            d = pts - z
            u = u / (d / np.abs(d))
            l = l - np.log(np.abs(d))
        return u, l, sg, lg

    def corners(self):
        a, b, y, c = self.a, self.b, self.y, self.yc
        return [complex(a, c - y), complex(b, c - y), complex(b, c + y), complex(a, c + y), complex(a, c - y)]


def dphi(u):
    r = u[1:] / u[:-1]
    return np.angle(r)


def count_box(box, s0=0.3, maxpts=20000, log=None):
    cs = box.corners()
    pts = []
    for p, q in zip(cs[:-1], cs[1:]):
        n = max(2, int(np.ceil(abs(q - p) / s0)))
        pts.extend(list(p + (q - p) * np.arange(n) / n))
    pts.append(cs[-1])
    pts = np.array(pts, dtype=complex)
    u, l, uw, lw = box.tilde(pts)
    while True:
        dp = dphi(u)
        dp_w = dphi(uw)
        dl = np.abs(np.diff(l))
        h = np.abs(np.diff(pts))
        scale = dl / h
        nb = np.zeros_like(scale)
        for s in range(-3, 4):
            sh = np.roll(scale, s)
            nb = np.maximum(nb, sh)
        flag = (np.abs(dp) > np.pi / 4) | (np.abs(dp_w) > np.pi / 4) | (dl > np.pi / 2) | (h * nb > np.pi / 2)
        if not flag.any() or len(pts) > maxpts:
            break
        idx = np.nonzero(flag)[0]
        mids = (pts[idx] + pts[idx + 1]) / 2
        um, lm, uwm, lwm = box.tilde(mids)
        # insert (from the end so indices stay valid)
        pts = np.insert(pts, idx + 1, mids)
        u = np.insert(u, idx + 1, um)
        l = np.insert(l, idx + 1, lm)
        uw = np.insert(uw, idx + 1, uwm)
        lw = np.insert(lw, idx + 1, lwm)
    dp = dphi(u)
    dp_w = dphi(uw)
    # halving check
    big = np.nonzero((np.abs(dp) > np.pi / 8) | (np.abs(dp_w) > np.pi / 8))[0]
    mism = 0
    if len(big):
        mids = (pts[big] + pts[big + 1]) / 2
        um, lm, uwm, lwm = box.tilde(mids)
        for j, i in enumerate(big):
            s1 = np.angle(um[j] / u[i]) + np.angle(u[i + 1] / um[j])
            s2 = np.angle(uwm[j] / uw[i]) + np.angle(uw[i + 1] / uwm[j])
            if abs(s1 - dp[i]) > 1e-6 or abs(s2 - dp_w[i]) > 1e-6:
                mism += 1
    wind = dp.sum() / (2 * np.pi)
    wind_w = dp_w.sum() / (2 * np.pi)
    return dict(count=int(round(wind)), wind=float(wind), wind_W=int(round(wind_w)), n_poles=len(box.poles_in),
                npts=len(pts), maxstep=float(np.abs(dp).max()), maxstep_W=float(np.abs(dp_w).max()), halving_checked=int(len(big)),
                halving_mismatch=int(mism), lnW_range=(float(l.min()), float(l.max())), pts=pts, lw=lw)


def real_zeros(model, a, b, poles, n=600, extra_zeros=(), extra_poles=()):
    """Zeros on the real axis of W~ in (a, b): sign changes of the real function W~(kappa), refined by brentq."""
    from scipy.optimize import brentq
    ks = np.linspace(a, b, n)
    box = Box(model, a, b, 1.0, poles, extra_zeros, extra_poles)

    def f(x):
        u, l, uw, lw = box.tilde(np.array([x + 0j]))
        return float(u[0].real * 1.0), float(l[0])
    # sign of W~ on the grid
    u, l, uw, lw = box.tilde(ks.astype(complex))
    sg = u.real
    bad = np.abs(u.imag) > 1e-6
    out = []
    for i in range(len(ks) - 1):
        if bad[i] or bad[i + 1]:
            continue
        if sg[i] * sg[i + 1] < 0:
            lref = max(l[i], l[i + 1])

            def g(x):
                uu, ll, _, _ = box.tilde(np.array([x + 0j]))
                return float(uu[0].real * np.exp(ll[0] - lref))
            try:
                out.append(brentq(g, ks[i], ks[i + 1], xtol=1e-14, rtol=1e-14))
            except Exception:
                out.append(0.5 * (ks[i] + ks[i + 1]))
    return out


def muller(fun, z0, z1, z2, tol=1e-13, maxit=60):
    f0, f1, f2 = fun(z0), fun(z1), fun(z2)
    for _ in range(maxit):
        h1, h2 = z1 - z0, z2 - z1
        d1, d2 = (f1 - f0) / h1, (f2 - f1) / h2
        a = (d2 - d1) / (h2 + h1)
        b = a * h2 + d2
        disc = np.sqrt(b * b - 4 * a * f2 + 0j)
        den = b + disc if abs(b + disc) > abs(b - disc) else b - disc
        dz = -2 * f2 / den
        z3 = z2 + dz
        z0, z1, z2 = z1, z2, z3
        f0, f1, f2 = f1, f2, fun(z3)
        if abs(dz) < tol * max(1.0, abs(z3)):
            break
    return z2


def complex_zeros(model, box, count, depth=0):
    """Locate `count` zeros of W~ in the box by recursive subdivision (argument principle) and Muller's method."""
    res = count_box(box)
    n = res['count']
    if n == 0:
        return []
    w, hgt = box.b - box.a, 2 * box.y
    if (w < 2e-2 and hgt < 2e-2) or depth > 14:
        c = complex((box.a + box.b) / 2, 0.0)

        def fun(z):
            u, l, _, _ = box.tilde(np.array([z]))
            return u[0] * np.exp(l[0] - 0)
        zc = muller(fun, c, c + 1e-3, c + 1e-3j)
        return [zc] * n
    # split the longer side
    outs = []
    if w >= hgt:
        mid = (box.a + box.b) / 2
        for (a, b) in ((box.a, mid), (mid, box.b)):
            sub = Box(box.m, a, b, box.y, [p for p in box.poles_in if a < p < b], box.ez, box.ep)
            outs += complex_zeros(model, sub, None, depth + 1)
    else:
        # box is symmetric in Im; split into Im > 0 and Im < 0 parts is not supported by Box: use the shifted-centre version
        raise NotImplementedError('square box with a complex pair: subdivide by hand')
    return outs


def parse(argv):
    o = dict(res='R1', box=None, range=None, mutate=None, zero=[], pole=[], kmax=None, out=None)
    for a in argv:
        if a.startswith('--res='):
            o['res'] = a.split('=')[1]
        elif a.startswith('--box='):
            o['box'] = [float(t) for t in a.split('=')[1].split(',')]
        elif a.startswith('--range='):
            o['range'] = [float(t) for t in a.split('=')[1].split(',')]
        elif a.startswith('--mutate='):
            o['mutate'] = a.split('=')[1]
        elif a.startswith('--zero='):
            re_, im_ = a.split('=')[1].split(',')
            o['zero'].append(complex(float(re_), float(im_)))
        elif a.startswith('--pole='):
            re_, im_ = a.split('=')[1].split(',')
            o['pole'].append(complex(float(re_), float(im_)))
        elif a.startswith('--kmax='):
            o['kmax'] = float(a.split('=')[1])
    return o


def main():
    cmd, solfile = sys.argv[1], sys.argv[2]
    o = parse(sys.argv[3:])
    if cmd == 'count':
        a, b, y = o['box']
        kmax = o['kmax'] or float(np.hypot(max(abs(a), abs(b)), y)) + 1.0
        m, sol = fd.build_model(solfile, o['res'], o['mutate'], kmax)
        poles = m.poles(400)
        box = Box(m, a, b, y, [p for p in poles], o['zero'], o['pole'])
        r = count_box(box)
        print('k = %g  box [%g, %g] x [-%g, %g]  res %s  poles inside: %s' % (m.k, a, b, y, y, o['res'], np.round(box.poles_in, 4)))
        print('count (zeros of W~) = %d  (wind %.6f)  wind(W alone) = %d  points %d  max step %.3f  halving checks %d mismatches %d  ln|W~| in [%.2f, %.2f]'
              % (r['count'], r['wind'], r['wind_W'], r['npts'], r['maxstep'], r['halving_checked'], r['halving_mismatch'], *r['lnW_range']))
    elif cmd == 'zeros':
        a, b = o['range']
        m, sol = fd.build_model(solfile, o['res'], o['mutate'], max(abs(a), abs(b)) + 1.0)
        poles = m.poles(400)
        z = real_zeros(m, a, b, poles, extra_zeros=o['zero'], extra_poles=o['pole'])
        print('real zeros in (%g, %g):' % (a, b), ['%.12f' % t for t in z])


if __name__ == '__main__':
    from fluid_css_core import use_precision
    use_precision()
    main()
