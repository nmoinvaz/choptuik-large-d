"""one_strength.py: which echoing solution a collapse ends on when only one strength is tuned (#1331; notes/WHICH_SOLUTION.md).

    one_strength.py ray  BASE LO HI --in=DIR --out=DIR     (edge on the light ray from R1: bracket and the cone it leaves)
    one_strength.py fix  BASE LO HI --in=DIR --cone=FILE --out=DIR [--J=80 --c=.25 --d=.05 --floor=1]
                                                         (edge law fixed in advance: one bisection to the end)
    one_strength.py recone BASE LO HI --cone=FILE --save=FILE  (the cone traced again from the history of the two ends)
    one_strength.py run  BASE P --in=DIR [--cone=FILE] ... (one run: its peaks and echo lengths)
    one_strength.py check --in=DIR --cone=FILE [--mutate=floor|drop|noise]  (exit 1 on a missed bar)
    one_strength.py drift --in=DIR --cone=FILE [--base=s1_c_2.txt] [--selftest] [--mutate=growth]
                                                         (does the drift move by ln 10/ln 3.3 half echoes per decade of u* shift?)

D = n + 2 = 12 (n = 10).  The collapse of a real massless scalar field on one polynomial grid x = r/s(u) in [0, 1]:
F(tau, x) = phi, F_tau = s phid + (w - b x) F_x, ds/du = -b, dtau = du/s, delta = -2 int r phi_r^2,
w = (n - 1)/2 int_0^1 t^(n - 2) e(x t) dt with e = exp(-delta), g = 2 w/e, s phid = (n/2) int_0^1 t^(n/2 - 1) (w F_x)(x t) dt.
The edge x = 1 is a characteristic when b >= w(1): nothing enters there and no condition is set (Hernanz 2026, sect. 2.2
for D = 4: the anchor is an ingoing null ray).  With --floor=1 the edge speed is b = max(law, w(1)), so that holds at every step.
BASE is a file of rows `r phi S h` with a first line `# R1 value`; the data are phi + p S h on r <= s.
--flat=X ends a run that has crossed twice as a fade when 1 - g is below X everywhere (the field has left and the edge runs in on a null ray).
With --final=1 a run's side is its ending alone: collapse +1, fade -1, steps and past u* 0.  --q=auto takes q of the
aim from the last three crossings, kept between .15 and .40.
Without it a run's side is the first peak of 1 - g outside [low, high] after the swings the data's own solution fills: above +1, below -1;
a run that ends in between has side 0.  The cone is (u, ln r_c, u*): the past light cone of the end point, traced backward
along the history of a run, and the edge follows (1 + d) times it."""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

N = 10
CFG = dict(J=80, c=.25, d=.05, low=.02, high=.1, floor=0, q=.30283, end=30, per=2.38919)
INDIR = ["."]


def bary(x, w, t):
    D = t[:, None] - x[None, :]
    hit = np.abs(D) < 1e-300
    D[hit] = 1
    Q = w / D
    L = Q / Q.sum(1, keepdims=True)
    r = hit.any(1)
    L[r] = hit[r]
    return L


class Grid:
    def __init__(s, J, n=N):
        s.J, s.n = J, n
        k = np.arange(J + 1)
        s.x = X = np.sin(np.pi * k / (2 * J)) ** 2
        s.w = (-1.0) ** k
        s.w[[0, -1]] *= .5
        D = np.zeros((J + 1, J + 1))
        for i in range(J + 1):
            for j in range(J + 1):
                if i != j:
                    D[i, j] = s.w[j] / s.w[i] / np.sin(np.pi * (i - j) / (2 * J)) / np.sin(np.pi * (i + j) / (2 * J))
            D[i, i] = -D[i].sum()
        s.D = D
        t, p = np.polynomial.legendre.leggauss(J + 12)
        t, p = (t + 1) / 2, p / 2

        def mean(m):
            return np.array([(p * t ** m) @ bary(X, s.w, X[i] * t) for i in range(J + 1)])
        s.A1, s.Aw, s.Ap = mean(1), mean(n - 2), mean(n // 2 - 1)

    def eval(s, F, drop=0):
        Fx = s.D @ F
        e = np.exp(2 * s.x ** 2 * (s.A1 @ Fx ** 2)) if not drop else np.ones_like(F)
        w = (s.n - 1) / 2 * (s.Aw @ e)
        return Fx, w, 2 * w / e, s.n / 2 * (s.Ap @ (w * Fx))


_GRIDS, _BASES = {}, {}


def grid(J):
    if J not in _GRIDS:
        _GRIDS[J] = Grid(J)
    return _GRIDS[J]


def base(name):
    if name not in _BASES:
        path = os.path.join(INDIR[0], name)
        R1 = float(next(l for l in open(path) if l.startswith("# R1")).split()[2])
        _BASES[name] = (np.loadtxt(path, comments="#").T, R1)
    return _BASES[name]


def at(B, v, t):
    r = B[0]
    out = np.empty(len(t))
    for i, y in enumerate(t):
        a = min(max(np.searchsorted(r, y) - 6, 0), len(r) - 12)
        X = r[a:a + 12]
        L = np.array([np.prod([(y - X[m]) / (X[j] - X[m]) for m in range(12) if m != j]) for j in range(12)])
        out[i] = L @ v[a:a + 12]
    return out


class Template:
    """ln r_c as a function of the time to go T = u* - u, from the first period of a cone and the echo period in ln T (ext: past the
    cone's own start, T above u* - u_first, the table's end slope is continued; without it the periodic rule gives a jump there):
    r_c(T) = T h(ln T) with h periodic, so ln G(T e^per) = ln G(T) + per; the period is closed on the cone's own data"""

    def __init__(s, cone, per, ext=0):
        T = cone[2] - np.asarray(cone[0])
        s.hi = T[0]
        s.ext = ext
        for _ in range(8):
            per = float(np.interp(s.hi, T[::-1], cone[1][::-1]) - np.interp(s.hi * np.exp(-per), T[::-1], cone[1][::-1]))
        s.per = per
        k = T >= s.hi * np.exp(-per) * .9
        s.T, s.L = T[k][::-1], np.asarray(cone[1])[k][::-1]

    def f(s, T):
        if s.ext and T > s.hi:
            return float(s.L[-1] + (T - s.hi) * (s.L[-1] - s.L[-2]) / (s.T[-1] - s.T[-2]))
        m = np.floor(np.log(s.hi / T) / s.per)
        return float(np.interp(T * np.exp(m * s.per), s.T, s.L) - m * s.per)

    def mp(s, T):
        import gmpy2
        from gmpy2 import mpfr
        if s.ext and T > s.hi:
            return mpfr(float(s.L[-1])) + (T - mpfr(s.hi)) * mpfr(float((s.L[-1] - s.L[-2]) / (s.T[-1] - s.T[-2])))
        per = mpfr(s.per)
        m = int(np.floor(float(gmpy2.log(mpfr(s.hi) / T) / per)))
        Tp = T * gmpy2.exp(m * per)
        i = min(max(int(np.searchsorted(s.T, float(Tp))) - 1, 0), len(s.T) - 2)
        a, b = mpfr(float(s.T[i])), mpfr(float(s.T[i + 1]))
        return mpfr(float(s.L[i])) + (Tp - a) / (b - a) * (mpfr(float(s.L[i + 1])) - mpfr(float(s.L[i]))) - m * per


QLO, QHI = .15, .40


def measured_q(zs, q, auto=False):
    """q from the last three crossings once there are three (kept between QLO and QHI with auto), else the given q"""
    if len(zs) >= 3:
        q = (zs[-1] - zs[-2]) / (zs[-2] - zs[-3])
        if auto:
            q = min(max(float(q), QLO), QHI)
    return q


def reaim(zs, q, auto=False):
    """the end time aimed at from the last crossings: q is measured from the last three once there are three"""
    q = measured_q(zs, q, auto)
    return zs[-1] + (zs[-1] - zs[-2]) * q / (1 - q)


def run(name, p, cfg=None, cone=None, keep=False):
    """one collapse; cone = (u, ln r_c, u*) or None (the edge is then the light ray from R1).  With aim = 1 the cone is
    the Template of its first period aimed at u*, and u* is aimed anew at every crossing after the second (aim = 2: not
    aimed anew, u* + ushift throughout)"""
    cf = dict(CFG, **(cfg or {}))
    INDIR[0] = cf.get("in", INDIR[0])
    J, c, d, floor, end = cf["J"], cf["c"], cf["d"], cf["floor"], cf["end"]
    ff = cf.get("floorf", 1.0)
    G = grid(J)
    B, R1 = base(name)
    m = 1 + d if cone is not None else 1.0
    aim = cf.get("aim", 0)
    aims = []
    if aim:
        tpl = Template(cone, cf["per"], cf.get("ext", 0))
        q0 = float(np.exp(-tpl.per / 2))
        us = cone[2] + cf.get("ushift", 0.0)
        cone = (cone[0], cone[1], us)
    s = R1 * m if cone is None else m * np.exp(tpl.f(us) if aim else cone[1][0])
    F = at(B, B[1], s * G.x) + p * at(B, B[2], s * G.x)
    row = bary(G.x, G.w, np.array([1 / m]))[0]
    inner = G.x <= 1 / m + 1e-9
    u = 0.0
    last = None
    zs, pk, peak, hist, slack, snaps = [], [], 0.0, [], 9.0, []
    pmask = [G.x <= 2, G.x <= .5 / m, G.x <= 1e-9] if cf.get("probe") else []
    ppeak, pp = [0.0] * len(pmask), [[] for _ in pmask]
    n = 0
    dt = float(np.float32(c * np.diff(G.x).min() * 4 / 6)) * 6

    def target(u):
        if aim:
            return tpl.f(max(us - u, 1e-300))
        return np.interp(u, cone[0], cone[1]) if u <= cone[0][-1] else cone[1][-1] + np.log((cone[2] - u) / (cone[2] - cone[0][-1]))

    def rhs(F, s, u):
        Fx, w, g, ph = G.eval(F, cf.get("drop", 0))
        b = m * (row @ w) + (np.log(s / m) - target(u) if cone is not None else 0.0)
        if floor:
            b = max(b, w[-1] * ff)
        return ph + (w - b * G.x) * Fx, -b * s, w, g, b, Fx[0]

    with np.errstate(all="ignore"):
        while True:
            if cone is not None and u >= (us if aim else cone[2]):
                why = "past u*"
                break
            k1, s1, w, g, b, cen = rhs(F, s, u)
            o = (1 - g)[inner].max()
            ppeak = [max(x, (1 - g)[k].max()) for x, k in zip(ppeak, pmask)]
            cen = cen / s
            slack = min(slack, b - w[-1])
            if last and (cen < 0) != (last[1] < 0):
                zs.append(last[0] + (u - last[0]) * last[1] / (last[1] - cen))
                pk.append(peak)
                peak = 0.0
                for j, x in enumerate(ppeak):
                    pp[j].append(x)
                ppeak = [0.0] * len(pmask)
                if aim == 1 and len(zs) >= cf.get("aimfrom", 2):
                    us = reaim(zs, q0, cf.get("qauto"))
                    aims.append(us)
                if cf.get("early") and len(pk) > 1 and leaves(pk[-1], cf):
                    why = "side"
                    break
            peak = max(peak, o)
            last = (u, cen)
            if keep and n % 4 == 0:
                hist.append((u, s, w))
            if cf.get("snap") and n % cf["snap"] == 0:
                snaps.append((n, u, s, F.copy()))
            if not o <= cf.get("ocol", .4):
                pk.append(peak)
                why = "collapse" if o > cf.get("ocol", .4) else "nan"
                break
            if len(zs) >= end:
                why = "end"
                break
            if len(zs) > 1 and pk[-1] < .02:
                why = "fade"
                break
            if len(zs) > 1 and o < cf.get("flat", 0):
                why = "fade"
                break
            if n > cf.get("maxn", 150000):
                why = "steps"
                break
            sb = s + dt / 2 * s1
            k2, s2, *_ = rhs(F + dt / 2 * k1, sb, u + dt / 2 * s)
            sc = s + dt / 2 * s2
            k3, s3, *_ = rhs(F + dt / 2 * k2, sc, u + dt / 2 * sb)
            sd = s + dt * s3
            k4, s4, *_ = rhs(F + dt * k3, sd, u + dt * sc)
            u += dt / 6 * (s + 2 * sb + 2 * sc + sd)
            F = F + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            s = s + dt / 6 * (s1 + 2 * s2 + 2 * s3 + s4)
            n += 1
    gaps = np.diff(zs)
    return dict(why=why, pk=pk[1:] if len(pk) > 1 else pk, per=[2 * np.log(x / y) for x, y in zip(gaps, gaps[1:])],
                zs=zs, slack=slack, hist=hist, n=n, snaps=snaps, aims=aims, probes=[x[1:] for x in pp])


_DDG = {}
PREC = 192


def mpf_grid(J, n=N):
    """the grid's operators at PREC bits: D, the three mean operators, x, x^2, and the quadrature rule"""
    import gmpy2
    from gmpy2 import mpfr
    gmpy2.get_context().precision = PREC
    pi = gmpy2.const_pi()
    k = range(J + 1)
    X = [gmpy2.sin(pi * i / (2 * J)) ** 2 for i in k]
    w = [mpfr((-1) ** i) for i in k]
    w[0] /= 2
    w[J] /= 2
    D = [[mpfr(0)] * (J + 1) for _ in k]
    for i in k:
        for j in k:
            if i != j:
                D[i][j] = w[j] / w[i] / (gmpy2.sin(pi * (i - j) / (2 * J)) * gmpy2.sin(pi * (i + j) / (2 * J)))
        D[i][i] = -sum(D[i][:i] + D[i][i + 1:])
    q = J + 12
    t0, _ = np.polynomial.legendre.leggauss(q)
    T, P = [], []
    for z in t0:
        z = mpfr(float(z))
        for _ in range(8):
            a, b = mpfr(1), z
            for m in range(2, q + 1):
                a, b = b, ((2 * m - 1) * z * b - (m - 1) * a) / m
            dp = q * (z * b - a) / (z * z - 1)
            z -= b / dp
        a, b = mpfr(1), z
        for m in range(2, q + 1):
            a, b = b, ((2 * m - 1) * z * b - (m - 1) * a) / m
        dp = q * (z * b - a) / (z * z - 1)
        T.append((z + 1) / 2)
        P.append(1 / ((1 - z * z) * dp * dp))
    A = {m: [[mpfr(0)] * (J + 1) for _ in k] for m in (1, n - 2, n // 2 - 1)}
    for i in k:
        for t, p in zip(T, P):
            y = X[i] * t
            if i == 0:
                L = [mpfr(1)] + [mpfr(0)] * J
            else:
                Q = [w[j] / (y - X[j]) for j in k]
                S = sum(Q)
                L = [x / S for x in Q]
            for m in A:
                f = p * t ** m
                row = A[m][i]
                for j in k:
                    row[j] += f * L[j]
    return X, w, D, A


def dd_split(v):
    import gmpy2
    h = np.vectorize(float, otypes=[float])(v)
    lo = np.vectorize(lambda a, b: float(a - gmpy2.mpfr(b)), otypes=[float])(v, h)
    return h, lo


def ddgrid(J, cache=None):
    if J in _DDG:
        return _DDG[J]
    path = os.path.join(cache, f"ddgrid_J{J}_P{PREC}.npz") if cache else None
    if path and os.path.exists(path):
        z = np.load(path)
        g = {k: z[k] for k in z.files}
    else:
        X, w, D, A = mpf_grid(J)
        g = {}
        for name, mat in [("D", D)] + [(f"A{m}", A[m]) for m in A]:
            g[name + "h"], g[name + "l"] = dd_split(np.array(mat, dtype=object))
        g["xh"], g["xl"] = dd_split(np.array(X, dtype=object))
        g["x2h"], g["x2l"] = dd_split(np.array([2 * x * x for x in X], dtype=object))
        g["w"] = np.array([float(x) for x in w])
        if path:
            os.makedirs(cache, exist_ok=True)
            np.savez(path, **g)
    _DDG[J] = g
    return g


def ddexp(yh, yl):
    """exp of a double-double array at least 0: Taylor on y / 256, then eight squarings"""
    import multidouble as md
    sh, sl = yh / 256, yl / 256
    z = np.zeros_like(sh)
    if "_fact" not in _DDG:
        import gmpy2
        f = [gmpy2.mpfr(1) / gmpy2.fac(j) for j in range(16)]
        _DDG["_fact"] = dd_split(np.array(f, dtype=object))
    ch, cl = _DDG["_fact"]
    ph, pl = np.full_like(sh, ch[15]), np.full_like(sh, cl[15])
    for j in range(14, -1, -1):
        ph, pl = md.mul(ph, pl, sh, sl)
        ph, pl = md.add(ph, pl, np.full_like(sh, ch[j]), np.full_like(sh, cl[j]))
    for _ in range(8):
        ph, pl = md.mul(ph, pl, ph, pl)
    return ph, pl


def split_parts(n, u, s, b, us, f0h, f0l, o, w1):
    """a step's row: each mpfr as a pair (double, remainder), then the central field's two parts and o, for differences of
    two runs, and w1, the edge value the floor holds b to"""
    out = [n]
    for x in (u, s, b, us):
        h = float(x)
        out += [h, float(x - type(x)(h))]
    return tuple(out + [float(f0h), float(f0l), float(o), float(w1)])


def run_dd(name, p, cfg=None, cone=None, keep=False):
    """run() in double-double: the field and the pair (s, u) at 192 bits, p a string or mpfr"""
    import gmpy2
    import multidouble as md
    from gmpy2 import mpfr
    gmpy2.get_context().precision = PREC
    cf = dict(CFG, **(cfg or {}))
    INDIR[0] = cf.get("in", INDIR[0])
    J, c, d, floor, end = cf["J"], cf["c"], cf["d"], cf["floor"], cf["end"]
    ff = cf.get("floorf", 1.0)
    g = ddgrid(J, cf.get("cache"))
    G = grid(J)
    B, R1 = base(name)
    m = 1 + d if cone is not None else 1.0
    mm = mpfr(m)
    aim = cf.get("aim", 0)
    aims = []
    if aim:
        tpl = Template(cone, cf["per"], cf.get("ext", 0))
        q0 = float(np.exp(-tpl.per / 2))
        us = mpfr(cone[2]) + mpfr(cf.get("ushift", 0.0))
    s = mm * gmpy2.exp(tpl.mp(us) if aim else mpfr(float(cone[1][0]))) if cone is not None else mpfr(R1)
    p = mpfr(p)
    pi = gmpy2.const_pi()
    Xm = [gmpy2.sin(pi * i / (2 * J)) ** 2 for i in range(J + 1)]
    r = B[0]
    F0 = []
    for x in Xm:
        y = s * x
        a = min(max(int(np.searchsorted(r, float(y))) - 6, 0), len(r) - 12)
        nodes = [mpfr(float(v)) for v in r[a:a + 12]]
        val = mpfr(0)
        for j in range(12):
            L = mpfr(1)
            for k in range(12):
                if k != j:
                    L *= (y - nodes[k]) / (nodes[j] - nodes[k])
            val += L * (mpfr(float(B[1][a + j])) + p * mpfr(float(B[2][a + j])))
        F0.append(val)
    Fh, Fl = dd_split(np.array(F0, dtype=object))
    rowm = bary(G.x, G.w, np.array([1 / m]))[0]
    row = np.array([mpfr(float(v)) for v in rowm], dtype=object)
    rh, rl = dd_split(row)
    inner = G.x <= 1 / m + 1e-9
    dt = float(np.float32(c * np.diff(G.x).min() * 4 / 6)) * 6
    dtm = mpfr(dt)
    zero = np.zeros(J + 1)
    u = mpfr(0)
    last = None
    zs, pk, peak, hist, slack, snaps = [], [], 0.0, [], 9.0, []
    tr, dsn = [], []
    pmask = [G.x <= 2, G.x <= .5 / m, G.x <= 1e-9] if cf.get("probe") else []
    ppeak, pp = [0.0] * len(pmask), [[] for _ in pmask]
    n = 0
    tu, tl = (cone[0], cone[1]) if cone is not None else (None, None)

    def target(uu):
        if aim:
            return tpl.mp(max(us - uu, mpfr(1e-300)))
        uf = float(uu)
        if uf <= tu[-1]:
            i = min(max(int(np.searchsorted(tu, uf)) - 1, 0), len(tu) - 2)
            a, b = mpfr(float(tu[i])), mpfr(float(tu[i + 1]))
            return mpfr(float(tl[i])) + (uu - a) / (b - a) * (mpfr(float(tl[i + 1])) - mpfr(float(tl[i])))
        return mpfr(float(tl[-1])) + gmpy2.log((mpfr(cone[2]) - uu) / (mpfr(cone[2]) - mpfr(float(tu[-1]))))

    def rhs(Fh, Fl, s, u):
        xh, xl = md.dd_matvec(g["Dh"], g["Dl"], Fh, Fl)
        qh, ql = md.mul(xh, xl, xh, xl)
        ah, al = md.dd_matvec(g["A1h"], g["A1l"], qh, ql)
        yh, yl = md.mul(g["x2h"], g["x2l"], ah, al)
        eh, el = ddexp(yh, yl)
        wh, wl = md.dd_matvec(g[f"A{N - 2}h"], g[f"A{N - 2}l"], eh, el)
        wh, wl = md.dd_scale(wh, wl, (N - 1) / 2)
        gh, _ = md.div(2 * wh, 2 * wl, eh, el)
        fh, fl = md.mul(wh, wl, xh, xl)
        ph, pl = md.dd_matvec(g[f"A{N // 2 - 1}h"], g[f"A{N // 2 - 1}l"], fh, fl)
        ph, pl = md.dd_scale(ph, pl, N / 2)
        w1 = mpfr(float(wh[-1])) + mpfr(float(wl[-1]))
        if cone is not None:
            dh, dl = md.dd_dot(rh, rl, wh, wl)
            b = mm * (mpfr(dh) + mpfr(dl)) + gmpy2.log(s / mm) - target(u)
        else:
            b = mpfr(0)
        if floor and b < w1 * ff:
            b = w1 * ff
        bh = float(b)
        bl = float(b - mpfr(bh))
        th, tl_ = md.mul(g["xh"], g["xl"], np.full(J + 1, bh), np.full(J + 1, bl))
        vh, vl = md.sub(wh, wl, th, tl_)
        vh, vl = md.mul(vh, vl, xh, xl)
        kh, kl = md.add(ph, pl, vh, vl)
        return kh, kl, -b * s, wh, gh, b, float(xh[0]), w1

    def axpy(a, kh, kl, Fh, Fl):
        return md.dd_axpy(a, kh, kl, Fh, Fl)

    with np.errstate(all="ignore"):
        while True:
            if cone is not None and u >= (us if aim else cone[2]):
                why = "past u*"
                break
            k1h, k1l, s1, wh, gh, b, cen, w1 = rhs(Fh, Fl, s, u)
            o = (1 - gh)[inner].max()
            ppeak = [max(x, (1 - gh)[k].max()) for x, k in zip(ppeak, pmask)]
            cen = cen / float(s)
            slack = min(slack, float(b - w1))
            if last and (cen < 0) != (last[1] < 0):
                zs.append(last[0] + (u - last[0]) * mpfr(last[1]) / (mpfr(last[1]) - mpfr(cen)))
                pk.append(peak)
                peak = 0.0
                for j, x in enumerate(ppeak):
                    pp[j].append(x)
                ppeak = [0.0] * len(pmask)
                if aim == 1 and len(zs) >= cf.get("aimfrom", 2):
                    us = reaim(zs, q0, cf.get("qauto"))
                    aims.append(float(us))
                if cf.get("early") and len(pk) > 1 and leaves(pk[-1], cf):
                    why = "side"
                    break
            peak = max(peak, o)
            last = (u, cen)
            if keep and n % 4 == 0:
                hist.append((float(u), float(s), wh))
            if cf.get("snap") and n % cf["snap"] == 0:
                snaps.append((n, float(u), float(s), Fh + Fl))
            if cf.get("trace"):
                tr.append(split_parts(n, u, s, b, us if aim else mpfr(0), Fh[0], Fl[0], o, w1))
                if n % cf["trace"] == 0:
                    dsn.append((n, Fh.copy(), Fl.copy()))
            if not o <= cf.get("ocol", .4):
                pk.append(peak)
                why = "collapse" if o > cf.get("ocol", .4) else "nan"
                break
            if len(zs) >= end:
                why = "end"
                break
            if len(zs) > 1 and pk[-1] < .02:
                why = "fade"
                break
            if len(zs) > 1 and o < cf.get("flat", 0):
                why = "fade"
                break
            if n > cf.get("maxn", 150000):
                why = "steps"
                break
            h2, h6 = dt / 2, dt / 6
            sb = s + dtm / 2 * s1
            k2h, k2l, s2, *_ = rhs(*axpy(h2, k1h, k1l, Fh, Fl), sb, u + dtm / 2 * s)
            sc = s + dtm / 2 * s2
            k3h, k3l, s3, *_ = rhs(*axpy(h2, k2h, k2l, Fh, Fl), sc, u + dtm / 2 * sb)
            sd = s + dtm * s3
            k4h, k4l, s4, *_ = rhs(*axpy(dt, k3h, k3l, Fh, Fl), sd, u + dtm * sc)
            ah, al = md.add(k1h, k1l, k4h, k4l)
            bh_, bl_ = md.add(k2h, k2l, k3h, k3l)
            ch, cl = md.add(ah, al, 2 * bh_, 2 * bl_)
            Fh, Fl = axpy(h6, ch, cl, Fh, Fl)
            u = u + dtm / 6 * (s + 2 * sb + 2 * sc + sd)
            s = s + dtm / 6 * (s1 + 2 * s2 + 2 * s3 + s4)
            n += 1
    gaps = [b - a for a, b in zip(zs, zs[1:])]
    return dict(why=why, pk=pk[1:] if len(pk) > 1 else pk, per=[2 * float(gmpy2.log(x / y)) for x, y in zip(gaps, gaps[1:])],
                zs=zs, slack=slack, hist=hist, n=n, snaps=snaps, aims=aims, probes=[x[1:] for x in pp], tr=tr, dsn=dsn)


def trace(h, ulast, us, J):
    """the past light cone of (u*, 0) along the history h, from u = ulast back to 0"""
    G = grid(J)
    h = [x for x in h if x[0] <= ulast]
    U = np.array([x[0] for x in h])
    rc = np.empty(len(h))
    s = h[-1][1]
    r = min(.8 * s, (us - ulast) * float(np.interp(.8, G.x, h[-1][2])))
    rc[-1] = r

    def speed(i, r):
        return float(bary(G.x, G.w, np.array([min(r / h[i][1], 1.0)]))[0] @ h[i][2])
    for i in range(len(h) - 1, 0, -1):
        du = U[i] - U[i - 1]
        a = speed(i, r)
        r1 = r + du * a
        r = r + du / 2 * (a + speed(i - 1, r1))
        rc[i - 1] = r
    return U, np.log(rc), us


def leaves(x, cf):
    """a peak that is off the strength's band: beyond ref by band, or outside low and high without a ref"""
    if cf.get("ref"):
        return abs(x / cf["ref"] - 1) > cf.get("band", .02)
    return not cf["low"] <= x <= cf["high"]


def side(r, cf=None):
    """sign of the first peak that leaves the band (-1 below, +1 above), 0 for a run with no such peak; with final the
    side is the ending alone: +1 for a collapse, -1 for a fade, 0 for steps, past u* and the rest"""
    cf = dict(CFG, **(cf or {}))
    if cf.get("final"):
        return {"collapse": 1, "fade": -1}.get(r["why"], 0)
    for x in r["pk"]:
        if leaves(x, cf):
            return 1 if x > (cf["ref"] if cf.get("ref") else cf["high"]) else -1
    return 0


def say(r):
    return (f"{r['why']}, {len(r['pk'])} peaks, b - w(1) >= {r['slack']:.3f} | echo " + " ".join(f"{x:.4f}" for x in r["per"])
            + " | peaks " + " ".join(f"{x:.5f}" for x in r["pk"]))


def job(v):
    name, p, cfg, cone, keep = v
    return p, (run_dd if (cfg or {}).get("dd") else run)(name, p, cfg, cone, keep)


class ZeroSide(Exception):
    """a probe ended between the limits (steps, past u*) where the bracket would close"""


class BadEnds(Exception):
    """the two ends of a bracket are not on sides -1 and +1"""


def pick(sl, ss, zeroside=False):
    """index of the first probe whose side differs from sl; a side 0 there closes nothing (zeroside is the old rule)"""
    for k, x in enumerate(ss):
        if x != sl:
            if x == 0 and not zeroside:
                raise ZeroSide(k)
            return k
    return len(ss)


def bisect(ex, name, lo, hi, sl, cfg, cone, tol, W, evaluate=None, zeroside=False):
    """4-section by W runs at a time until the bracket is tol wide or stops shrinking; sl is the side of lo, hi has -sl"""
    ev = evaluate or (lambda ps: [r for _, r in ex.map(job, [(name, p, dict(cfg, early=0 if cfg.get("final") else 1), cone, False) for p in ps])])
    sh = -sl
    while hi - lo > tol:
        ps = [lo + (hi - lo) * (i + 1) / (W + 1) for i in range(W)]
        rs = ev(ps)
        ss = [side(r, cfg) for r in rs]
        try:
            k = pick(sl, ss, zeroside)
        except ZeroSide as e:
            raise ZeroSide(f"side 0 at p {ps[e.args[0]]}: {say(rs[e.args[0]])}") from None
        old = hi - lo
        lo, hi = (ps[k - 1] if k else lo), (ps[k] if k < W else hi)
        sh = ss[k] if k < W else sh
        print(f"  round: width {float(hi - lo):.2e} lo {lo} [{time.strftime('%H:%M:%S', time.gmtime())} UTC]", flush=True)
        if hi - lo >= old:
            break
    if (sl, sh) not in ((-1, 1), (1, -1)):
        raise BadEnds(f"the ends have sides {sl} and {sh}")
    return lo, hi


def pair(ex, name, a, b, cfg, cone):
    return [r for _, r in ex.map(job, [(name, a, cfg, cone, True), (name, b, cfg, cone, True)])]


def common(L, H, q, auto=False):
    """crossings both ends share, and the end time aimed at from the last two (q from the last three with auto)"""
    z = [x for x, y in zip(L["zs"], H["zs"]) if abs(x - y) < 1e-3 * abs(x - L["zs"][0] + 1e-9)]
    q = measured_q(z, q, auto)
    return z, z[-1] + (z[-1] - z[-2]) * q / (1 - q)


def reopen(ex, name, mid, w, cfg, cone, limit=1e-2):
    """widen the bracket about mid by tens until its ends lie on different sides"""
    while True:
        L, H = pair(ex, name, mid - w, mid + w, cfg, cone)
        if side(L, cfg) * side(H, cfg) == -1:
            return mid - w, mid + w, L, H
        w *= 10
        if w > limit:
            return None


def save_cone(path, cone):
    json.dump(dict(u=list(map(float, cone[0])), lnr=list(map(float, cone[1])), us=float(cone[2])), open(path, "w"))


def load_cone(path):
    d = json.load(open(path))
    return np.array(d["u"]), np.array(d["lnr"]), d["us"]


def args(argv):
    kw = dict(v[2:].split("=", 1) for v in argv if v.startswith("--") and "=" in v)
    return kw, [v for v in argv if not v.startswith("--")]


def configure(kw):
    cfg = {}
    for k in ("J", "end", "floor", "dd", "snap", "early", "drop", "maxn", "ext", "aim", "aimfrom", "probe", "final", "trace"):
        if k in kw:
            cfg[k] = int(kw[k])
    for k in ("c", "d", "low", "high", "q", "ocol", "flat", "per", "ushift", "ref", "band", "floorf"):
        if k in kw and not (k == "q" and kw[k] == "auto"):
            cfg[k] = float(kw[k])
    if kw.get("q") == "auto":
        cfg["qauto"] = 1
    if "in" in kw:
        INDIR[0] = cfg["in"] = kw["in"]
    if "cache" in kw:
        cfg["cache"] = kw["cache"]
    return cfg


E1 = 2.38919


def check(kw):
    """four checks on solution 1's data, each able to fail: --mutate=floor|drop|noise breaks one"""
    mut = kw.get("mutate", "")
    cfg = configure(kw)
    cone = load_cone(kw["cone"])
    name = kw.get("base", "s1_c_2.txt")
    J = int(kw.get("J", 40))
    bad = 0

    def report(ok, text):
        nonlocal bad
        bad += not ok
        print(("PASS " if ok else "FAIL ") + text)

    f = dict(cfg, J=J, floor=0 if mut == "floor" else 1, drop=1 if mut == "drop" else 0, end=4)
    r = run(name, 0.0, f, cone)
    dev = max([abs(x - E1) for x in r["per"][:3]] + [9.0] * (len(r["per"]) < 2))
    report(dev < 5e-4, f"echo of solution 1 at p = 0: first three {' '.join(f'{x:.5f}' for x in r['per'][:3])}, largest distance from {E1} {dev:.1e} (bar 5e-4)")
    r = run(name, 1e-3, dict(f, drop=0, end=30), cone)
    report(r["slack"] > -1e-9, f"edge is a characteristic at p = 1e-3: smallest b - w(1) {r['slack']:.2e} (bar -1e-9)")
    try:
        import gmpy2
        import multidouble  # noqa: F401
    except ImportError:
        print("SKIP double-double checks: gmpy2 or multidouble missing")
        return 1 if bad else 0
    gmpy2.get_context().precision = PREC
    d = dict(f, drop=0, dd=1, end=3)
    a = run_dd(name, "0", d, cone)
    b = run_dd(name, "1e-9" if mut == "noise" else "1e-24", d, cone)
    dz = max(float(abs(x - y)) for x, y in zip(a["zs"], b["zs"]))
    report(dz < 1e-18, f"double-double run is smooth in p: p = 1e-24 moves the first three crossings by {dz:.1e} (bar 1e-18)")
    c = run(name, 0.0, dict(d, dd=0), cone)
    dz = max(float(abs(x - y)) for x, y in zip(a["zs"], c["zs"]))
    report(dz < 1e-8, f"double-double and f64 agree on the first three crossings: {dz:.1e} (bar 1e-8)")
    return 1 if bad else 0


P1 = 0.0545


def sidecheck(kw):
    """planted runs through bisect: a run without a leaving peak (or, with final, one that ends in steps or past u*) never
    closes a bracket; --mutate=zeroside is the old rule"""
    zs = kw.get("mutate") == "zeroside"
    ok = True
    for final in (0, 1):
        cf = dict(CFG, ref=.0545, band=.02, final=final)
        tag = "final" if final else "first peak"

        def planted(lo0, hi0):
            def run(p):
                if final:
                    if p < lo0:
                        return dict(why="fade", slack=0., per=[], pk=[.0545, .0545, .0100])
                    if p > hi0:
                        return dict(why="collapse", slack=0., per=[], pk=[.0545, .0545, .4100])
                    return dict(why="past u*", slack=0., per=[], pk=[.0545, .0545, .0546])
                if p < lo0:
                    return dict(why="side", slack=0., per=[], pk=[.0545, .0545, .0545, .0500, .0400])
                if p > hi0:
                    return dict(why="side", slack=0., per=[], pk=[.0545, .0545, .0545, .0580, .2000])
                return dict(why="steps", slack=0., per=[], pk=[.0545, .0545, .0545, .0545, .0546])
            return lambda ps: [run(p) for p in ps]

        ev = planted(.3, .3)
        lo, hi = bisect(None, "planted", 0.0, 1.0, -1, cf, None, 1e-9, 4, evaluate=ev, zeroside=zs)
        good = lo <= .3 <= hi and hi - lo <= 1e-9
        print(f"[{tag}] planted p* = .3, no run between the limits: bracket {lo:.10f} {hi:.10f} {'PASS' if good else 'FAIL'}")
        ok &= good
        ev = planted(.3, .7)
        try:
            lo, hi = bisect(None, "planted", 0.0, 1.0, -1, cf, None, 1e-9, 4, evaluate=ev, zeroside=zs)
            print(f"[{tag}] planted runs between the limits on .3 to .7: closed a bracket {lo:.10f} {hi:.10f} FAIL")
            ok = False
        except ZeroSide as e:
            print(f"[{tag}] planted runs between the limits on .3 to .7: stopped, {e} PASS")
        except BadEnds as e:
            print(f"[{tag}] planted runs between the limits on .3 to .7: {e} FAIL")
            ok = False
    cf = dict(CFG, ref=.0545, band=.02)
    for pk, want in (([.0545, .0540, .0445], -1), ([.0545, .0550, .0554], 0), ([.0545, .0560, .0600, .0800], 1), ([.0545], 0)):
        got = side(dict(pk=pk), cf)
        print(f"side of {pk}: {got}, want {want} {'PASS' if got == want else 'FAIL'}")
        ok &= got == want
    cf = dict(cf, final=1)
    for why, want in (("collapse", 1), ("fade", -1), ("steps", 0), ("past u*", 0), ("end", 0), ("nan", 0)):
        got = side(dict(why=why, pk=[.0545, .0540, .0445]), cf)
        print(f"final side of a run that ends in {why}: {got}, want {want} {'PASS' if got == want else 'FAIL'}")
        ok &= got == want
    for qs, want in (([0., 1., 1.3], .30), ([0., 1., 1.1], .15), ([0., 1., 1.9], .40), ([0., 1.], .2343)):
        got = measured_q(qs, .2343, True)
        print(f"q kept between .15 and .40 from {qs}: {got:.4f}, want {want} {'PASS' if abs(got - want) < 1e-9 else 'FAIL'}")
        ok &= abs(got - want) < 1e-9
    return 0 if ok else 1


def crossing(pk, tol=.04):
    """the half echo (from 1, interpolated in ln of the distance) at which |peak/P1 - 1| first reaches tol"""
    dev = [abs(x / P1 - 1) for x in pk]
    for k, x in enumerate(dev):
        if x >= tol:
            if k == 0:
                return 1.0
            a, b = max(dev[k - 1], 1e-12), x
            return k + np.log(tol / a) / np.log(b / a)
    return float("nan")


def drift(kw):
    """untuned solution 1 on a periodic cone template shifted in u* by 1e-6, 1e-5, 1e-4 (both signs): the half echo at which
    the peak is 4 % off 0.0545 must move by ln 10 / ln 3.3 = 1.93 +- 0.5 per decade if the time-shift mode makes the drift.
    --selftest plants peaks growing by 3.3 (pass) or, with --mutate=growth, by 13.3 (must fail)"""
    mut = kw.get("mutate", "")
    shifts = [1e-6, 1e-5, 1e-4]
    want = np.log(10) / np.log(3.3)
    if "selftest" in kw:
        g = 13.3 if mut == "growth" else 3.3
        cross = {sg: [crossing([P1 * (1 + 1e-6 * sh / 1e-6 * g ** k) for k in range(1, 40)]) for sh in shifts] for sg in (1, -1)}
    else:
        cfg = configure(kw)
        cone = load_cone(kw["cone"])
        name = kw.get("base", "s1_c_2.txt")
        jobs = [(name, 0.0, dict(cfg, aim=2, floor=1, end=14, maxn=60000, ushift=sg * sh), cone, False) for sg in (1, -1) for sh in shifts]
        with ProcessPoolExecutor(int(kw.get("procs", 3))) as ex:
            res = [r for _, r in ex.map(job, jobs)]
        cross = {sg: [crossing(r["pk"]) for r in res[i * 3:i * 3 + 3]] for i, sg in enumerate((1, -1))}
    bad = 0
    print(f"{'shift':>8} {'4 % at half echo':>18}   change per decade (want {want:.2f} +- 0.5)")
    for sg in (1, -1):
        c = cross[sg]
        for i, sh in enumerate(shifts):
            step = f"{c[i - 1] - c[i]:+.2f}" if i else ""
            ok = i == 0 or abs((c[i - 1] - c[i]) - want) <= .5
            bad += not ok
            print(f"{sg * sh:>8.0e} {c[i]:>18.2f}   {step} {'' if ok else 'FAIL'}")
    print(("FAIL " if bad else "PASS ") + f"{bad} of 4 steps outside the bar")
    return 1 if bad else 0


def main(argv):
    kw, A = args(argv)
    cfg = configure(kw)
    if A[0] == "check":
        return check(kw)
    if A[0] == "drift":
        return drift(kw)
    if A[0] == "sidecheck":
        return sidecheck(kw)
    cmd, W = A[0], int(kw.get("procs", 3))
    cf = dict(CFG, **cfg)
    num = float
    if cf.get("dd"):
        import gmpy2
        gmpy2.get_context().precision = PREC
        num = gmpy2.mpfr
    t0 = time.time()
    if cmd == "run":
        cone = load_cone(kw["cone"]) if "cone" in kw else None
        r = job((A[1], num(A[2]), cfg, cone, False))[1]
        print(say(r))
        if r["aims"]:
            print("  aims " + " ".join(f"{float(x):.9f}" for x in r["aims"]))
        print("  crossings " + " ".join(f"{float(x):.9f}" for x in r["zs"]))
        for nm, x in zip(("all", "half", "center"), r["probes"]):
            print(f"  peak {nm} " + " ".join(f"{v:.5f}" for v in x))
        return 0
    name, lo, hi = A[1], num(A[2]), num(A[3])
    if cmd == "ray":
        with ProcessPoolExecutor(W) as ex:
            L, H = pair(ex, name, lo, hi, cfg, None)
            if side(L, cfg) * side(H, cfg) != -1:
                print(f"no change of side: {say(L)}; {say(H)}")
                return 1
            lo, hi = bisect(ex, name, lo, hi, side(L, cfg), cfg, None, num(kw.get("tol", "1e-9")), W)
            L, H = pair(ex, name, lo, hi, cfg, None)
            z, us = common(L, H, cf["q"], cf.get("qauto"))
            cone = trace(H["hist"], z[-1], us, cf["J"])
            print(f"ray: p {lo} width {float(hi - lo):.1e} [{time.time() - t0:.0f} s]\n  lo {say(L)}\n  hi {say(H)}\n  cone aimed at u* {us:.9f}, "
                  f"r_c(0)/R1 {np.exp(cone[1][0]) / base(name)[1]:.6f}, {len(z)} common crossings", flush=True)
            os.makedirs(kw["out"], exist_ok=True)
            save_cone(os.path.join(kw["out"], f"cone_{name}"), cone)
        return 0
    if cmd == "recone":
        cone = load_cone(kw["cone"])
        with ProcessPoolExecutor(W) as ex:
            L, H = pair(ex, name, lo, hi, cfg, cone)
            z, us = common(L, H, cf["q"], cf.get("qauto"))
            new = trace(H["hist"], z[-1], us, cf["J"])
            save_cone(kw["save"], new)
            print(f"recone: aimed u* {us:.9f} (was {cone[2]:.9f}), {len(z)} common crossings, [{time.time() - t0:.0f} s]\n  lo {say(L)}\n  hi {say(H)}", flush=True)
        return 0
    if cmd == "fix":
        cone = load_cone(kw["cone"])
        with ProcessPoolExecutor(W) as ex:
            got = reopen(ex, name, (lo + hi) / 2, (hi - lo) / 2, cfg, cone, float(kw.get("limit", "1e-2")))
            if got is None:
                print("fix: no change of side between two ends of sides -1 and +1")
                return 1
            lo, hi, L, H = got
            try:
                lo, hi = bisect(ex, name, lo, hi, side(L, cfg), cfg, cone, num(kw.get("tol", "1e-18")), W,
                                zeroside=kw.get("mutate") == "zeroside")
            except (ZeroSide, BadEnds) as e:
                print(f"fix: stopped, {e.__class__.__name__}: {e}")
                return 1
            L, H = pair(ex, name, lo, hi, cfg, cone)
            print(f"fix J {cf['J']} c {cf['c']} d {cf['d']} floor {cf['floor']}: p {lo} width {float(hi - lo):.1e} [{time.time() - t0:.0f} s]\n"
                  f"  lo (side {side(L, cfg)}) {say(L)}\n  hi (side {side(H, cfg)}) {say(H)}", flush=True)
            if side(L, cfg) * side(H, cfg) != -1:
                print("fix: the ends in full are not on sides -1 and +1")
                return 1
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
