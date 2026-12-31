#!/usr/bin/env python3
"""l2_line.py: the l = 2 even-class modes of solution 1 as a line in D (#1335, notes/L2_LINE.md).

The shooting program is cone_match.py on cone_match_bg.py's background, with two changes of method. The centre leg's steps are
chosen for the stiffness at large D. The light-cone side is Frobenius' series alone, out to x = 1 - us, with no Runge-Kutta
leg, so both legs meet at xm = 1 - us. us is taken inside the radius to which the background's own cone series holds.

The rate is found as a zero of det M, M the matching matrix, by the secant method. From D about 16 up, M has two more small
singular values at every rate (the top time harmonics, nearly regular at both ends), and cone_match.py's own step, the
smallest of eig(M, -M'), then returns the guess. The column `dip` is sigma_min(M) at rate + 0.01 over sigma_min at the rate:
near 1 there is no signal (in float64 from D about 32 up) and the row is no result.

    l2_line.py shoot --raw=DIR --guess=RE,IM STATE...   the rate on each state in turn, at two settings; the next state's guess
                                                        is extrapolated from the last two. One line per state in DIR/shoot.jsonl
                                                        and the eigenvector in DIR/<D>_<name>.npz. Exit 1 if a row is no result
      --name=NAME       which line is followed (default pair)
      --J=J             harmonics of the mode at the first setting (default 10, and 8 above D 16)
      --mutate=coupling  drop kappa d(delta phi) d phi0 from the equations other than the field.s (a control: the rate must move)

A STATE is an npz with zh and meta (M, nodes, D), as hp/data/states and the lift1231 states. Shooting is float64 only; no 80-bit
longdouble.

The second method takes no state at a finite D. large_d_series.py gives the background as a series in e = 1/(D - 2). The
linear equations of mode_scalar.py are evaluated on it and a rate is found order by order: one operator, the one at D =
infinity, for every order. The unknowns are series in v = u / (u + a), u = x^2 e, and harmonics of omega tau; H1, H2 and K
are e times the size of chi. float64 factors the operator, and each order is refined with residuals in --prec bits.

    l2_line.py series NK.txt OUT.json [--targets=0,-1 --J=40 --M=15 --K=14 --prec=400 --l=2]
                                                        the rates that start at the targets at D = infinity, to order K. NK.txt is
                                                        the state of large_d_series.py at D = infinity
      --mutate=coupling  as above (a control: the rates must change)
      --l=1              the translation, whose rate is 1 at every D: a planted truth for the equations. Exit 1 if missed
      --mutate=order2    one coefficient of one equation at order 2 moved by 1e-3 (a control: the translation must be missed)

    l2_line.py planted [--K=30 --prec=400]              a pair with known rates that meet, through the same series and sum code.
                                                        Exit 1 if missed. --mutate=order2: one coefficient moved, a control

    l2_line.py sum A.json [B.json] [--terms=N --D=200,...]
                                                        the mean of the pair (0 and -1) and the square of half its difference
                                                        as series in e, their agreement between two runs, fractions of
                                                        polynomials at each D, and the fractions' poles nearest e = 0

    l2_line.py table l2_line.csv SHOOT.jsonl... --series=A.json,B.json --D=10000,... [--wide=35,...] [--a1=3.0324]
                     [--grid=A.csv,B.csv,... --gate=1e-6]
                                                        the line's table: series rows at --D, series-sum rows at --wide (the mean of
                                                        the pair and the square of half its difference, where the sum is too wide to
                                                        give rates), the shooting rows that are results (dip 1.5, change 1e-3), and
                                                        the grid program's rows, its two finest per D (harmonics M before points Nx).
                                                        change: series, between the two runs or the fractions' middle half, whichever is more;
                                                        series-sum, the same, for the mean; shoot and grid, between
                                                        two settings. Exit 1 if the grid misses the shooting (else series) row by
                                                        more than --gate, if a series-sum row misses the shooting row at its D by more
                                                        than that estimate and the shooting row's change, or if the slope of the two largest D misses -a1 by 1e-3
    l2_line.py table ... --a1=-0.47                     control: solution 2's a1 must miss

    l2_line.py overlap SHOOT.jsonl... [--cut=4]         each solved D joined to the next by the eigenvector (0.99), or else by the span of
                                                        the two partners; exit 1 names the steps not joined. --mutate=fields: a control

    l2_line.py lock l2_line.csv                         the split inside the locks at D 6, 33, 34 from fits of the square outside; exit 1
                                                        if the six-point fit at D 6 is off by 5 %. --mutate=multiple: the frequency taken from 0, must miss

    l2_line.py plot l2_line.csv [--check]               l2_line.svg beside the table; --check exits 1 if the file differs

    l2_line.py spectrum NK.txt [--J=30 --M=11]          the rates at D = infinity next to 0 and to i omega"""
import csv
import json
import os
import sys
import time

import numpy as np
import scipy.linalg as sl
import scipy.sparse.linalg as sla
from flint import arb, arb_mat, arb_series, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cone_match as cm  # noqa: E402
import cone_match_bg  # noqa: E402

XS = (0.1, 0.2, 0.3, 0.4, 0.5)                    # where the eigenvector is stored
FIELDS = ("H1", "H2", "K", "chi")


def settings(radius, J, D):
    """two settings of the shooting program, inside the radius to which the background's cone series holds"""
    U = min(0.3, radius / 1.27)
    a = dict(J=J, us=U, rho=1.27 * U, ku=100, ncirc=200, hlog=0.03, hlin=1e-3)
    if D > 16:                  # a smaller us drops the signal below rounding, so only the harmonics and the steps change
        b = dict(a, J=J + 2, ku=120, ncirc=240, hlog=0.025, hlin=8e-4)
    else:
        b = dict(J=J + 2 + J // 8, us=0.85 * U, rho=1.19 * U, ku=110, ncirc=200, hlog=0.025, hlin=8e-4)
    return a, b


class Shoot(cm.Problem):
    def __init__(p, bg, l, J, us, rho, ku, ncirc, hlog, hlin, mutate=None):
        p.hlog, p.hlin = hlog, hlin
        super().__init__(bg, l, J=J, us=us, xm=1 - us, rho=rho, ku=ku, ncirc=ncirc, mutate=mutate)

    def grid_centre(p):
        a = np.exp(np.linspace(np.log(p.x0), np.log(0.05), int(np.ceil(np.log(0.05 / p.x0) / p.hlog)) + 1))
        b = np.linspace(0.05, p.xm, int(np.ceil((p.xm - 0.05) / p.hlin)) + 1)
        pts = np.concatenate([a, b[1:]])
        pts[0], pts[len(a) - 1], pts[-1] = p.x0, 0.05, p.xm
        p.na = len(a)
        return pts

    def grid_cone(p):
        return np.array([p.xm])


def background(path):
    """the state's background; the largest u = 1 - x at which its cone series agrees with the march from the last node; and
    the largest mismatch of the march from one node against the next"""
    M = int(json.loads(str(np.load(path)["meta"]))["M"])
    bg = cone_match_bg.Background(path, h=min(5e-4, 0.02 / M))     # many harmonics need shorter steps
    cone_match_bg.Background.XC = max(0.0101, bg.nodes[0] + 1e-4)   # the centre series must reach past the first node
    nodes = 0.0
    for i in range(len(bg.nodes) - 1):
        x, end = bg.nodes[i], bg.nodes[i + 1]
        y, h = bg.states[i].copy(), (end - x) / int(np.ceil((end - x) / bg.h))
        for _ in range(int(np.ceil((end - x) / bg.h))):
            k1 = bg.rhs(x, y)
            k2 = bg.rhs(x + h / 2, y + h / 2 * k1)
            k3 = bg.rhs(x + h / 2, y + h / 2 * k2)
            k4 = bg.rhs(x + h, y + h * k3)
            y, x = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4), x + h
        nodes = max(nodes, float(np.abs(y - bg.states[i + 1]).max()))
    assert nodes < 1e-6, f"{path}: the march misses the next node by {nodes:.1e}"
    for radius in (0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1):
        x = 1 - radius
        with np.errstate(all="ignore"):
            cone_match_bg.Background.UC = radius + 1e-7
            series = bg.fields([x])[x][0]
            cone_match_bg.Background.UC = 1e-9
            march = bg.at_points([x])[x]
        if np.abs(march - series).max() < 1e-6:
            cone_match_bg.Background.UC = radius + 1e-7
            return bg, radius, nodes
    raise SystemExit(f"{path}: the cone series and the march agree nowhere")


def secant(p, guess, d=1e-3, tol=2e-7, maxit=14, far=0.3):
    """a zero of det M from guess, the last step and the slope b. det M is close to exp(b lam) times its zeros' factors, with
    b about 60, and a secant on it reaches only about 1/b far. So the secant runs on det M exp(-b lam), b from two points far off"""
    fixed = {}

    def det(lam):
        return np.linalg.slogdet(p.matching(lam, fixed))

    b = float(det(guess + far)[1] - det(guess - far)[1]) / (2 * far)
    a, c = complex(guess), complex(guess) + d
    fa, fc = det(a), det(c)
    for _ in range(maxit):
        ratio = fa[0] / fc[0] * np.exp(fa[1] - fc[1] - b * (a - c))
        step = (c - a) / (ratio - 1)
        step *= min(1.0, 0.1 / abs(step))
        a, fa, c = c, fc, c + step
        if abs(step) < tol:
            break
        fc = det(c)
    return c, abs(step), b


def solve(bg, setting, guess, mutate=None):
    p = Shoot(bg, 2, mutate=mutate, **setting)
    p.build()
    lam, step, slope = secant(p, guess)
    fixed = {}
    low = [np.linalg.svd(p.matching(x, fixed), compute_uv=False) for x in (lam, lam + 0.01)]
    dip = (low[1][-1] / low[1][0]) / (low[0][-1] / low[0][0])
    cen, con, sigma = p.mode(lam, fixed)
    res = cm.residual(p, lam, cen, con)
    keys = np.array(sorted(cen))
    vec = {}
    for f in FIELDS:
        i = ("H1", "H2", "K", "chi", "z").index(f)
        Y = np.array([cen[k][p.off[i]:p.off[i + 1]] for k in keys])
        V = np.array([[np.interp(x, keys, c.real) + 1j * np.interp(x, keys, c.imag) for c in Y.T] for x in XS])
        vec[f] = (np.asarray(p.harm[f]), V)
    return lam, step, float(dip), max(res.values()), sigma, vec, slope


def shoot(states, raw, guess, name, mutate, J):
    os.makedirs(raw, exist_ok=True)
    history, bad = [], 0                           # (D, lam); rows that are no result
    for path in states:
        t0 = time.time()
        bg, radius, nodes = background(path)
        A, B = settings(radius, J if J else 8 if bg.D > 16 else 10, bg.D)
        if len(history) >= 2:
            (d0, l0), (d1, l1) = history[-2:]
            guess = l1 + (l1 - l0) * (bg.D - d1) / (d1 - d0)
        elif history:
            guess = history[-1][1]
        la, stepa, dipa, resa, siga, vec, slope = solve(bg, A, guess, mutate)
        lb, stepb, dipb, resb, sigb, _, _ = solve(bg, B, la, mutate)
        row = dict(D=bg.D, omega=bg.om, state=os.path.basename(path), line=name, re=la.real, im=la.imag, re_b=lb.real, im_b=lb.imag,
                   change=abs(la - lb), step=stepa, step_b=stepb, dip=dipa, dip_b=dipb, res=resa, res_b=resb, sigma=float(siga), J=A["J"], J_b=B["J"], mutate=mutate, slope=slope, guess_re=guess.real, guess_im=guess.imag, radius=radius, us=A["us"], bg_nodes=nodes, seconds=time.time() - t0)
        row["void"] = bool(min(dipa, dipb) < 1.5 or abs(la - lb) > 1e-3)
        bad += row["void"]
        tag = f"{bg.D:.6f}_{name}" + (f"_{mutate}" if mutate else "")
        np.savez(os.path.join(raw, tag + ".npz"), x=XS, lam=la, omega=bg.om,
                 **{f"m_{f}": vec[f][0] for f in FIELDS}, **{f: vec[f][1] for f in FIELDS})
        with open(os.path.join(raw, "shoot.jsonl"), "a") as out:
            out.write(json.dumps(row) + "\n")
        print(f"D {bg.D:.6f} om {bg.om:.6f} {name}: {la.real:+.9f} {la.imag:+.9f}i change {abs(la - lb):.1e} "
              f"step {max(stepa, stepb):.0e} dip {min(dipa, dipb):.1e} res {resa:.1e} "
              f"{row['seconds']:.0f} s{' VOID' if row['void'] else ''}", flush=True)
        if not row["void"]:
            history.append((bg.D, la))
    return bad


# ---------------------------------------------------------------------- the series in e = 1 / (D - 2)

def inner_conv():
    """large_d_series and mode_scalar, which read sys.argv when imported"""
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "inner_conv"))
    argv, sys.argv = sys.argv, sys.argv[:1]
    import large_d_series
    import mode_scalar
    sys.argv = argv
    return large_d_series, mode_scalar


class C:
    """the series' truncations and the grids, set by setup"""


def setup(K, N, G, a):
    C.K, C.N, C.G, C.a = K, N, G, arb(a)
    ctx.cap = N
    C.zero = arb_series([0], N)
    C.U = arb_series([arb(0)] + [C.a] * (N - 1), N)                      # u = a v / (1 - v)
    C.iU = arb_series([1 / C.a, -1 / C.a], N)                            # (1 - v) / a, after dividing by v
    # d/dtheta on a full period of G points
    half = G // 2
    row = []
    for s in range(G):
        t = arb(0)
        for m in range(1, half):
            t -= 2 * m * arb(fmpq(2 * m * s, G)).sin_pi()
        row.append(t / G)
    C.Dth = row                                                          # out_g = sum_h row[(g - h) % G] f_h
    C.tol = arb(2) ** (-ctx.prec // 2)


def cf(f):
    c = f.coeffs()
    return c + [arb(0)] * (C.N - len(c))


def S(c):
    return arb_series(c, C.N)


def mid(f):
    return S([x.mid() for x in f.coeffs()]) if f.length() else f


def dl(f):
    c = cf(f)
    return S([k * c[k] - (k - 1) * c[k - 1] if k else arb(0) for k in range(C.N)])


def divu(f):
    c = f.coeffs()
    return S(c[1:]) * C.iU if len(c) > 1 else C.zero


def upow(f, h):
    """u^h f; for h < 0 the value at u = 0 is dropped at each division"""
    for _ in range(h):
        f = f * C.U
    for _ in range(-h):
        f = divu(f)
    return f


def dth(g):
    out = []
    for i in range(C.G):
        t = C.zero
        for h in range(C.G):
            w = C.Dth[(i - h) % C.G]
            if not w.is_zero():
                t += g[h] * w
        out.append(t)
    return out


def small(g):
    for f in g:
        for x in f.coeffs():
            if not (abs(x.mid()) < C.tol):
                return False
    return True


def zg():
    return [C.zero] * C.G


class Jet:
    def __init__(s, p, val, d):
        s.p, s.val, s.d = p, val, d

    @staticmethod
    def const(v):
        v = arb(v)
        d = [[arb_series([v], C.N)] * C.G] + [zg() for _ in range(C.K - 1)]
        return Jet(0, 0, d).strip() if v != 0 else Jet(0, 0, [zg() for _ in range(C.K)])

    def iszero(s):
        return all(f.length() == 0 for g in s.d for f in g)

    def strip(s):
        d, val = s.d, s.val
        n = 0
        while n < C.K and small(d[n]):
            n += 1
        if n == C.K:
            return Jet(s.p, 10 ** 6, [zg() for _ in range(C.K)])
        if n:
            d = d[n:] + [zg() for _ in range(n)]
            val += n
        return Jet(s.p, val, d)

    def __add__(s, o):
        if not isinstance(o, Jet):
            o = Jet.const(o)
        if o.val >= 10 ** 6:
            return s
        if s.val >= 10 ** 6:
            return o
        if o.p < s.p:
            s, o = o, s
        k = o.p - s.p
        assert k % 2 == 0, (s.p, o.p)
        h = k // 2
        od = [[upow(f, h) for f in g] for g in o.d] if h else o.d
        ov = o.val - h
        v = min(s.val, ov)
        d = []
        for j in range(C.K):
            a = s.d[j - (s.val - v)] if j - (s.val - v) >= 0 else None
            b = od[j - (ov - v)] if j - (ov - v) >= 0 else None
            if a is None and b is None:
                d.append(zg())
            elif a is None:
                d.append(b)
            elif b is None:
                d.append(a)
            else:
                d.append([x + y for x, y in zip(a, b)])
        return Jet(s.p, v, d).strip()

    __radd__ = __add__

    def __neg__(s):
        return Jet(s.p, s.val, [[-f for f in g] for g in s.d])

    def __sub__(s, o):
        return s + (-o if isinstance(o, Jet) else -arb(o))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, Jet):
            v = arb(o)
            return Jet(s.p, s.val, [[f * v for f in g] for g in s.d])
        if s.val >= 10 ** 6:
            return s
        if o.val >= 10 ** 6:
            return o
        d = []
        for j in range(C.K):
            row = []
            for g in range(C.G):
                t = C.zero
                for i in range(j + 1):
                    x, y = s.d[i][g], o.d[j - i][g]
                    if x.length() and y.length():
                        t += x * y
                row.append(t)
            d.append(row)
        return Jet(s.p + o.p, s.val + o.val, d)

    __rmul__ = __mul__

    def inv(s):
        assert s.val < 10 ** 6
        b0 = [1 / f for f in s.d[0]]
        b = [b0]
        for j in range(1, C.K):
            row = []
            for g in range(C.G):
                t = C.zero
                for i in range(1, j + 1):
                    t += s.d[i][g] * b[j - i][g]
                row.append(-(t * b0[g]))
            b.append(row)
        return Jet(-s.p, -s.val, b)

    def __truediv__(s, o):
        return s * (o.inv() if isinstance(o, Jet) else 1 / arb(o))

    def __rtruediv__(s, o):
        return s.inv() * o

    def __pow__(s, k):
        k = int(k)
        if k < 0:
            return s.inv() ** (-k)
        if k == 0:
            return Jet.const(1)
        r = s
        for _ in range(k - 1):
            r = r * s
        return r

    # self-similar derivatives
    def dx(s):
        d = [[s.p * f + 2 * dl(f) for f in g] for g in s.d]
        return Jet(s.p - 1, s.val, d).strip()

    def dt(s, w, om):
        """d_tau + x d_x + w on a periodic function; om = the e-series of the frequency"""
        th = [dth(g) for g in s.d]
        d = []
        for j in range(C.K):
            row = []
            for g in range(C.G):
                t = (s.p + w) * s.d[j][g] + 2 * dl(s.d[j][g])
                for i in range(j + 1):
                    t += th[j - i][g] * om[i]
                row.append(t)
            d.append(row)
        return Jet(s.p, s.val, d).strip()


def series_background(sol, K):
    """the Jets of the background symbols from the orders of large_d_series"""
    G, H = C.G, C.G // 2

    def full(grid, odd):
        return [mid(grid[g % H]) if (g < H or not odd) else -mid(grid[g % H]) for g in range(G)]
    Y = [full(sol.Y[j], True) for j in range(K)]
    Z = [full(sol.Z[j], True) for j in range(K)]
    E = [full(sol.E[j], False) for j in range(K)]
    c = [full(sol.c[j], False) for j in range(K)]
    om = [sol.w[j].mid() for j in range(K)]
    cJ = Jet(0, 0, c)
    uE = Jet(0, 0, [[C.U * f for f in g] for g in E])
    e1 = Jet(0, 1, [[arb_series([1], C.N)] * G for _ in range(K)])       # e / (1 - e)
    a2m1 = e1 * uE
    a2 = Jet.const(1) + a2m1
    # sqrt(a2)
    g_ = [[arb_series([1], C.N)] * G]
    assert a2.val == 0
    for j in range(1, K):
        row = []
        for g in range(G):
            t = a2.d[j][g]
            for i in range(1, j):
                t -= g_[i][g] * g_[j - i][g]
            row.append(t / 2)
        g_.append(row)
    a = Jet(0, 0, g_)
    al = cJ * a
    k2 = 1 / arb(2).sqrt()
    pt = cJ * Jet(0, 0, Y) * k2
    pr = Jet(1, 1, Z) * k2                                               # phi_r = e x Z / k
    v = {}
    for nm, f in (("al", al), ("a", a)):
        for a_, b_ in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
            h = f
            for _ in range(b_):
                h = h.dx()
            w = b_
            for _ in range(a_):
                h = h.dt(w, om)
                w += 1
            v[f"{nm}_{a_}{b_}"] = h
    v["ph_10"], v["ph_01"] = pt, pr
    v["ph_20"] = pt.dt(1, om)
    v["ph_11"] = pr.dt(1, om)
    v["ph_11b"] = pt.dx()
    v["ph_02"] = pr.dx()
    return v, om


T_F = {"H1": 1, "H2": 1, "K": 1, "chi": 0}       # the order in e at which each field starts
EQS = ("rth", "tth", "tr", "W")                  # the equations solved
UNUSED = ("Gtt", "rr", "thth")                   # the equations left to check a mode


class Model:
    def __init__(s, state, J, M, K, l, mutate=""):
        C.lds, C.ms = inner_conv()
        C.lds.KW.update(J=str(J), M=str(M), K=str(K + 2), prec=str(ctx.prec))
        sol = C.lds.run(state)
        q = sol.q
        setup(K + 3, q.N, 2 * q.G, float(q.a))
        C.a = q.a.mid()
        C.U = arb_series([arb(0)] + [C.a] * (C.N - 1), C.N)
        C.iU = arb_series([1 / C.a, -1 / C.a], C.N)
        s.K, s.M, s.N, s.H, s.l, s.mutate = K, M, q.N, q.G, l, mutate
        bs, om = series_background(sol, K + 3)
        s.om = om
        even, odd = list(range(0, M, 2)), list(range(1, M + 1, 2))
        s.harm = {"H1": even, "H2": even, "K": even, "chi": odd}
        s.row = {"rth": even, "tth": even, "tr": even, "W": odd, "Gtt": even, "rr": even, "thth": even}
        s.pF = {"H1": l + 1, "H2": l, "K": l, "chi": l}
        P0 = {"rth": l + 1, "tth": l, "tr": l - 1, "W": l}
        s.co = [[(arb(fmpq(m * g % (2 * s.H), s.H)).cos_pi().mid(), arb(fmpq(m * g % (2 * s.H), s.H)).sin_pi().mid()) for g in range(s.H)] for m in range(M + 1)]
        s.terms, s.V = {}, {}
        for name in EQS + UNUSED:
            raw = []
            for fld, a_, b_, ex in C.ms.equation_terms(name, 1.0 if l == 1 else 0.0):
                if mutate == "coupling" and fld == "chi" and name != "W":
                    continue
                Cj = s.coef(ex, bs, l)
                if Cj.val >= 10 ** 6:
                    continue
                raw.append((fld, a_, b_, Cj))
            p0 = P0.get(name)
            if p0 is None:
                p0 = min(c.p + s.pF[f] - b for f, a, b, c in raw)
            ent = []
            for fld, a_, b_, c in raw:
                h = c.p + s.pF[fld] - b_ - p0
                assert h % 2 == 0
                h //= 2
                ent.append((fld, a_, b_, h, c.val - h + T_F[fld], c))
            if mutate == "order2" and name == "tth":                     # one coefficient of the second order moved by 1e-3
                f_, a1, b1, h_, v_, c = ent[0]
                d = [[x * (1 + arb("0.001")) for x in g] if i == 2 else g for i, g in enumerate(c.d)]
                ent[0] = (f_, a1, b1, h_, v_, Jet(c.p, c.val, d))
            V = min(e[4] for e in ent)
            s.V[name] = V
            s.terms[name] = [(f, a, b, h, v - V, [[c.d[i][g] for g in range(s.H)] for i in range(K + 1)]) for f, a, b, h, v, c in ent]

    def coef(s, ex, bs, l):
        sp = C.ms.load_eqs()["sp"]
        syms = sorted(ex.free_symbols, key=str)
        names = [str(x) for x in syms]
        f = sp.lambdify(syms, ex, modules=[{}, "math"], cse=True)
        one = arb_series([1], C.N)
        vals = []
        Lc = [2, 2] if l == 2 else [1, 0]                                # l (l + q) = 2 (1 + e) / e at l = 2, 1 / e at l = 1
        for n in names:
            if n == "r":
                vals.append(Jet(1, 0, [[one] * C.G] + [zg() for _ in range(C.K - 1)]))
            elif n == "q":
                vals.append(Jet(0, -1, [[one] * C.G, [-one] * C.G] + [zg() for _ in range(C.K - 2)]))
            elif n == "L":
                vals.append(Jet(0, -1, [[arb_series([v], C.N)] * C.G for v in Lc] + [zg() for _ in range(C.K - 2)]))
            elif n == "kappa":
                vals.append(Jet.const(1))
            else:
                vals.append(bs[n])
        r = f(*vals)
        return r if isinstance(r, Jet) else Jet.const(r)

    # ------------------------------------------------------------------ the unknown vector: field, harmonic m, re / im, power of v
    def layout(s, names, harm):
        out, n = {}, 0
        for f in names:
            for m in harm[f]:
                for c in ((0,) if m == 0 else (0, 1)):
                    out[f, m, c] = slice(n, n + s.N)
                    n += s.N
        return out, n

    # ------------------------------------------------------------------ exact action, order by order
    def deriv(s, kind, f, lam, k, cache):
        """order k of d_t^a d_x^b of the field, as {(m, c): series}; f[j] = the unknowns of order j"""
        fld, a_, b_ = kind
        key = (kind, k)
        if key in cache:
            return cache[key]
        p = s.pF[fld]
        stage = [{(m, c): f[j].get((fld, m, c), C.zero) for m in s.harm[fld] for c in (0, 1)} for j in range(k + 1)]
        for _ in range(b_):
            stage = [{key_: p * x + 2 * dl(x) for key_, x in g.items()} for g in stage]
            p -= 1
        w = b_
        for _ in range(a_):
            new = []
            for j in range(k + 1):
                g = {}
                for m in s.harm[fld]:
                    re = (p + w) * stage[j][m, 0] + 2 * dl(stage[j][m, 0])
                    im = (p + w) * stage[j][m, 1] + 2 * dl(stage[j][m, 1])
                    for i in range(j + 1):
                        om, lm = s.om[i] * m, lam[i]
                        x, y = stage[j - i][m, 0], stage[j - i][m, 1]
                        re += lm * x - om * y
                        im += lm * y + om * x
                    g[m, 0], g[m, 1] = re, im
                new.append(g)
            stage = new
            w += 1
        for j in range(k + 1):
            cache[kind, j] = stage[j]
        return cache[key]

    def synth(s, g, fld, cache, key):
        if key not in cache:
            out = []
            for gg in range(s.H):
                t = C.zero
                for m in s.harm[fld]:
                    co, si = s.co[m][gg]
                    if m == 0:
                        t += g[m, 0]
                    else:
                        t += g[m, 0] * (2 * co) - g[m, 1] * (2 * si)
                out.append(t)
            cache[key] = out
        return cache[key]

    def residual(s, name, k, f, lam, cache):
        """e-order k (above the row's own) of the equation `name`, as {(m, c): series}"""
        acc = {}
        for fld, a_, b_, h, shift, Cd in s.terms[name]:
            for i in range(0, k - shift + 1):
                j = k - shift - i
                if all(x.length() == 0 for x in Cd[i]):
                    continue
                g = s.deriv((fld, a_, b_), f, lam, j, cache)
                gg = s.synth(g, fld, cache, ("s", fld, a_, b_, j))
                t = acc.setdefault(h, [C.zero] * s.H)
                for p in range(s.H):
                    if Cd[i][p].length() and gg[p].length():
                        t[p] += Cd[i][p] * gg[p]
        out = {}
        for h, t in acc.items():
            for m in s.row[name]:
                for c in ((0,) if m == 0 else (0, 1)):
                    r = C.zero
                    for p in range(s.H):
                        co, si = s.co[m][p]
                        r += t[p] * (co if c == 0 else -si)
                    r = r / s.H
                    r = upow(r, h) if h else r
                    out[m, c] = out.get((m, c), C.zero) + r
        return out

    def allres(s, k, f, lam, rows=EQS):
        cache = {}
        lay, n = s.layout(rows, s.row)
        v = [arb(0)] * n
        for name in rows:
            r = s.residual(name, k, f, lam, cache)
            for (m, c), x in r.items():
                v[lay[name, m, c]] = [y.mid() for y in cf(x)]
        return v

    def unvec(s, v):
        lay, n = s.layout(FIELDS, s.harm)
        return {key: arb_series([arb(x) for x in v[sl_]], C.N) for key, sl_ in lay.items()}

    # ------------------------------------------------------------------ the leading operator in float64
    def fmat(s, rows, lam):
        N = s.N
        a = float(C.a)
        k = np.arange(N)
        idx = k[:, None] - k[None, :]
        low = idx >= 0
        dlm = np.diag(k * 1.0)
        dlm[k[1:], k[:-1]] -= k[:-1]
        U = np.where((idx > 0), a, 0.0)
        Sh = np.zeros((N, N))
        Sh[k[:-1], k[1:]] = 1
        iU = np.where((idx == 0), 1.0 / a, 0) + np.where(idx == 1, -1.0 / a, 0)
        Ui = iU @ Sh
        col, nc = s.layout(FIELDS, s.harm)
        row, nr = s.layout(rows, s.row)
        A = np.zeros((nr, nc))
        th = np.pi * np.arange(s.H) / s.H
        om0 = float(s.om[0])
        cols = {f: [(m, c) for m in s.harm[f] for c in ((0,) if m == 0 else (0, 1))] for f in FIELDS}
        for name in rows:
            rr = [(m, c) for m in s.row[name] for c in ((0,) if m == 0 else (0, 1))]
            pro = np.array([(np.cos(m * th) if c == 0 else -np.sin(m * th)) / s.H for m, c in rr])
            for fld, a_, b_, h, shift, Cd in s.terms[name]:
                if shift:
                    continue
                Cg = np.array([[float(x) for x in cf(Cd[0][p])] for p in range(s.H)])
                if not np.any(Cg):
                    continue
                al, be = [], []
                for m, c in cols[fld]:
                    if m == 0:
                        al.append(np.ones(s.H))
                        be.append(np.zeros(s.H))
                    elif c == 0:
                        al.append(2 * np.cos(m * th))
                        be.append(-2 * np.sin(m * th))
                    else:
                        al.append(-2 * np.sin(m * th))
                        be.append(-2 * np.cos(m * th))
                wa = np.einsum("rg,cg,gn->rcn", pro, np.array(al), Cg, optimize=True)
                wb = np.einsum("rg,cg,gn->rcn", pro, np.array(be), Cg, optimize=True)
                Uh = np.eye(N)
                for _ in range(abs(h)):
                    Uh = (U if h > 0 else Ui) @ Uh
                Ta = np.where(low[None, None], wa[:, :, np.abs(idx)], 0.0)
                Tb = np.where(low[None, None], wb[:, :, np.abs(idx)], 0.0)
                Ta = np.einsum("ij,rcjk->rcik", Uh, Ta, optimize=True)
                Tb = np.einsum("ij,rcjk->rcik", Uh, Tb, optimize=True)
                for ci, (m, c) in enumerate(cols[fld]):
                    p = s.pF[fld]
                    Op = np.eye(N, dtype=complex)
                    for _ in range(b_):
                        Op = (p * np.eye(N) + 2 * dlm) @ Op
                        p -= 1
                    w = b_
                    for _ in range(a_):
                        Op = ((p + w + lam + 1j * om0 * m) * np.eye(N) + 2 * dlm) @ Op
                        w += 1
                    blk = Ta[:, ci] @ Op.real + Tb[:, ci] @ Op.imag
                    for ri, (mr, cr) in enumerate(rr):
                        A[row[name, mr, cr], col[fld, m, c]] += blk[ri]
        return A


def eigen(A0, A1, A2, chi, target, nev=6):
    """rates near target of (A0 + lam A1 + lam^2 A2) v = 0 by the companion form with zeta = lam chi"""
    N = len(A0)
    nz = chi.stop - chi.start
    assert np.abs(np.delete(A2, np.s_[chi], axis=1)).max() < 1e-9 * np.abs(A2).max()
    kind = complex if isinstance(target, complex) else float
    G = np.zeros((N + nz, N + nz), kind)
    B = np.zeros_like(G)
    G[:N, :N], G[N:, N:] = A0, np.eye(nz)
    B[:N, :N], B[:N, N:], B[N:, chi] = -A1, -A2[:, chi], np.eye(nz)
    rs = np.maximum(np.abs(G).max(1), np.abs(B).max(1))
    rs[rs == 0] = 1
    G /= rs[:, None]
    B /= rs[:, None]
    cs = np.maximum(np.abs(G).max(0), np.abs(B).max(0))
    cs[cs == 0] = 1
    G /= cs
    B /= cs
    sg = target + 0.0123
    lu = sl.lu_factor(G - sg * B)
    op = sla.LinearOperator(G.shape, matvec=lambda x: sl.lu_solve(lu, B @ x), dtype=kind)
    mu, V = sla.eigs(op, k=nev, which="LM", tol=1e-12, ncv=40, v0=np.random.default_rng(1).normal(size=len(G)))
    w = sg + 1 / mu
    o = np.argsort(abs(w - target))
    return w[o], (V[:, o] / cs[:, None])[:N]


def series(mod, lam0, v0, K, tag):
    A = [mod.fmat(EQS, x) for x in (0.0, 1.0, -1.0)]
    A0, A1, A2 = A[0], (A[1] - A[2]) / 2, (A[1] + A[2]) / 2 - A[0]
    Al = A0 + lam0 * A1 + lam0 ** 2 * A2
    dAl = A1 + 2 * lam0 * A2
    idx = int(np.argmax(np.abs(v0)))
    v0 = v0 / v0[idx]
    n = len(v0)
    B = np.zeros((n + 1, n + 1))
    B[:n, :n] = Al
    B[:n, n] = dAl @ v0
    B[n, idx] = 1
    rs = np.abs(B).max(1)
    B /= rs[:, None]
    lu = sl.lu_factor(B)
    lay = mod.layout(FIELDS, mod.harm)[0]
    f = [mod.unvec([arb(float(x)) for x in v0])]
    lam = [arb(float(lam0))]
    out = []
    for k in range(0, K + 1):
        if k:
            f.append(mod.unvec([arb(0)] * n))
            lam.append(arb(0))
        cur = [arb(float(x)) for x in v0] if k == 0 else [arb(0)] * n
        last = None
        t0 = time.time()
        # residual with the order's own unknowns at their present values, then updates through the leading operator alone
        res = mod.allres(k, f, lam)
        dcur, dlam = list(cur), lam[k]
        for it in range(60):
            big = max(abs(float(x)) for x in res) or 1e-300
            b = np.array([float(x / arb(big)) for x in res] + [0.0]) / rs
            d = sl.lu_solve(lu, b)
            step = np.abs(d).max() * big
            upd = [-(arb(float(x)) * arb(big)) for x in d[:n]]
            dlm = -(arb(float(d[n])) * arb(big))
            dcur = [(x + y).mid() for x, y in zip(dcur, upd)]
            dlam = (dlam + dlm).mid()
            # the leading operator's exact action on the update
            top = mod.allres(0, [mod.unvec(upd)], [lam[0]])
            if dlm != 0:
                g = [f[0]]
                eps = arb(2) ** -100
                r1 = mod.allres(0, g, [lam[0] + eps])
                r2 = mod.allres(0, g, [lam[0] - eps])
                top = [(t + (x - y) / (2 * eps) * dlm).mid() for t, x, y in zip(top, r1, r2)]
            res = [(x + y).mid() for x, y in zip(res, top)]
            scale = max(abs(float(x)) for x in dcur) + abs(float(dlam))
            if step < 1e-30 * scale or (k == 0 and step < 1e-30):
                break
            if last is not None and step > 0.5 * last and it > 4:
                break
            last = step
        f[k] = mod.unvec(dcur)
        lam[k] = dlam
        out.append(float(dlam))
        print(f"{tag} order {k:2d}: rate_k {float(dlam):+.12e} ratio {float(dlam) / out[-2] if k and out[-2] else 0:+.4f} passes {it + 1} step {step:.1e} of {scale:.1e} [{time.time() - t0:.0f} s]", flush=True)
    return out


def binomial(power, a, K):
    """the coefficients of (1 + a e)^power to order K"""
    out = [arb(1)]
    for k in range(1, K + 1):
        out.append((out[-1] * (power - (k - 1)) * a / k).mid())
    return out


class Planted:
    """a pencil with a known pair, rates mean -+ sqrt(square), among six other modes, between two matrices that depend on e.
    The pair starts at 0 and -1 and meets near e = 1/12; mean and square have the background's branch point, -1/A_BG"""

    def __init__(s, K, mutate=""):
        A, r = arb(A_BG), binomial(arb(1) / 2, arb(A_BG), K)
        s.mean = [arb(-1) / 2] + [(3 * r[k - 1] / 10).mid() for k in range(1, K + 1)]
        i = binomial(-arb(1) / 2, A, K)
        s.square = [(i[k] / 4 - (3 * i[k - 1] if k else 0)).mid() for k in range(K + 1)]
        n, rng = 8, np.random.default_rng(7)
        mat = lambda x: arb_mat([[arb(float(y)) for y in row] for row in x])
        L = [mat(rng.normal(size=(n, n)) + 4 * np.eye(n)), mat(rng.normal(size=(n, n)))]
        R = [mat(rng.normal(size=(n, n)) + 4 * np.eye(n)), mat(rng.normal(size=(n, n)))]
        zero = arb_mat(n, n)
        others = [-2.0, -3.0, -4.5, -6.0, -7.0, -8.0]
        second = [-2.5, -3.5, -5.0, -5.5, -6.5, -9.0]
        Q = [np.diag([1.0, 1.0] + [-x for x in second]), np.diag([0.0, 0.0] + [1.0] * 6)]
        inner = []                                  # the coefficients of e^m and lam^d of (lam - M(e)) Q(lam)
        for m in range(K + 1):
            M = arb_mat(n, n)
            M[0, 0] = M[1, 1] = s.mean[m]
            M[1, 0] = s.square[m]
            if m == 0:
                M[0, 1] = 1
                for j, x in enumerate(others):
                    M[2 + j, 2 + j] = x
            one = arb_mat(n, n)
            if m == 0:
                for j in range(n):
                    one[j, j] = 1
            inner.append([zero - M * mat(Q[0]), one * mat(Q[0]) - M * mat(Q[1]), one * mat(Q[1])])
        s.op = []
        for m in range(K + 1):
            row = []
            for d in range(3):
                total = arb_mat(n, n)
                for a in range(2):
                    for b in range(2):
                        if m - a - b >= 0:
                            total = total + L[a] * inner[m - a - b][d] * R[b]
                row.append((total.mid()))
            s.op.append(row)
        if mutate == "order2":
            s.op[2][0][0, 0] += arb(1) / 1000
        s.n, s.harm = n, None

    def layout(s, rows, harm):
        return {}, s.n

    def unvec(s, v):
        return list(v)

    def fmat(s, rows, x):
        return sum(x ** d * np.array([[float(s.op[0][d][i, j]) for j in range(s.n)] for i in range(s.n)]) for d in range(3))

    def allres(s, k, f, lam):
        power = [[arb(1)] + [arb(0)] * k]           # lam(e)^0, ^1, ^2
        for d in range(1, 3):
            power.append([sum((power[-1][i] * lam[j - i] for i in range(j + 1) if j - i < len(lam)), arb(0)) for j in range(k + 1)])
        total = arb_mat(s.n, 1)
        for i in range(min(k, len(f) - 1) + 1):
            v = arb_mat([[x] for x in f[i]])
            for d in range(3):
                for j in range(k - i + 1):
                    if power[d][j] != 0:
                        total += (s.op[k - i - j][d] * power[d][j]) * v
        return [total[i, 0].mid() for i in range(s.n)]


def planted_pair(K, prec, mutate):
    """the known pair through series() and summed(): its coefficients and its sums against the closed form"""
    ctx.prec = prec
    mod = Planted(K, mutate)
    lp, mp, mpf, _ = series_tools()
    rates = []
    for start in (0.0, -1.0):
        v0 = np.linalg.svd(mod.fmat(EQS, start))[2][-1]
        rates.append(series(mod, start, v0, K, f"planted {start:+g}"))
    a, b = ([mpf(x) for x in r] for r in rates)
    d = [(x - y) / 2 for x, y in zip(a, b)]
    got = dict(mean=[(x + y) / 2 for x, y in zip(a, b)], square=[sum(d[i] * d[k - i] for i in range(k + 1)) for k in range(K + 1)])
    worst = 0.0
    for q, known in (("mean", mod.mean), ("square", mod.square)):
        err = max(abs(float(got[q][k]) - float(known[k])) / abs(float(known[k])) for k in range(K + 1))
        print(f"{q}: largest relative error of the coefficients to order {K}: {err:.1e}")
        worst = max(worst, err)
    A = mpf(A_BG)
    sums = 0.0
    for D in (20, 8, 5):
        e = 1 / mpf(D - 2)
        exact = dict(mean=-mpf(1) / 2 + 3 * e * mp.sqrt(1 + A * e) / 10, square=(mpf(1) / 4 - 3 * e) / mp.sqrt(1 + A * e))
        for q in ("mean", "square"):
            med, half, _ = summed(lp, mp, mpf, got[q], D, "z")
            miss = float(abs(med - exact[q]))
            print(f"D {D} {q}: summed {float(med):+.9f}, known {float(exact[q]):+.9f}, miss {miss:.1e}, half range {float(half):.1e}")
            sums = max(sums, miss)
    print(f"planted pair: coefficients {worst:.1e} (bar 1e-10), sums {sums:.1e} (bar 1e-3)")
    if not (worst < 1e-10 and sums < 1e-3):
        sys.exit("the planted pair is missed")


def unused_size(mod, U, w, v):
    """the residual of each equation the solve leaves out, against the size of its terms, at low orders and harmonics"""
    res = {}
    for nm, (u0, u1, u2) in U.items():
        a, b, c = u0, (u1 - u2) / 2, (u1 + u2) / 2 - u0
        r = a @ v + w * (b @ v) + w ** 2 * (c @ v)
        size = (np.abs(a) + abs(w) * np.abs(b) + abs(w) ** 2 * np.abs(c)) @ np.abs(v)
        low = np.concatenate([np.arange(sl_.start, sl_.start + mod.N // 3)
                              for (f, m, cc), sl_ in mod.layout((nm,), mod.row)[0].items() if m <= 4])
        res[nm] = float(np.abs(r[low]).max() / np.abs(size[low]).max())
    return res


def spectrum_run(state, J, M, prec):
    """the l = 2 rates at D = infinity next to 0 and to i omega"""
    ctx.prec = prec
    mod = Model(state, J, M, 2, 2, "")
    A = [mod.fmat(EQS, x) for x in (0.0, 1.0, -1.0)]
    A0, A1, A2 = A[0], (A[1] - A[2]) / 2, (A[1] + A[2]) / 2 - A[0]
    lay, n = mod.layout(FIELDS, mod.harm)
    chi = slice(min(s_.start for (f, m, c), s_ in lay.items() if f == "chi"), n)
    U = {nm: [mod.fmat((nm,), x) for x in (0.0, 1.0, -1.0)] for nm in UNUSED}
    om = float(mod.om[0])
    print(f"omega at D = infinity {om:.10f}, J {J} M {M}; a mode solves the equations left out to under 3e-3")
    for name, target in (("0", 0.0), ("i omega", complex(1e-3, om))):
        w, V = eigen(A0, A1, A2, chi, target, nev=4)
        for i in range(len(w)):
            res = unused_size(mod, U, w[i], V[:, i])
            print(f"  near {name}: {w[i].real:+.6f} {w[i].imag:+.6f}i  unused " + " ".join(f"{k_} {x_:.1e}" for k_, x_ in res.items())
                  + ("" if max(res.values()) < 3e-3 else "  not a mode"))


def series_run(state, out, targets, J, M, K, prec, l, mutate):
    ctx.prec = prec
    t0 = time.time()
    mod = Model(state, J, M, K, l, mutate)
    print(f"model built [{time.time() - t0:.0f} s], row orders {mod.V}", flush=True)
    A = [mod.fmat(EQS, x) for x in (0.0, 1.0, -1.0)]
    A0, A1, A2 = A[0], (A[1] - A[2]) / 2, (A[1] + A[2]) / 2 - A[0]
    lay, n = mod.layout(FIELDS, mod.harm)
    chi = slice(min(s_.start for (f, m, c), s_ in lay.items() if f == "chi"), n)
    U = {nm: [mod.fmat((nm,), x) for x in (0.0, 1.0, -1.0)] for nm in UNUSED}
    rng = np.random.default_rng(3)
    x = rng.normal(size=n) * np.tile(0.3 ** np.arange(mod.N), n // mod.N)
    e1 = np.array([float(y) for y in mod.allres(0, [mod.unvec([arb(float(t)) for t in x])], [arb("0.37")])])
    e2 = (A0 + 0.37 * A1 + 0.37 ** 2 * A2) @ x
    rel = float(np.abs(e1 - e2).max() / np.abs(e1).max())
    print(f"{n} unknowns; float64 operator against the exact action: rel {rel:.1e} [{time.time() - t0:.0f} s]", flush=True)
    assert rel < 1e-9, "the float64 operator is not the exact action's"
    result, unused = {}, {}
    for tg in targets:
        w, V = eigen(A0, A1, A2, chi, tg)
        best = None
        for i in range(len(w)):
            v = V[:, i]
            res = unused_size(mod, U, w[i], v)
            print(f"  near {tg:+g}: {w[i].real:+.10f} {w[i].imag:+.10f}i unused equations "
                  + " ".join(f"{k_} {x_:.1e}" for k_, x_ in res.items()), flush=True)
            # at l = 1 the traceless angular equation does not exist
            if best is None and abs(w[i].imag) < 1e-8 and max(v_ for n_, v_ in res.items() if l != 1 or n_ != "thth") < 3e-3:
                best = (float(w[i].real), np.real(v / v[np.argmax(np.abs(v))]), res)
        if best is None:
            sys.exit(f"no physical real rate near {tg}")
        unused[f"{tg:g}"] = best[2]
        result[f"{tg:g}"] = series(mod, best[0], best[1], K, f"l={l} {tg:+g}")
    row = dict(state=os.path.basename(state), J=J, M=M, K=K, prec=prec, l=l, mutate=mutate, operator_rel=rel, unused=unused,
               rates=result, omega=[float(x) for x in mod.om], seconds=time.time() - t0)
    with open(out, "w") as h:
        json.dump(row, h, indent=1)
        h.write("\n")
    if l == 1:
        translation(result)


def translation(result):
    """at l = 1 the translation has rate 1 at every D: its series is 1 and then nothing"""
    worst = max(abs(x - (k == 0)) / 30.0 ** k for k, x in enumerate(result["1"]))
    print(f"translation (rate 1 at every D): largest error, order k over 30^k: {worst:.1e}")
    if not worst < 1e-8:                        # at J 40; one coefficient moved by 1e-3 gives 1.6e-7
        sys.exit("the translation is missed")


A_BG = "18.2932"   # the background's nearest singular point is at e = -1 / A_BG (large_d_series.csv, column sing)


def fractions(lp, mpf, mp, c, N):
    """several fractions of polynomials of near-equal degrees through the first N coefficients of c, and their poles"""
    out = []
    for m in range(4):
        L = N // 2
        M = N - 1 - L - m
        if M < 1:
            continue
        try:
            out.append(lp.fraction(c[:N], L, M))
        except ZeroDivisionError:
            pass
    return out


def series_tools():
    """large_d_period.py's fractions and recast, the two runs' means and squares, and the sums at one D"""
    inner_conv()
    argv, sys.argv = sys.argv, sys.argv[:1]
    import large_d_period as lp
    sys.argv = argv
    from mpmath import mp, mpf, polyroots
    mp.dps = 60
    return lp, mp, mpf, polyroots


def pair_runs(paths, mpf):
    runs = []
    for path in paths:
        with open(path) as h:
            row = json.load(h)
        a, b = ([mpf(x) for x in row["rates"][k]] for k in ("0", "-1"))
        n = len(a)
        d = [(x - y) / 2 for x, y in zip(a, b)]
        runs.append(dict(mean=[(x + y) / 2 for x, y in zip(a, b)], square=[sum(d[i] * d[k - i] for i in range(k + 1)) for k in range(n)],
                         name=f"J{row['J']} M{row['M']}"))
    return runs


def summed(lp, mp, mpf, c, D, form):
    """c, a series in e, at D: the median over the fractions and 3 truncations, the half range and the middle half range"""
    A = 1 / mpf(A_BG)
    e = x = 1 / (mpf(D) - 2)
    if form == "z":
        t = mp.sqrt((e + A) / ((1 - e) * A))
        x, c = (t - 1) / (t + 1), lp.recast(c, A)
    v = []
    for N in (len(c) - 4, len(c) - 2, len(c)):
        for p, den in fractions(lp, mpf, mp, c, N):
            v.append(sum(y * x ** i for i, y in enumerate(p)) / sum(y * x ** i for i, y in enumerate(den)))
    v.sort()
    return ((v[(len(v) - 1) // 2] + v[len(v) // 2]) / 2, (v[-1] - v[0]) / 2, (v[3 * len(v) // 4] - v[len(v) // 4]) / 2)


def sum_run(paths, terms, Ds):
    """the mean of the pair and the square of half its difference, as series in e, summed at each D"""
    lp, mp, mpf, polyroots = series_tools()
    runs = pair_runs(paths, mpf)
    n = min(len(r["mean"]) for r in runs)
    print(f"coefficients of e^k; agreement is |difference| / |value| between {' and '.join(r['name'] for r in runs)}")
    print("k   mean                 agreement  square               agreement")
    for k in range(n):
        line = f"{k:2d}"
        for q in ("mean", "square"):
            v = runs[-1][q][k]
            ag = abs(v - runs[0][q][k]) / abs(v) if len(runs) > 1 and v else 0
            line += f"  {mp.nstr(v, 12):20s} {float(ag):.1e}  "
        print(line)
    n = min(n, terms) if terms else n
    for q in ("mean", "square"):
        c = runs[-1][q][:n]
        for form in ("z", "e"):
            print(f"\n{q}, fractions in {form}" + (f", z from A = {A_BG}" if form == "z" else "") + "; +- is the half range over "
                  "the fractions and over 3 truncations, not a bound")
            for D in Ds:
                med, half, mid = summed(lp, mp, mpf, c, D, form)
                print(f"  D {float(D):7g}  {float(med):+.6g}  +- {float(half):.1e}  middle half +- {float(mid):.1e}")
        for N in (n - 4, n - 2, n):
            M = (N - 1) // 2
            den = lp.fraction(c[:N], N - 1 - M, M)[1]
            roots = sorted(polyroots(den[::-1], maxsteps=400, extraprec=400), key=abs)[:4]
            print(f"  {q}: nearest poles in e of [{N - 1 - M}/{M}]:", "  ".join(mp.nstr(r, 4) for r in roots))
    c = runs[-1]["square"][:n]
    at = lambda D: summed(lp, mp, mpf, c, D, "z")
    lo, hi = mpf(30), mpf(35)
    assert at(lo)[0] < 0 < at(hi)[0], "the square does not change sign between D 30 and 35"
    for _ in range(30):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if at(m)[0] < 0 else (lo, m)
    slope = (at(lo + mpf("0.5"))[0] - at(lo - mpf("0.5"))[0])
    print(f"\nthe two meet (square 0) at D {float(lo):.5f}  +- {float(at(lo)[2] / slope):.1e} (middle half of the square over its slope)")


def shot_rows(paths):
    """the shooting rows that are results, the one of least change for each D and line"""
    best = {}
    for path in paths:
        with open(path) as h:
            for line in h:
                r = json.loads(line)
                if r.get("dip", 0) < 1.5 or r["change"] > 1e-3 or r["mutate"]:
                    continue
                key = (round(r["D"], 4), r["line"] if r["line"] in ("hi", "lo") else "pair")
                if key not in best or r["change"] < best[key]["change"]:
                    best[key] = r
    return best


def grid_rows(paths):
    """the grid program's eigenvalues by D, one list per file"""
    out = {}
    for path in paths:
        with open(path) as h:
            vals = {}
            for row in csv.reader(h):
                if row and row[0] != "D":
                    vals.setdefault(round(float(row[0]), 4), dict(om=float(row[1]), M=row[5], Nx=row[4], ev=[]))["ev"].append(complex(float(row[8]), float(row[9])))
        for D, v in vals.items():
            out.setdefault(D, []).append(v)
    return out


def line_row(D, om, a, b, program, resolution, change):
    """a, b: the two rates when both are real, else the rate and None. square is (half the split)^2, or minus the square of the
    frequency's distance from the nearer of 0 and omega (column lock: which of the two)"""
    im = abs(a.imag)
    if b is None:
        lock = int(abs(om - im) < im)
        mean, square = a.real, -(abs(om - im) if lock else im) ** 2
        return [D, a.real, im, "", mean, square, lock, program, resolution, change]
    mean, square = (a.real + b.real) / 2, ((a.real - b.real) / 2) ** 2
    return [D, a.real, im, b.real, mean, square, int(abs(om - im) < im), program, resolution, change]


A1 = 3.0324  # solution 1's first step of 1/gamma, notes/FIRST_ORDER.md section 6


def table_run(out, shots, series, grids, Ds, wide, a1, gate):
    lp, mp, mpf, _ = series_tools()
    runs = pair_runs(series, mpf)
    rows, bad, est, far = [], 0, {}, 0
    for D in Ds:
        got = {}
        for q in ("mean", "square"):
            v = [summed(lp, mp, mpf, r[q], D, "z") for r in runs]
            got[q] = v[-1][0], float(max(abs(v[-1][0] - v[0][0]), v[-1][2]))
        (mean, dm), (square, dq) = got["mean"], got["square"]
        assert square > 0, f"D {D}: the series pair is not real"
        h = mp.sqrt(square)
        change = dm + dq / (2 * float(h))
        assert change < gate, f"D {D}: the series is good to {change:.1e} only"
        rows.append(line_row(float(D), 1.0, complex(float(mean + h)), complex(float(mean - h)), "series",
                             " ".join(f"K{len(r['mean']) - 1} {r['name']}" for r in runs[-1:]), float(change)))
    # the first slope of the line, from the two largest D, against the critical exponent's a1
    (D1, f1), (D2, f2) = [(float(r[0]) - 2, r[1]) for r in sorted(rows, key=lambda r: -r[0])[:2]]
    slope = (f1 * D1 ** 2 - f2 * D2 ** 2) / (D1 - D2)
    off = abs(slope + a1) > 1e-3
    print(f"the line's first slope in 1/(D - 2) is {slope:.5f}; -a1 = {-a1:.5f}" + ("  MISS" if off else ""))
    for D in wide:
        v = {q: [summed(lp, mp, mpf, r[q], D, "z") for r in runs] for q in ("mean", "square")}
        mean, square = v["mean"][-1][0], v["square"][-1][0]
        change = max(abs(mean - v["mean"][0][0]), v["mean"][-1][2])
        est[float(D)] = float(change), float(max(abs(square - v["square"][0][0]), v["square"][-1][2]))
        rows.append([float(D), "", "", "", float(mean), float(square), 0, "series-sum", runs[-1]["name"], float(change)])
    best = shot_rows(shots)
    for D in sorted({k[0] for k in best}):
        got = {n: best[(D, n)] for n in ("hi", "lo", "pair") if (D, n) in best}
        r = min(got.values(), key=lambda v: v["change"])
        z = lambda v: complex(v["re"], v["im"])
        res = f"J{r['J']} J{r['J_b']}"
        if "hi" in got and "lo" in got and abs(z(got["hi"]) - z(got["lo"])) > 1e-2:
            rows.append(line_row(r["D"], r["omega"], z(got["hi"]), z(got["lo"]), "shoot", res,
                                 max(got["hi"]["change"], got["lo"]["change"])))
        else:
            rows.append(line_row(r["D"], r["omega"], z(r), None, "shoot", res, r["change"]))
    for D, files in sorted(grid_rows(grids).items()):
        ref = sorted((v for v in rows if v[7] in ("shoot", "series") and abs(v[0] - D) < 1e-3), key=lambda v: v[7] != "shoot")
        files = sorted(files, key=lambda f: (int(f["M"]), int(f["Nx"])))[-2:]
        assert ref and len(files) == 2, f"D {D}: needs a shooting or series row and two grid resolutions"
        ref, om = ref[0], files[-1]["om"]
        targets = [complex(ref[1], ref[2])] + ([complex(ref[3], ref[2])] if ref[3] != "" else [])
        picks, miss = [], 0.0
        for t in targets:
            # a rate is known up to 2 i omega and conjugation
            fold = lambda z: complex(z.real, abs((z.imag + om) % (2 * om) - om))
            two = [min((fold(z) for z in f["ev"]), key=lambda z: abs(z - fold(t))) for f in files]
            picks.append(two)
            miss = max(miss, abs(two[-1] - fold(t)))
        change = max(abs(p[1] - p[0]) for p in picks)
        res = " ".join(f"Nx{f['Nx']} M{f['M']}" for f in files)
        rows.append(line_row(ref[0], om, picks[0][-1], picks[1][-1] if len(picks) > 1 else None, "grid", res, change))
        print(f"D {D}: grid Nx{files[-1]['Nx']} against {ref[7]} {miss:.1e}, grid's two resolutions {change:.1e}"
              + ("" if miss <= gate else "  MISS"))
        bad += miss > gate
    for D, (dm, dq) in sorted(est.items(), reverse=True):
        v = {w[7]: w for w in rows if abs(w[0] - D) < 1e-4 and w[7] in ("shoot", "series-sum")}
        if len(v) < 2:
            continue
        ref, got = v["shoot"], v["series-sum"]
        # the sum is about frequency 0, so a complex pair's square is -im^2 whatever it locks to
        square = -ref[2] ** 2 if ref[3] == "" else ref[5] if not ref[6] else None
        mm, mq = abs(got[4] - ref[4]), None if square is None else abs(got[5] - square)
        sm, sq = ref[9], 2 * ref[9] * abs(square or 0) ** 0.5      # the shooting row's own error
        miss = mm > dm + sm or (mq is not None and mq > dq + sq)
        print(f"D {D}: summed mean off shooting by {mm:.1e}, estimates {dm:.1e} + {sm:.1e}"
              + ("" if mq is None else f"; square by {mq:.1e}, estimates {dq:.1e} + {sq:.1e}") + ("  MISS" if miss else ""))
        far += miss
    rows.sort(key=lambda v: (-v[0], v[7]))
    with open(out, "w") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["D", "re", "im", "re2", "mean", "square", "lock", "program", "resolution", "change"])
        for v in rows:
            w.writerow([f"{v[0]:.6f}"] + [f"{x:.9f}" if isinstance(x, float) else x for x in v[1:6]] + v[6:9] + [f"{v[9]:.1e}"])
    print(f"{out}: {len(rows)} rows, {bad} grid point(s) over {gate:g}")
    return bad, off, far


def mode_vector(mode, cut, shift=0, conj=False):
    """the four fields' harmonics up to cut, after an even shift and conjugation (the rate is defined up to both)"""
    out = []
    for m, u in mode:
        if conj:
            m, u = -m[::-1], u[:, ::-1].conj()
        a = np.zeros((u.shape[0], 2 * cut + 1), complex)
        for i, k in enumerate(m):
            if abs(int(k) + shift) <= cut:
                a[:, int(k) + shift + cut] = u[:, i]
        out.append(a.ravel())
    v = np.concatenate(out)
    n = np.linalg.norm(v)
    return v / n if n else v


def in_span(mode, partners, cut):
    """the share of the mode's norm that lies in the span of the partners' vectors"""
    Q = np.linalg.qr(np.array(partners).T)[0]
    return max(float(np.linalg.norm(Q.conj().T @ mode_vector(mode, cut, s, c))) for s in range(-6, 7, 2) for c in (False, True))


def overlap_run(shots, cut, mutate):
    """each solved D joined to the next by its eigenvector; shots: the SHOOT.jsonl files, each with its modes beside it"""
    at = {}
    for path in shots:
        with open(path) as h:
            for line in h:
                r = json.loads(line)
                f = os.path.join(os.path.dirname(path), "%f_%s.npz" % (r["D"], r["line"]))
                if r["dip"] >= 1.5 and r["change"] <= 1e-3 and r["mutate"] is None and os.path.exists(f):
                    at.setdefault(round(r["D"], 4), {})[r["line"]] = f
    modes = {}
    for D, files in at.items():
        for name, f in files.items():
            z = np.load(f)
            modes.setdefault(D, {})["lo" if name == "lo" else "front"] = [(z["m_" + k], z[k]) for k in ("H1", "H2", "K", "chi")]
    Ds = sorted((D for D in modes if "front" in modes[D]), reverse=True)
    bad = []
    for a, b in zip(Ds, Ds[1:]):
        below = modes[b]
        if mutate == "fields":                      # the control: chi and K trade places on one side
            below = {k: [v[0], v[1], v[3], v[2]] for k, v in below.items()}
        x, y = modes[a]["front"], below["front"]
        alone = in_span(y, [mode_vector(x, cut)], cut)
        span = 0.0
        if alone < 0.99:                            # near a meeting or a lock the two partners turn into each other
            for side, other in ((modes[a], y), (below, x)):
                partners = [mode_vector(side[k], cut, 0, c) for k in side for c in (False, True)]
                span = max(span, in_span(other, partners, cut))
        ok = max(alone, span) >= 0.99
        if not ok:
            bad.append((a, b))
        print(f"{a:9.4f} -> {b:9.4f}  overlap {alone:.5f}" + (f"  in the partners' span {span:.5f}" if alone < 0.99 else "")
              + ("" if ok else "  NOT JOINED"))
    print(f"{len(Ds) - 1} steps from D {Ds[0]:g} to {Ds[-1]:g}, harmonics to {cut}; not joined: "
          + (", ".join(f"{a:g}-{b:g}" for a, b in bad) if bad else "none"))
    return len(bad)


def lock_run(table, mutate):
    """inside the two locks, half the split of the growth against polynomials in D of the square through solved points outside them"""
    sys.path.append(os.path.join(HERE, "..", "proof"))
    import la

    with open(table) as h:
        rows = [r for r in csv.DictReader(h) if r["program"] in ("shoot", "grid")]
    by = {float(r["D"]): r for r in rows if r["program"] == "shoot"}
    inside = [r for r in rows if float(r["D"]) == 6.0]
    assert inside, "no solved row at D 6"
    bad = 0
    for stencil, gated in (((5.25, 5.5, 5.75, 6.25, 6.5, 6.75), True), ((5.5, 5.75, 6.25, 6.5), False)):
        # the control takes each swinging point's frequency from 0, not from the lock's own multiple
        sq = [-float(by[D]["im"]) ** 2 if mutate == "multiple" else float(by[D]["square"]) for D in stencil]
        q = np.polyval(la.polyfit(np.array(stencil) - 6, sq, len(stencil) - 1), 0.0)
        pred = float(np.sqrt(max(q, 0.0)))
        for r in inside:
            half = abs(float(r["re"]) - float(r["re2"])) / 2
            miss = pred / half - 1
            off = gated and abs(miss) > 0.05
            bad += off
            print(f"D 6, {r['program']}: half the split {half:.5f}; degree {len(stencil) - 1} through D {stencil[0]:g}..{stencil[-1]:g}"
                  f" gives {pred:.5f} ({miss:+.1%})" + ("  MISS" if off else "" if gated else "  (not gated)"))
    # above D 32 the pair is locked to frequency 0: extrapolate from the swinging points below it, which hangs on the degree
    near = sorted(D for D in by if 25 <= D < 32)
    for D in sorted(D for D in by if D > 33 and by[D]["re2"]):
        half = abs(float(by[D]["re"]) - float(by[D]["re2"])) / 2
        for deg in (2, 3, 4):
            c = la.polyfit(np.array(near) - 28, [float(by[x]["square"]) for x in near], deg)
            pred = float(np.sqrt(max(np.polyval(c, D - 28), 0.0)))
            print(f"D {D:.4f}, shoot: half the split {half:.5f}; degree {deg} through D {near[0]:.2f}..{near[-1]:.2f}"
                  f" gives {pred:.5f} ({pred / half - 1:+.1%})  (not gated)")
    return bad


def plot_run(table, check):
    """l2_line.svg beside the table: the rates, their frequency, and the series' mean of the pair against the solved one"""
    sys.path.append(os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G

    with open(table) as h:
        rows = list(csv.DictReader(h))
    num = lambda v: float(v) if v != "" else None
    by = {}
    for r in rows:
        by.setdefault(r["program"], []).append({k: (v if k in ("program", "resolution") else num(v)) for k, v in r.items()})
    for v in by.values():
        v.sort(key=lambda r: -r["D"])
    series, wide, shoot, grid = (by.get(k, []) for k in ("series", "series-sum", "shoot", "grid"))
    BLUE, ORANGE, GREEN, PURPLE = G.SERIES[0], G.SERIES[1], G.SERIES[2], G.SERIES[6]
    svg = G.Svg(1000, surface="#ffffff")

    def poly(X, Y, pts, color, dash="", width=2):
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        svg.add(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{extra} points="'
                + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in pts) + '"/>')

    def dot(x, y, color, tip, r=4.5):
        svg.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}" stroke="{G.SURFACE}" stroke-width="1"><title>{G.esc(tip)}</title></circle>')

    def ring(x, y, tip, dash=""):
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        svg.add(f'<rect x="{x - 7:.1f}" y="{y - 7:.1f}" width="14" height="14" fill="none" stroke="{G.INK}" stroke-width="1.6"{extra}>'
                f'<title>{G.esc(tip)}</title></rect>')

    def key(x, y, items):
        for i, (kind, color, label) in enumerate(items):
            yy = y + 18 * i
            if kind == "line":
                svg.line(x, yy, x + 22, yy, color, 2)
            elif kind == "dash":
                svg.add(f'<line x1="{x:.1f}" y1="{yy:.1f}" x2="{x + 22:.1f}" y2="{yy:.1f}" stroke="{color}" stroke-width="1.5" stroke-dasharray="5 4"/>')
            elif kind == "band":
                svg.add(f'<rect x="{x:.1f}" y="{yy - 6:.1f}" width="22" height="12" fill="{color}" fill-opacity="0.22"/>')
            elif kind in ("ring", "open"):
                ring(x + 11, yy, label, "" if kind == "ring" else "3 3")
            else:
                dot(x + 11, yy, color, label)
            svg.text(x + 30, yy + 4, label, size=12, fill=G.INK)

    y = G.caption(svg, 16, 26, "Solution 1's l = 2 mode, followed from infinite D (rate 0) down to where it grows, D 3.973",
                  "Growth rate (above 0 the mode grows) of the scalar l = 2 pair on this line, against the dimension D on a log scale.")
    top, H = y + 10, 340
    X, Y = G.axes(svg, 90, top, 870, H, (3.3, 12000, "log"), (-1.05, 0.55), "dimension D", "growth rate",
                  xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    svg.line(X(3.3), Y(0), X(12000), Y(0), G.INK_SOFT, 1.2)
    poly(X, Y, [(r["D"], r["re"]) for r in series], BLUE)
    poly(X, Y, [(r["D"], r["re2"]) for r in series], ORANGE)
    # joined through the mean of the pair, which stays smooth where the two rates lock or part
    mid = lambda r: r["mean"]
    poly(X, Y, [(r["D"], mid(r)) for r in series if r["D"] <= 50] + [(r["D"], mid(r)) for r in shoot], PURPLE, "5 4", 1.5)
    for r in shoot:
        if r["re2"] is None:
            dot(X(r["D"]), Y(r["re"]), PURPLE, f"D {r['D']:g}: {r['re']:.6f} +- {r['im']:.6f} i")
        else:
            dot(X(r["D"]), Y(r["re"]), BLUE, f"D {r['D']:g}: {r['re']:.6f}")
            dot(X(r["D"]), Y(r["re2"]), ORANGE, f"D {r['D']:g}: {r['re2']:.6f}")
    for r in grid:
        ref = next((v for v in shoot + series if abs(v["D"] - r["D"]) < 1e-3))
        for k in ("re", "re2"):
            if r[k] is not None:
                off = abs(complex(r[k] - ref[k], r["im"] - ref["im"]))
                ring(X(r["D"]), Y(r[k]), f"D {r['D']:g}, grid: {r[k]:.6f}, {off:.0e} off", "" if off <= 1e-6 else "3 3")
    G.callout(svg, X(3.9733), Y(0), "grows below D 3.973", dx=60, dy=-44)
    G.callout(svg, X(32), Y(-0.475), "the two real rates meet near D 32", dx=50, dy=58)
    key(X(230), Y(0.50), [("line", BLUE, "one rate of a split pair (line: the series)"), ("line", ORANGE, "the other rate of it"),
                          ("dot", PURPLE, "a conjugate pair: its growth"), ("dash", PURPLE, "mean of the pair (dashed)"),
                          ("ring", "", "a second program agrees to 1e-6"), ("open", "", "a second program is off by more")])
    top2 = top + H + 92
    svg.text(16, top2 - 20, "Its frequency: 0 for real rates, up to the echo frequency near D 6, back to 0 near D 4.25, then up again", size=12, fill=G.INK)
    X2, Y2 = G.axes(svg, 90, top2, 870, 190, (3.3, 45, "log"), (0, 4), "dimension D", "frequency |Im rate|",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    pts = [(r["D"], r["im"]) for r in shoot if r["D"] <= 45]
    poly(X2, Y2, pts, PURPLE)
    for a, b in pts:
        dot(X2(a), Y2(b), PURPLE, f"D {a:g}: {b:.6f}")
    top3 = top2 + 190 + 92
    svg.text(16, top3 - 36, "What the series can say: the mean of the pair, which would be 0 at the onset", size=12, fill=G.INK)
    svg.text(16, top3 - 20, "Its spread grows from nothing to 0.08 by D 4, and it levels off far below 0. The solved values climb to 0.",
             size=10)
    X3, Y3 = G.axes(svg, 90, top3, 870, 260, (3.6, 45, "log"), (-0.62, 0.05), "dimension D", "mean of the two rates",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v + 0:g}")
    svg.line(X3(3.6), Y3(0), X3(45), Y3(0), G.INK_SOFT, 1.2)
    band = sorted([(r["D"], r["mean"], r["change"]) for r in wide + series if r["D"] <= 45])
    svg.add(f'<polygon fill="{GREEN}" fill-opacity="0.22" points="'
            + " ".join(f"{X3(d):.1f},{Y3(m + c):.1f}" for d, m, c in band) + " "
            + " ".join(f"{X3(d):.1f},{Y3(m - c):.1f}" for d, m, c in reversed(band)) + '"/>')
    poly(X3, Y3, [(d, m) for d, m, c in band], GREEN)
    for r in shoot:
        if 3.6 <= r["D"] <= 45 and -0.62 <= r["mean"] <= 0.05:
            dot(X3(r["D"]), Y3(r["mean"]), PURPLE, f"D {r['D']:g}: {r['mean']:.6f}")
    G.callout(svg, X3(3.9733), Y3(0), "solved: onset", dx=50, dy=28)
    key(X3(14), Y3(-0.04), [("line", GREEN, "series, summed without a fit"), ("band", GREEN, "its spread over ways of summing (not a bound)"),
                            ("dot", PURPLE, "solved at that D")])
    foot = G.footnote(svg, ["solver/newmath/l2_line.csv, written by l2_line.py table; l2_line.py plot"], None,
                      ["numerical evidence; float64 shooting, the series in 500 bits; a second pair, nearer 0 at D 19 to 60, is not drawn"], top3 + 260 + 52,
                      "https://github.com/nmoinvaz/choptuik-large-d")
    text, out = svg.finish(foot + 26), os.path.join(os.path.dirname(os.path.abspath(table)), "l2_line.svg")
    print("| D | program | rate | frequency | second rate | mean |\n|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {float(r['D']):g} | {r['program']} | {r['re']} | {r['im']} | {r['re2']} | {r['mean']} |")
    if check:
        with open(out) as f:
            same = f.read() == text
        print("l2_line.svg", "is current" if same else "DIFFERS")
        return 0 if same else 1
    with open(out, "w") as f:
        f.write(text)
    return 0


def main(argv):
    args = [v for v in argv if not v.startswith("--")]
    kw = dict(v[2:].split("=", 1) if "=" in v else (v[2:], "1") for v in argv if v.startswith("--"))
    assert args and args[0] in ("shoot", "series", "spectrum", "sum", "table", "plot", "lock", "overlap", "planted"), __doc__
    if args[0] == "sum":
        Ds = [v for v in kw.get("D", "200,100,40,32,20,12,10,8,6,5,4,3.9733").split(",")]
        sum_run(args[1:], int(kw.get("terms", 0)), Ds)
        return
    if args[0] == "table":
        files = lambda k: [v for v in kw.get(k, "").split(",") if v]
        bad, off, far = table_run(args[1], args[2:], files("series"), files("grid"), files("D"), files("wide"), float(kw.get("a1", A1)),
                             float(kw.get("gate", 1e-6)))
        why = ([f"{bad} grid point(s) miss"] if bad else []) + (["the line's slope misses a1"] if off else [])
        why += [f"{far} summed point(s) off the shooting row by more than the estimate"] if far else []
        sys.exit("; ".join(why) if why else 0)
    if args[0] == "planted":
        planted_pair(int(kw.get("K", 30)), int(kw.get("prec", 400)), kw.get("mutate", ""))
        return
    if args[0] == "overlap":
        bad = overlap_run(args[1:], int(kw.get("cut", 4)), kw.get("mutate", ""))
        sys.exit(f"{bad} step(s) not joined" if bad else 0)
    if args[0] == "lock":
        bad = lock_run(args[1], kw.get("mutate", ""))
        sys.exit("the fit misses the split inside the lock" if bad else 0)
    if args[0] == "plot":
        sys.exit(plot_run(args[1], "check" in kw))
    if args[0] == "spectrum":
        spectrum_run(args[1], int(kw.get("J", 30)), int(kw.get("M", 11)), int(kw.get("prec", 300)))
        return
    if args[0] == "series":
        l = int(kw.get("l", 2))
        targets = [float(x) for x in kw.get("targets", "1" if l == 1 else "0,-1").split(",")]
        assert kw.get("mutate", "") in ("", "coupling", "order2"), kw["mutate"]
        series_run(args[1], args[2], targets, int(kw.get("J", 40)), int(kw.get("M", 15)), int(kw.get("K", 14)),
                   int(kw.get("prec", 400)), l, kw.get("mutate", ""))
        return
    guess = complex(*map(float, kw["guess"].split(",")))
    assert kw.get("mutate") in (None, "coupling"), kw["mutate"]
    bad = shoot(args[1:], kw["raw"], guess, kw.get("name", "pair"), kw.get("mutate"), int(kw.get("J", 0)))
    sys.exit(f"{bad} row(s) are no result (dip under 1.5 or change over 1e-3)" if bad else 0)


if __name__ == "__main__":
    main(sys.argv[1:])
