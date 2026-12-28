#!/usr/bin/env python3
"""Second program for the echoing solutions of the center series at D = infinity (#1326).

The equations are the ones of proof/A_all.md 1, with u = xi^2, e = 1/n, e1 = 1/(n-1), L = d/dtheta:

    (2T+1+w L) Y = (1+e(2T+1))(cZ),   u (2T+2+w L) Z = 2T(cY),   c = exp(1/2 int E du),
    (1+e1(2T+2)) E = P + e1 uE(P-E),  P = (Y^2 + e uZ^2)/2,      T = u d/du,

Y and Z with odd harmonics, E and c with even ones, c = 1 at u = 0 and Re Y_{0,1} = 0.
A state is w and the coefficients Y_{j,mu} of x^j exp(i mu theta), j <= J, 0 < mu <= M, where x is u or
v = u/(u + a).  The field is real, so Y_{j,-mu} is the conjugate of Y_{j,mu}.  Three state files are read: the text of
ladder/ ("M J a", omega, then for each power the re and im of the K harmonics of Y_j and of Z_j; powers of v),
the certified centers of nk_point.py (JSON with rho; powers of u) and this script's JSON.

    planted [--var=u|v] [--mutate=coef]      the evaluator against point values formed by quadrature (mpmath)
    residual --state=F [--mutate=coef]       both equations on a state, every product in full
    newton --state=F [--var=u|v] [--M=..] [--J=..] [--D=..] [--steps=..] [--mutate=jacobian]
                                             Newton by my own elimination on a larger cut (finite D: use v
                                             past solution 1, the radius in u is too short)
    fields --state=F [--D=..] [--var=u|v] [--mutate=product]
                                             the field equations by differences, center to light cone.  A state in
                                             powers of v is turned into powers of u at finite D unless --var=v; at
                                             low D the light cone is past the radius in u, so use --var=v there.  At D 9.4
                                             that fails too, where the series of E does not reach the cone: use
                                             series_low_fields.py
    count --state=F                          extrema of the scalar field at the center, harmonics, radius
    table --what=W --states F ... --csv=C [--newton=DIR] [--D=..]  one CSV row per state; exit 1 when a row of
                                             fields fails (--mutate=product makes one)

The CSVs in data/ were written by these commands, run from this directory in zsh.  N is the folder lad/ and K the
folder nk/ of I1326-1326serchk in the raw-data repository:

    python3 series_state_check.py table --what=residual --csv=data/series_state_residual.csv \
        --states $N/n1_M17.txt $N/n{6..11}_M{17,21,25,29,33}.txt
    python3 series_state_check.py table --what=fields --csv=data/series_state_fields.csv --states $N/n{6..11}_M33.txt
    python3 series_state_check.py table --what=newton --csv=data/series_state_newton.csv --newton=$K \
        --states $N/n6_M{25,33}.txt $K/n6_M41.json ...        (the same three for 7 to 11)
    python3 series_state_check.py table --what=count --csv=data/series_state_count.csv \
        --states $N/n{1..11}_M17.txt $N/n{6..11}_M33.txt $N/n{6..11}_M33_J30.txt
    python3 series_state_check.py table --what=fields --D 1000 --csv=data/series_state_fields_D1000.csv \
        --states $K/n6_D1000.json $K/n6_D1000_M25.json $K/n{7..11}_D1000.json

K/n*_M41.json are copies of K/n*_M33_to41.json, and the log of the step from state S to M is K/S_toM.log, written by
newton --var=v --steps=1.  The states at D = 1000 were written by newton --var=v --D 1000 --M 17 with the J of
N/n*_M33.txt, from that file for solutions 6 to 8 and through D = 4000 and 2000 for 9 to 11.

Needs python-flint and mpmath; no numpy and no long double.
"""
import argparse
import cmath
import csv
import json
import os
import glob
import math
import operator
import sys
import time

import flint
from flint import acb, acb_poly, arb

BITS = 300


def A(x):
    return arb(x)


class Series:
    """A field as one Laurent polynomial in exp(i theta) per power of u: p[j] holds mu = -K..K."""

    def __init__(self, K, powers):
        self.K = K
        self.p = [acb_poly() for _ in range(powers)]

    def coef(self, j, mu):
        k = mu + self.K
        cs = self.p[j]
        return cs[k] if 0 <= k < cs.length() else acb(0)

    def coeffs(self, j):
        cs = self.p[j].coeffs()
        return cs + [acb(0)] * (2 * self.K + 1 - len(cs))


def cut(poly, K_in, K_out):
    """The harmonics |mu| <= K_out of a polynomial centred at K_in, centred at K_out."""
    cs = poly.coeffs()
    lo, hi = K_in - K_out, K_in + K_out + 1
    if lo >= 0:
        return acb_poly(cs[lo:hi])
    return acb_poly([acb(0)] * (-lo) + cs[:max(hi, 0)])


def conv(f, g, j, K_out, lo=0, hi=None):
    """(f g) at power j, the powers of f from lo to hi."""
    hi = j if hi is None else min(hi, j)
    s = acb_poly()
    for i in range(max(lo, j - (len(g.p) - 1)), min(hi, len(f.p) - 1) + 1):
        if f.p[i].length() and g.p[j - i].length():
            s += f.p[i] * g.p[j - i]
    return cut(s, f.K + g.K, K_out)


def diag(poly, K, fun):
    """Multiply harmonic mu by fun(mu)."""
    return acb_poly([c * fun(k - K) for k, c in enumerate(poly.coeffs())])


class State:
    def __init__(self, omega, M, J, Y, var_a=None, Z=None):
        """Y: {(j, mu > 0): acb}.  var_a None: powers of u.  Else powers of v = u/(u + var_a).  Z: the second
        field where the state carries it; else it follows from the second equation."""
        self.omega, self.M, self.J, self.Y, self.a, self.Z = omega, M, J, dict(Y), var_a, Z

    @classmethod
    def load(cls, path):
        """Three formats: this script's JSON; a certified center of nk_point.py (JSON with rho, coefficients
        weighted by rho^j in two parts); the text of ladder/ ("M J a", omega, then for each power the
        re and im of the odd harmonics of Y and of Z, the field being 2 Re sum)."""
        with open(path) as f:
            text = f.read()
        if not text.lstrip().startswith("{"):
            return cls.load_text(text)
        d = json.loads(text)
        if "rho" in d:
            num, den = (d["rho"].split("/") + ["1"])[:2]
            rho = arb(num) / arb(den)
            Y = {(r[0], r[1]): acb(arb(r[2]) + arb(r[4]), arb(r[3]) + arb(r[5])) / rho ** r[0]
                 for r in d["Y"] if r[1] > 0}
            return cls(arb(d["omega"]), max(k[1] for k in Y), max(k[0] for k in Y), Y)
        Y = {(j, mu): acb(arb(re), arb(im)) for j, mu, re, im in d["Y"]}
        a = None if d.get("a") is None else arb(d["a"])
        return cls(arb(d["omega"]), d["M"], d["J"], Y, a)

    @classmethod
    def load_text(cls, text):
        t = text.split()
        M, J, a, omega = int(t[0]), int(t[1]), arb(float(t[2])), arb(t[3])  # the solver reads a as a double
        K = (M + 1) // 2
        if len(t) != 4 + (J + 1) * 4 * K:
            raise ValueError("state of the wrong length")
        x = iter(t[4:])
        Y, Z = {}, {}
        for j in range(J + 1):
            for field in (Y, Z):
                for k in range(K):
                    re = arb(next(x)).mid()
                    field[(j, 2 * k + 1)] = acb(re, arb(next(x)).mid())
        return cls(omega.mid(), M, J, Y, a.mid(), Z)

    def in_u(self, J):
        """The same Y in powers of u, v^k = sum_i (-1)^i binom(k+i-1, i) (u/a)^(k+i); exact through J <= self.J."""
        Y = {}
        for mu in range(1, self.M + 1, 2):
            col = [self.Y.get((k, mu), acb(0)) for k in range(self.J + 1)]
            Y[(0, mu)] = col[0]
            scale = arb(1)
            for m in range(1, J + 1):
                scale /= self.a
                s = acb(0)
                for k in range(1, min(m, self.J) + 1):
                    s += col[k] * ((-1) ** (m - k) * math.comb(m - 1, m - k))
                s *= scale
                Y[(m, mu)] = acb(s.real.mid(), s.imag.mid())
        return State(self.omega, self.M, J, Y)

    def rotated(self):
        """theta moved by a quarter period: harmonic mu times (-i)^mu."""
        turn = lambda d: {(j, mu): v * acb(0, -1) ** (mu % 4) for (j, mu), v in d.items()}
        return State(self.omega, self.M, self.J, turn(self.Y), self.a, None if self.Z is None else turn(self.Z))

    def save(self, path, digits=60):
        rows = [[j, mu, v.real.str(digits, radius=False), v.imag.str(digits, radius=False)]
                for (j, mu), v in sorted(self.Y.items())]
        with open(path, "w") as f:
            json.dump({"omega": self.omega.str(digits, radius=False), "M": self.M, "J": self.J,
                       "a": None if self.a is None else self.a.str(digits, radius=False), "Y": rows}, f)

    def series(self, powers, of=None):
        of = self.Y if of is None else of
        s = Series(self.M, powers)
        for j in range(min(powers, self.J + 1)):
            row = [acb(0)] * (2 * self.M + 1)
            for mu in range(1, self.M + 1, 2):
                v = of.get((j, mu), acb(0))
                row[self.M + mu] = v
                row[self.M - mu] = v.conjugate()
            s.p[j] = acb_poly(row)
        return s


def fields(st, Jx, Lc=None, Mz=None, Jz=None, e=None, mutate=None):
    """Y, c, W = cY, Z, E up to power Jx.  c and E keep harmonics |mu| <= Lc.  Z solves the second
    equation for |mu| <= Mz at powers j <= Jz and is 0 beyond."""
    M, w = st.M, st.omega
    Lc = 4 * M if Lc is None else Lc
    if st.Z is not None:
        Mz, Jz = M, st.J
    Mz = Lc + M if Mz is None else Mz
    Jz = Jx - 1 if Jz is None else Jz
    al = 0 if st.a is None else 1
    a = arb(1) if st.a is None else st.a
    e = arb(0) if e is None else e
    e1 = e / (1 - e)
    Y = st.series(Jx + 1)
    c, W, Z = Series(Lc, Jx + 1), Series(Lc + M, Jx + 1), Series(Mz, Jx + 1)
    E, P, Y2 = Series(Lc, Jx + 1), Series(Lc, Jx + 1), Series(2 * M, Jx + 1)
    # finite n in v: R = u Z^2 and Q = u E (P - E)
    R, Q, G = Series(Lc, Jx + 1), Series(Lc, Jx + 1), Series(Lc, Jx + 1)
    if st.Z is not None:
        given = st.series(Jx + 1, st.Z)
        Z.p[:min(Jx, st.J + 1)] = given.p[:min(Jx, st.J + 1)]
    one = [acb(0)] * (2 * Lc + 1)
    one[Lc] = acb(1)
    c.p[0] = acb_poly(one)
    two = 2 if mutate == "product" else 1
    for j in range(Jx + 1):
        W.p[j] = conv(c, Y, j, W.K)
        if j >= 1 and j - 1 <= Jz and st.Z is None:
            i = j - 1
            rhs = W.p[j] * (j)
            if al:
                if i >= 1:
                    rhs -= W.p[i] * (2 * i)
                if i >= 2:
                    rhs += W.p[i - 1] * (i - 1)
            rhs = rhs * (2 / a)
            if al and i >= 2:
                zprev = acb_poly([acb(0)] * (Lc + M - Mz) + Z.p[i - 1].coeffs()) if Mz < Lc + M else Z.p[i - 1]
                rhs += zprev * (2 * (i - 1))
            rhs = cut(rhs, Lc + M, Mz)
            Z.p[i] = diag(rhs, Mz, lambda mu: 1 / acb(2 * i + 2, mu * w))
        Y2.p[j] = conv(Y, Y, j, 2 * M)
        if al and e == 0:
            E.p[j] = cut(Y2.p[j] * (A(1) / 2), 2 * M, Lc)
        elif al:
            # u = a v / (1 - v) and u d/du = v (1 - v) d/dv
            P.p[j] = cut(Y2.p[j] * (A(1) / 2), 2 * M, Lc)
            if j >= 1:
                R.p[j] = R.p[j - 1] + conv(Z, Z, j - 1, Lc) * a
                P.p[j] += R.p[j] * (e / 2)
                G.p[j - 1] = P.p[j - 1] - E.p[j - 1]
                Q.p[j] = Q.p[j - 1] + conv(E, G, j - 1, Lc) * a
            rhs = P.p[j] + Q.p[j] * e1
            if j >= 2:
                rhs += E.p[j - 1] * (2 * e1 * (j - 1))
            E.p[j] = rhs * (1 / (1 + e1 * (2 * j + 2)))
        else:
            Pj = cut(Y2.p[j] * (A(1) / 2), 2 * M, Lc)
            if e != 0 and j >= 1:
                Pj += conv(Z, Z, j - 1, Lc) * (e / 2)
            P.p[j] = Pj
            rhs = Pj
            if e != 0 and j >= 1:
                diff = Series(Lc, j)
                for k in range(j):
                    diff.p[k] = P.p[k] - E.p[k]
                rhs = rhs + conv(E, diff, j - 1, Lc) * e1
            E.p[j] = rhs * (1 / (1 + e1 * (2 * j + 2)))
        if j < Jx:
            if al:
                # (j+1) c_{j+1} = 2j c_j - (j-1) c_{j-1} + (a/2) (c E)_j, and E = Y^2/2 at n = infinity
                rhs = (conv(c, Y2, j, Lc) * (a / 4) if e == 0 else conv(c, E, j, Lc) * (a / 2)) * two
                if j >= 1:
                    rhs += c.p[j] * (2 * j)
                if j >= 2:
                    rhs -= c.p[j - 1] * (j - 1)
                c.p[j + 1] = rhs * (A(1) / (j + 1))
            else:
                c.p[j + 1] = conv(c, E, j, Lc) * two * (A(1) / (2 * (j + 1)))
    return {"Y": Y, "c": c, "W": W, "Z": Z, "E": E, "Lc": Lc, "Mz": Mz, "Jz": Jz, "Jx": Jx}


def residuals(st, f, e=None):
    """r1[j][mu] and r2[j][mu] of the two equations, every product in full."""
    w, al = st.omega, 0 if st.a is None else 1
    a = arb(1) if st.a is None else st.a
    e = arb(0) if e is None else e
    Y, c, W, Z, Jx = f["Y"], f["c"], f["W"], f["Z"], f["Jx"]
    K = f["Lc"] + max(f["Mz"], st.M)
    r1, r2 = [], []
    cz = [conv(c, Z, j, K) for j in range(Jx + 1)]

    def pad(poly, K_in):
        return cut(poly, K_in, K) if K_in >= K else acb_poly([acb(0)] * (K - K_in) + poly.coeffs())

    for j in range(Jx):
        lhs = diag(pad(Y.p[j], Y.K), K, lambda mu: acb(2 * j + 1, mu * w))
        if al and j >= 2:
            lhs -= pad(Y.p[j - 1], Y.K) * (2 * (j - 1))
        rhs = cz[j] * (1 + e)
        if e != 0:
            rhs += cz[j] * (2 * e * j)
        r1.append(lhs - rhs)
        lhs = diag(pad(Z.p[j], Z.K), K, lambda mu: acb(2 * j + 2, mu * w))
        if al and j >= 2:
            lhs -= pad(Z.p[j - 1], Z.K) * (2 * (j - 1))
        rhs = pad(W.p[j + 1], W.K) * (j + 1)
        if al and j >= 1:
            rhs -= pad(W.p[j], W.K) * (2 * j)
        if al and j >= 2:
            rhs += pad(W.p[j - 1], W.K) * (j - 1)
        r2.append(lhs * a - rhs * 2)
    return K, r1, r2


def norms(st, K, r, rho, Jkeep, Mkeep):
    """Sum of |r_{j,mu}| rho^j, split: kept (j <= Jkeep, |mu| <= Mkeep), harmonics above, powers above,
    and the last five powers by themselves (the size of what lies past the last power formed)."""
    out = {"kept": arb(0), "harm": arb(0), "power": arb(0), "last5": arb(0)}
    w = arb(1)
    for j, poly in enumerate(r):
        for k, v in enumerate(poly.coeffs()):
            mu = k - K
            x = v.mid().abs_upper() * w if hasattr(v, "mid") else v.abs_upper() * w
            if j > Jkeep:
                out["power"] += x
            elif abs(mu) > Mkeep:
                out["harm"] += x
            else:
                out["kept"] += x
            if j >= len(r) - 5:
                out["last5"] += x
        w *= rho
    return {k: float(v.mid()) for k, v in out.items()}


def value(series, u, theta, a=None):
    """The series at one point; u is mapped to v when a is given."""
    x = u if a is None else u / (u + a)
    z = acb(0, theta).exp()
    zk = z ** (-series.K)
    s, w = acb(0), acb(1)
    for p in series.p:
        if p.length():
            s += p(z) * w
        w *= x
    return (s * zk).real


def planted(var, mutate):
    """Y is a small closed-form field.  c and Z are formed from it by quadrature along u and along the
    characteristic of the second equation (mpmath), and the first equation's defect there is compared
    with the sum of the evaluator's residual coefficients at the same point."""
    import mpmath as mp
    mp.mp.dps = 30
    a = None if var == "u" else arb(1) / 10
    w = arb("3.7")
    data = {(0, 1): (0, 0.9), (0, 3): (0.2, -0.1), (1, 1): (-0.7, 0.4), (2, 3): (0.5, 0.3), (3, 1): (0.3, 0.2)}
    st = State(w, 3, 3, {k: acb(arb(str(v[0])), arb(str(v[1]))) for k, v in data.items()}, a)
    f = fields(st, 40, Lc=48)
    K, r1, r2 = residuals(st, f)
    u0, th0 = mp.mpf("0.012"), mp.mpf("0.7")
    am = None if a is None else mp.mpf("0.1")
    wm = mp.mpf("3.7")
    pdata = {k: mp.mpc(str(v[0]), str(v[1])) for k, v in data.items()}

    def Yf(u, th, du=0, dth=0):
        x = u if am is None else u / (u + am)
        s = 0
        for (j, mu), v in pdata.items():
            ph = v * mp.expj(mu * th) * (1j * mu) ** dth
            if du == 0:
                s += 2 * mp.re(ph) * x ** j
            elif j:
                dx = 1 if am is None else am / (u + am) ** 2
                s += 2 * mp.re(ph) * j * x ** (j - 1) * dx
        return s

    def cf(u, th):
        return mp.exp(mp.quad(lambda s: Yf(s, th) ** 2, [0, u]) / 4)

    def Wu(u, th):
        y = Yf(u, th)
        return cf(u, th) * (y ** 3 / 4 + Yf(u, th, du=1))

    Z = mp.quad(lambda tau: mp.exp(-tau) * Wu(u0 * mp.exp(-tau), th0 - wm * tau / 2),
                [0, 1, 2, 4, 8, 16, 32, 70], maxdegree=7)
    lhs = 2 * u0 * Yf(u0, th0, du=1) + Yf(u0, th0) + wm * Yf(u0, th0, dth=1)
    point = lhs - cf(u0, th0) * Z
    if mutate == "coef":
        r1[2] = r1[2] + acb_poly([acb(0)] * (K + 1) + [acb(arb("1e-9"))]) + acb_poly([acb(0)] * (K - 1) + [acb(arb("1e-9"))])
    s1 = Series(K, len(r1))
    s1.p = r1
    got = value(s1, arb(mp.nstr(u0, 30)), arb("0.7"), a)
    diff = abs(float(got.mid()) - float(point))
    diff = abs(float((got - arb(mp.nstr(point, 30))).mid()))
    size = float(abs(point))
    zs = value(f["Z"], arb("0.012"), arb("0.7"), a)
    zdiff = abs(float((zs - arb(mp.nstr(Z, 30))).mid()))
    k2 = norms(st, K, r2, arb("0.012") if a is None else arb("0.012") / (arb("0.012") + a), 39, K)
    ok = diff < 1e-20 and zdiff < 1e-20 and size > 1e-3
    print(f"planted var={var}: defect of equation 1 at the point {size:.6e}, evaluator minus quadrature {diff:.2e}, "
          f"Z {zdiff:.2e}, equation 2 (solved, to power 39) {k2['kept']:.2e}: {'PASS' if ok else 'FAIL'}")
    return ok


class Grid:
    """N points theta = pi n/N on half a period: odd fields change sign over it, even ones repeat."""

    def __init__(self, M, N):
        self.M, self.N, self.mus = M, N, list(range(1, M + 1, 2))
        th = [arb.pi() * n / N for n in range(N)]
        cs = [[(t * mu).cos().mid() for t in th] for mu in self.mus]
        sn = [[(t * mu).sin().mid() for t in th] for mu in self.mus]
        nh = len(self.mus)
        self.Fre = flint.arb_mat([[v / N for v in row] for row in cs])
        self.Fim = flint.arb_mat([[-v / N for v in row] for row in sn])
        self.Sre = flint.arb_mat([[2 * cs[k][n] for k in range(nh)] for n in range(N)])
        self.Sim = flint.arb_mat([[-2 * sn[k][n] for k in range(nh)] for n in range(N)])

    def proj(self, g):
        col = flint.arb_mat(self.N, 1, g)
        re, im = self.Fre * col, self.Fim * col
        return [acb(re[k, 0].mid(), im[k, 0].mid()) for k in range(len(self.mus))]

    def synth(self, co):
        nh = len(self.mus)
        g = self.Sre * flint.arb_mat(nh, 1, [v.real for v in co]) + self.Sim * flint.arb_mat(nh, 1, [v.imag for v in co])
        return [g[n, 0].mid() for n in range(self.N)]


def dot(a, b, j, lo=0, hi=None):
    """sum over i from lo to hi of a[i] b[j-i]."""
    hi = j if hi is None else hi
    if hi < lo:
        return arb(0)
    return sum(map(operator.mul, a[lo:hi + 1], b[j - hi:j - lo + 1][::-1]), arb(0))


def newton(st, e=None, N=None, rho=arb(1) / 64, limit=None, mutate=None):
    """One Newton step of the system cut at st.M and st.J (second equation exact, first one projected on the
    harmonics <= M at powers <= J, Y_{J+1} = 0), by elimination in the powers of u or of v: every change of the
    coefficients is an affine function of the change of Y(u=0) and of w, and Y_{J+1} = 0 with the gauge fixes
    these.  Returns the new state and what was measured."""
    al = st.a is not None
    a = st.a.mid() if al else arb(1)
    y01 = st.Y[(0, 1)]
    if y01.real.abs_upper() > y01.imag.abs_upper():
        st = st.rotated()  # the gauge is Re Y_{0,1} = 0
    M, J, w = st.M, st.J, st.omega.mid()
    e = arb(0) if e is None else e
    e1 = (e / (1 - e)).mid()
    finite = e != 0
    gr = Grid(M, N or 3 * M + 13)
    N, mus, nh = gr.N, gr.mus, len(gr.mus)
    y0 = [[st.Y.get((j, mu), acb(0)) for mu in mus] for j in range(J + 1)] + [[acb(0)] * nh]
    zero = arb(0)

    def table():
        return [[zero] * (J + 2) for _ in range(N)]

    Y, c, E, Z, P, PE, Y2 = table(), table(), table(), table(), table(), table(), table()
    for j in range(J + 2):
        g = gr.synth(y0[j])
        for n in range(N):
            Y[n][j] = g[n]
    for n in range(N):
        c[n][0] = arb(1)
    zco = [None] * (J + 1)
    wco = [y0[0]] + [None] * (J + 1)
    nil = [acb(0)] * nh

    def zpow(j):
        """Z at power j from W = cY at power j+1."""
        wco[j + 1] = gr.proj([dot(c[n], Y[n], j + 1).mid() for n in range(N)])
        col = [v * (j + 1) for v in wco[j + 1]]
        if al and j >= 1:
            col = [v - 2 * j * x + (j - 1) * z for v, x, z in zip(col, wco[j], wco[j - 1] if j >= 2 else nil)]
        col = [v * 2 / a for v in col]
        if al and j >= 2:
            col = [v + 2 * (j - 1) * z for v, z in zip(col, zco[j - 1])]
        zco[j] = [(v / acb(2 * j + 2, mu * w)).mid() for v, mu in zip(col, mus)]
        g = gr.synth(zco[j])
        for n in range(N):
            Z[n][j] = g[n]

    skew = arb("1.001") if mutate == "jacobian" else arb(1)  # a wrong linearization: the control

    def times_u():
        """A function giving (u F G) at power j of one product; in v it keeps the running sums
        (u = a v/(1 - v)), so it is to be called for j = 0, 1, 2, ... in turn."""
        acc = [zero] * N

        def at(F, G, n, j):
            if not j:
                return zero
            if not al:
                return dot(F[n], G[n], j - 1)
            acc[n] = (acc[n] + dot(F[n], G[n], j - 1)).mid()
            return (a * acc[n]).mid()

        return at

    uZZ, uEPE = times_u(), times_u()

    r1 = []
    for j in range(J + 1):
        if j:
            zpow(j - 1)
        for n in range(N):
            P[n][j] = (dot(Y[n], Y[n], j) / 2).mid()
            if finite:
                P[n][j] = (P[n][j] + e / 2 * uZZ(Z, Z, n, j)).mid()
            rhs = P[n][j]
            if finite:
                rhs = rhs + e1 * uEPE(E, PE, n, j)
                if al and j >= 2:
                    rhs = rhs + e1 * 2 * (j - 1) * E[n][j - 1]
            E[n][j] = (rhs / (1 + e1 * (2 * j + 2))).mid()
            PE[n][j] = (P[n][j] - E[n][j]).mid()
            t = dot(c[n], E[n], j) / 2
            if al:
                t = t * a
                if j:
                    t += 2 * j * c[n][j] - (j - 1) * c[n][j - 1]
            c[n][j + 1] = (t / (j + 1)).mid()
    zpow(J)
    czs = []
    for j in range(J + 1):
        cz = gr.proj([dot(c[n], Z[n], j).mid() for n in range(N)])
        czs.append(cz)
        back = y0[j - 1] if al and j >= 2 else nil
        czb = czs[j - 1] if al and j >= 2 else nil
        r1.append([(y0[j][k] * acb(2 * j + 1, mu * w) - 2 * (j - 1) * back[k]
                    - cz[k] * (1 + e * (2 * j + 1)) + czb[k] * (2 * (j - 1) * e)).mid()
                   for k, mu in enumerate(mus)])
    wt, res = arb(1), arb(0)
    for j in range(J + 1):
        res += sum((v.abs_upper() for v in r1[j]), arb(0)) * 2 * wt
        wt *= rho

    def march(p, forced):
        """p = (Re dY0, Im dY0, dw).  Returns the coefficients of dY at powers 0..J+1."""
        dw = p[2 * nh]
        dY, dc, dE, dZ, dP = table(), table(), table(), table(), table()
        dco = [[acb(p[k], p[nh + k]) for k in range(nh)]]
        dW, dzs, dczs, dPE = [dco[0]], [], [], table()
        uZdZ, udEPE, uEdPE = times_u(), times_u(), times_u()
        g = gr.synth(dco[0])
        for n in range(N):
            dY[n][0] = g[n]
        for j in range(J + 1):
            for n in range(N):
                dP[n][j] = dot(Y[n], dY[n], j).mid()
                if finite:
                    dP[n][j] = (dP[n][j] + e * uZdZ(Z, dZ, n, j)).mid()
                rhs = dP[n][j]
                if finite:
                    rhs = rhs + e1 * (udEPE(dE, PE, n, j) + uEdPE(E, dPE, n, j))
                    if al and j >= 2:
                        rhs = rhs + e1 * 2 * (j - 1) * dE[n][j - 1]
                dE[n][j] = (rhs / (1 + e1 * (2 * j + 2))).mid()
                dPE[n][j] = (dP[n][j] - dE[n][j]).mid()
                t = (dot(dc[n], E[n], j) + dot(c[n], dE[n], j) * skew) / 2
                if al:
                    t = t * a
                    if j:
                        t += 2 * j * dc[n][j] - (j - 1) * dc[n][j - 1]
                dc[n][j + 1] = (t / (j + 1)).mid()
            s = gr.proj([(dot(dc[n], Z[n], j, 1) + dot(c[n], dZ[n], j, 1)).mid() for n in range(N)])
            dz = []
            for k, mu in enumerate(mus):
                lhs = dco[j][k] * acb(2 * j + 1, mu * w) + y0[j][k] * acb(0, mu * dw)
                if al and j >= 2:
                    lhs -= 2 * (j - 1) * dco[j - 1][k]
                if forced:
                    lhs += r1[j][k]
                if al and j >= 2:
                    lhs += dczs[j - 1][k] * (2 * (j - 1) * e)
                dz.append((lhs / (1 + e * (2 * j + 1)) - s[k]).mid())
            dczs.append([(dz[k] + s[k]).mid() for k in range(nh)])
            g = gr.synth(dz)
            for n in range(N):
                dZ[n][j] = g[n]
            dzs.append(dz)
            col = [dz[k] * acb(2 * j + 2, mu * w) + zco[j][k] * acb(0, mu * dw) for k, mu in enumerate(mus)]
            if al and j >= 2:
                col = [v - 2 * (j - 1) * z for v, z in zip(col, dzs[j - 1])]
            col = [v * a / 2 for v in col]
            if al and j >= 1:
                col = [v + 2 * j * x - (j - 1) * z for v, x, z in zip(col, dW[j], dW[j - 1] if j >= 2 else nil)]
            dW.append([(v / (j + 1)).mid() for v in col])
            s = gr.proj([(dot(dc[n], Y[n], j + 1, 1) + dot(c[n], dY[n], j + 1, 1)).mid() for n in range(N)])
            dy = [(dW[j + 1][k] - s[k]).mid() for k in range(nh)]
            dco.append(dy)
            g = gr.synth(dy)
            for n in range(N):
                dY[n][j + 1] = g[n]
        return dco

    nu = 2 * nh + 1
    part = march([arb(0)] * nu, True)
    homs = [march([arb(1 if i == k else 0) for i in range(nu)], False) for k in range(nu)]
    rows, rhs = [], []
    for k in range(nh):
        for comp in ("real", "imag"):
            rows.append([getattr(h[J + 1][k], comp).mid() for h in homs])
            rhs.append(-getattr(part[J + 1][k], comp).mid())
    rows.append([arb(1 if i == 0 else 0) for i in range(nu)])
    rhs.append(-y0[0][0].real.mid())
    p = flint.arb_mat(rows).solve(flint.arb_mat(nu, 1, rhs), algorithm="approx")
    p = [p[i, 0].mid() for i in range(nu)]
    lam = arb(1)
    if limit:
        # for seeds far from a solution: keep w and Y(u=0) from moving by more than limit (relative)
        size = max(y.abs_upper().mid() for y in y0[0])
        move = max(max(abs(p[k]) for k in range(nu - 1)) / size, abs(p[nu - 1]) / abs(w))
        if move > limit:
            lam = (limit / move).mid()
    newY = {}
    step, wt = arb(0), arb(1)
    for j in range(J + 1):
        for k, mu in enumerate(mus):
            d = part[j][k]
            for i in range(nu):
                d += homs[i][j][k] * p[i]
            newY[(j, mu)] = acb((y0[j][k].real + lam * d.real).mid(), (y0[j][k].imag + lam * d.imag).mid())
            step += d.abs_upper().mid() * 2 * wt
        wt *= rho
    new = State((w + lam * p[2 * nh]).mid(), M, J, newY, a if al else None)
    top = max((y.abs_upper().mid() for y in y0[0]), default=arb(0))
    info = {"residual_before": float(res.mid()), "lambda": float(lam.mid()), "step_Y": float(step.mid()), "domega": float(p[2 * nh].mid()),
            "Delta_before": (2 * arb.pi() / w).mid().str(30, radius=False),
            "Delta_after": (2 * arb.pi() / new.omega).mid().str(30, radius=False),
            "dDelta": float((2 * arb.pi() / new.omega - 2 * arb.pi() / w).mid()), "abs_Y01_before": float(top.mid())}
    return new, info


def resize(st, M=None, J=None, in_u=True):
    M, J = M or st.M, J or st.J
    if st.a is not None and in_u:
        st = st.in_u(J)
    return State(st.omega, M, J, {(j, mu): v for (j, mu), v in st.Y.items() if j <= J and mu <= M}, st.a)


def seed(A0, omega, M, J):
    """Y(u=0) = 2 A sin(theta) and nothing else, A = |Y_{0,1}|."""
    return State(arb(omega), M, J, {(0, 1): acb(0, -arb(A0))})


def as_cut(st, mutate=None):
    """The equations with the cut that ladder/ makes (read from ladder_newton.cpp of 645e0ec79): c and E keep the even
    harmonics <= M + 1, every product is projected as soon as it is formed, and the second equation is
    taken as c (E Y + 2 Y_u).  Written here again with the polynomials of this script.  Zero up to rounding
    on a state of that solver; returns the largest |residual|/(1 + 2j) over j <= J."""
    M, J, w, a = st.M, st.J, st.omega, st.a
    if a is None or st.Z is None:
        raise ValueError("a state of the text format is needed")
    Y, Z = st.series(J + 2), st.series(J + 2, st.Z)
    c, E = Series(M + 1, J + 2), Series(M + 1, J + 2)
    one = [acb(0)] * (2 * M + 3)
    one[M + 1] = acb(1)
    c.p[0] = acb_poly(one)
    for j in range(J + 1):
        E.p[j] = cut(conv(Y, Y, j, 2 * M) * (A(1) / 2), 2 * M, M + 1)
        rhs = conv(c, E, j, M + 1) * (a / 2)
        if j >= 1:
            rhs += c.p[j] * (2 * j)
        if j >= 2:
            rhs -= c.p[j - 1] * (j - 1)
        c.p[j + 1] = rhs * (A(1) / (j + 1))
    B = Series(M, J + 1)
    worst = arb(0)
    for j in range(J + 1):
        d = Y.p[j + 1] * (j + 1) - Y.p[j] * (2 * j)
        if j:
            d += Y.p[j - 1] * (j - 1)
        B.p[j] = conv(E, Y, j, M) + d * (2 / a)
        r1 = diag(Y.p[j], M, lambda mu: acb(2 * j + 1, mu * w)) - conv(c, Z, j, M)
        r2 = diag(Z.p[j], M, lambda mu: acb(2 * j + 2, mu * w)) - conv(c, B, j, M)
        if j:
            r1 -= Y.p[j - 1] * (2 * (j - 1))
            r2 -= Z.p[j - 1] * (2 * (j - 1))
        for v in r1.coeffs() + r2.coeffs():
            worst = max(worst, v.abs_upper().mid() / (1 + 2 * j))
    return float(worst)


def sizes(st):
    """sum over mu of |Y_{j,mu}| for each power."""
    out = [0.0] * (st.J + 1)
    for (j, mu), v in st.Y.items():
        out[j] += 2 * float(v.abs_upper().mid())
    return out


def radius(st):
    """Root test on the coefficients of Y between 0.4 J and 0.8 J (an estimate of the radius in u)."""
    z = sizes(st)
    j1, j2 = int(0.4 * st.J), int(0.8 * st.J)
    k1, k2 = max(range(j1, j1 + 5), key=lambda j: z[j]), max(range(j2, j2 + 5), key=lambda j: z[j])
    return (z[k1] / z[k2]) ** (1 / (k2 - k1))


def residual_row(st, rho, extra=60, Lc=None):
    """The two equations on the state, every product in full, in the norm sum |r| rho^j over the norm of Y.
    kept: the powers <= J and harmonics <= M, which the solver's cut set to 0; harm and power: what it dropped."""
    Jx = st.J + extra
    f = fields(st, Jx, Lc=Lc, Mz=st.M, Jz=st.J)
    K, r1, r2 = residuals(st, f)
    n1 = norms(st, K, r1, rho, st.J, st.M)
    n2 = norms(st, K, r2, rho, st.J, st.M)
    size, w = 0.0, 1.0
    for z in sizes(st):
        size += z * w
        w *= float(rho.mid())
    out = {f"eq{i}_{k}": v / size for i, n in ((1, n1), (2, n2)) for k, v in n.items()}
    out["norm_Y"] = size
    return out


def eval_at(f, st, u, th):
    a = st.a
    return {k: value(f[k], u, th, a) for k in ("Y", "c", "Z", "E")}


def cone(f, st, e, steps=400, periods=20):
    """The periodic ray w x' = x - c(e x^2, theta), integrated backward in theta, where it attracts."""
    c = f["c"]
    w = float(st.omega.mid())
    coef = []
    for p in c.p:
        cs = p.coeffs()
        coef.append([complex(float(v.real.mid()), float(v.imag.mid())) for v in cs] +
                    [0j] * (2 * c.K + 1 - len(cs)))
    ee = float(e.mid())
    a = None if st.a is None else float(st.a.mid())

    def cf(x, th):
        u = ee * x * x
        z = cmath.exp(1j * th)
        s, uj = 0j, 1.0
        var = u if a is None else u / (u + a)
        zk = [z ** (k - c.K) for k in range(2 * c.K + 1)]
        for row in coef:
            s += uj * sum(a * b for a, b in zip(row, zk))
            uj *= var
            if uj < 1e-30:
                break
        return s.real

    h = -2 * math.pi / steps
    x, th, path = 1.0, 0.0, []
    for k in range(steps * periods):
        def fx(xx, t):
            return (xx - cf(xx, t)) / w
        k1 = fx(x, th)
        k2 = fx(x + h / 2 * k1, th + h / 2)
        k3 = fx(x + h / 2 * k2, th + h / 2)
        k4 = fx(x + h * k3, th + h)
        x += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        th += h
        if k >= steps * (periods - 1) - 1:
            path.append((th, x))
    return path


def check_inf(st, f, points, h):
    """The equations at D = infinity in (xi, theta) by central differences:
    xi L y = c sigma, xi L sigma = c xi y_xi + c (eta - 1) y, xi c_xi = c eta, eta = y^2/2,
    y = xi Y, sigma = xi^2 Z, L = xi d/dxi + w d/dtheta."""
    w = st.omega.mid()

    def q(xi, th):
        v = eval_at(f, st, xi * xi, th)
        return xi * v["Y"], xi * xi * v["Z"], v["c"]

    worst = {"eq_y": 0.0, "eq_sigma": 0.0, "eq_c": 0.0}
    for xi, th in points:
        y, s, c = q(xi, th)
        a, b = q(xi + h, th), q(xi - h, th)
        yx, sx, cx = [(a[i] - b[i]) / (2 * h) for i in range(3)]
        a, b = q(xi, th + h), q(xi, th - h)
        yt, st_, ct = [(a[i] - b[i]) / (2 * h) for i in range(3)]
        eta = y * y / 2
        for name, terms in (("eq_y", [xi * xi * yx, xi * w * yt, -c * s]),
                            ("eq_sigma", [xi * xi * sx, xi * w * st_, -c * xi * yx, -c * (eta - 1) * y]),
                            ("eq_c", [xi * cx, -c * eta])):
            total = sum(terms, arb(0))
            big = max(float(t.abs_upper().mid()) for t in terms)
            worst[name] = max(worst[name], float(total.abs_upper().mid()) / big)
    return worst


def check_metric(st, f, n, points, h):
    """The Einstein-scalar equations of ds^2 = -al^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2 with G = 2n T(phi), by
    central differences in t and r.  From the series: a^2 = 1 + e1 u E, al = c a, phi_r = sqrt(u) Z/(2n|t|),
    phi_t = c Y/(2 sqrt(n) |t|), u = r^2/(n t^2), theta = -w ln(-t)."""
    w = st.omega.mid()
    e = 1 / arb(n)
    e1 = 1 / arb(n - 1)
    sn = arb(n).sqrt()

    def q(t, r):
        u = e * r * r / (t * t)
        th = -w * (-t).log()
        v = eval_at(f, st, u.mid(), th.mid())
        b = 1 + e1 * u * v["E"]
        a = b.sqrt()
        al = v["c"] * a
        pt = v["c"] * v["Y"] / (2 * sn * (-t))
        pr = u.sqrt() * v["Z"] / (2 * n * (-t))
        return {"a": a, "al": al, "pt": pt, "pr": pr, "flux_t": a * pt / al, "flux_r": al * pr / a, "b": b,
                "c": v["c"]}

    worst = {k: 0.0 for k in ("hamiltonian", "slicing", "momentum", "wave", "dphi")}
    min_1m2m, min_c = 1.0, 10.0
    for t, r in points:
        ht, hr = h * (-t), h * r
        m = q(t, r)
        tp, tm, rp, rm = q(t + ht, r), q(t - ht, r), q(t, r + hr), q(t, r - hr)

        def dt(k):
            return (tp[k] - tm[k]) / (2 * ht)

        def dr(k):
            return (rp[k] - rm[k]) / (2 * hr)

        a, al, pt, pr = m["a"], m["al"], m["pt"], m["pr"]
        src = n * (pt * pt / (al * al) + pr * pr / (a * a))
        k = n / (2 * r * r)
        eqs = {"hamiltonian": [k * (n - 1) * (1 - 1 / (a * a)), k * 2 * r * dr("a") / a ** 3, -src],
               "slicing": [k * 2 * r * dr("al") / (al * a * a), -k * (n - 1) * (1 - 1 / (a * a)), -src],
               "momentum": [dt("a") / (r * a), -2 * pt * pr],
               "wave": [dt("flux_t"), -dr("flux_r"), -m["flux_r"] * n / r],
               "dphi": [dr("pt"), -dt("pr")]}
        for name, terms in eqs.items():
            total = sum(terms, arb(0))
            big = max(float(x.abs_upper().mid()) for x in terms)
            worst[name] = max(worst[name], float(total.abs_upper().mid()) / big)
        min_1m2m = min(min_1m2m, float((1 / m["b"]).mid()))
        min_c = min(min_c, float(m["c"].mid()))
    return worst, min_1m2m, min_c


def field_check(st, D, tol, extra=40, mutate=None, var="u"):
    """Fields from the series on points between the center and past the light cone, and the field
    equations there.  D None: D = infinity, the line xi in (0, sqrt(u_max)] with u_max a third of the radius."""
    if D is not None and st.a is not None and var == "u":
        st = st.in_u(min(st.J, 40))  # the cone is far inside the radius in u
    f = fields(st, st.J + extra, Lc=2 * st.M + 8, mutate=mutate,
               e=None if D is None else 1 / (arb(D) - 2))
    R = radius(st)
    h = arb("1e-30")
    if D is None:
        out = {"radius": R}
        worst = {"eq_y": 0.0, "eq_sigma": 0.0, "eq_c": 0.0}
        # R is in the state's variable; the points go to a quarter, a half and three quarters of it
        for part in (0.25, 0.5, 0.75):
            top = part * min(R, 1.0) if st.a is not None else part * R
            um = top if st.a is None else float(st.a.mid()) * top / (1 - top)
            pts = [(arb(math.sqrt(um) * s), arb(t)) for s in (0.05, 0.3, 0.6, 0.85, 1.0) for t in (0.1, 1.3, 2.9, 4.4)]
            here = check_inf(st, f, pts, h)
            out[f"u_{part}"] = um
            out.update({f"{k}_{part}": v for k, v in here.items()})
            if part == 0.25:
                worst = here
        out.update(worst)
    else:
        n = arb(D) - 2
        e = 1 / n
        path = cone(f, st, e)
        xs = [x for _, x in path]
        u_h = max(xs) ** 2 / float(n.mid())
        w = float(st.omega.mid())
        pts = []
        for idx in (0, len(path) // 7, 2 * len(path) // 7, len(path) // 2, 5 * len(path) // 7):
            th, x = path[idx]
            th %= 2 * math.pi
            t = -math.exp(-th / w)
            for s in (0.05, 0.3, 0.6, 0.85, 1.0, 1.05):
                pts.append((arb(t), arb(s * x * (-t))))
        worst, m1, mc = check_metric(st, f, n, pts, h)
        out = dict(worst, radius=R, x_cone_min=min(xs), x_cone_max=max(xs), u_cone_max=u_h,
                   min_1_minus_2m_over_r=m1, min_c=mc, cone_closes=abs(path[-1][1] - path[0][1]))
        if st.a is None:
            out["u_cone_over_radius"] = u_h / R
        else:  # R is the radius in v
            out["v_cone_over_radius"] = u_h / (u_h + float(st.a.mid())) / R
    bad = [k for k in out if (k.startswith("eq_") or k in ("hamiltonian", "slicing", "momentum", "wave", "dphi"))
           and not out[k] < tol]
    out["failed"] = bad
    return out


def count(st, points=20000):
    """Sign changes of Y(u=0, theta) over half a period: the extrema of the scalar field at the center, since
    d phi/d theta there is proportional to Y."""
    mus = [mu for mu in range(1, st.M + 1, 2)]
    co = [st.Y.get((0, mu), acb(0)) for mu in mus]
    co = [complex(float(v.real.mid()), float(v.imag.mid())) for v in co]

    def y(th):
        return sum(2 * (v * cmath.exp(1j * mu * th)).real for mu, v in zip(mus, co))

    off = 1e-3
    vals = [y(off + math.pi * k / points) for k in range(points + 1)]
    n = sum(1 for a, b in zip(vals, vals[1:]) if a * b < 0)
    return {"extrema_half_period": n, "abs_Y01": abs(co[0]), "h3": abs(co[1]) / abs(co[0]) if len(co) > 1 else None,
            "h5": abs(co[2]) / abs(co[0]) if len(co) > 2 else None, "max_Y": max(abs(v) for v in vals),
            "Delta": (2 * arb.pi() / st.omega).mid().str(20, radius=False), "radius_in_u": radius(st) if st.a is None else None}


def table(what, files, out, newton_dir, D=None, mutate=None):
    """One row for each state file n<solution>_M<harmonics>[_J30].txt, added to the CSV as soon as it is made."""
    new = not os.path.exists(out)
    failed = 0
    for path in files:
        name = os.path.splitext(os.path.basename(path))[0]
        t = time.time()
        flint.ctx.prec = BITS
        st = State.load(path)
        w = float(st.omega.mid())
        y01 = st.Y[(0, 1)]
        row = {"state": name, "solution": int(name[1:].split("_")[0]), "M": st.M, "J": st.J,
               "a": "" if st.a is None else repr(float(st.a.mid())), "omega": st.omega.mid().str(25, radius=False),
               "Delta": (2 * arb.pi() / st.omega).mid().str(25, radius=False),
               "A": repr(float((y01.real ** 2 + y01.imag ** 2).sqrt().mid()))}
        if what == "residual":
            r = residual_row(st, arb("0.25"), extra=20, Lc=3 * st.M)
            row.update({k: f"{r[k]:.3e}" for k in ("eq1_kept", "eq1_harm", "eq1_power", "eq2_kept", "eq2_harm", "eq2_power")})
            row["as_cut"] = f"{as_cut(st):.3e}"
        elif what == "count":
            r = count(st)
            row.update(extrema_half_period=r["extrema_half_period"], h3=f"{r['h3']:.6f}", h5=f"{r['h5']:.6f}",
                       radius_v=f"{radius(st):.4f}")
        elif what == "fields" and D is not None:
            r = field_check(st, D, 1e-2, mutate=mutate)
            failed += bool(r["failed"])
            row = {k: row[k] for k in ("state", "solution", "M", "J", "omega", "Delta")}
            row.update({k: v if k in ("state", "failed") else f"{v:.6e}" for k, v in r.items() if k != "failed"})
            row.update(D=D, failed=len(r["failed"]))
        elif what == "fields":
            r = field_check(st, None, 1e-2, mutate=mutate)
            failed += bool(r["failed"])
            row = {k: row[k] for k in ("state", "solution", "M", "J", "a")}
            row.update({k: f"{v:.3e}" for k, v in r.items() if k.endswith(("_0.25", "_0.5", "_0.75"))})
            row.update(radius_v=f"{r['radius']:.4f}", failed=len(r["failed"]))
        elif what == "newton":
            logs = sorted(glob.glob(os.path.join(newton_dir, name + "_to*.log")))
            for log in logs:
                with open(log) as f:
                    info = json.loads(f.readline())
                row.update(M_to=info["M"], Delta_state=info["Delta_before"][:22], Delta_step=info["Delta_after"][:22],
                           dDelta=f"{info['dDelta']:.3e}", step_Y=f"{info['step_Y']:.3e}", bits=info["bits"])
                for k in ("omega", "Delta", "a", "A"):
                    row.pop(k, None)
                write_row(out, row, new)
                new = False
            continue
        write_row(out, row, new)
        new = False
        print(name, what, f"{time.time() - t:.0f} s", flush=True)
    return failed


def write_row(out, row, header):
    with open(out, "a", newline="") as f:
        wr = csv.DictWriter(f, list(row), lineterminator="\n")
        if header:
            wr.writeheader()
        wr.writerow(row)


def main():
    flint.ctx.prec = BITS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["planted", "newton", "residual", "fields", "count", "table"])
    ap.add_argument("--var", default="u", choices=["u", "v"])
    ap.add_argument("--mutate")
    ap.add_argument("--state", help="state file")
    ap.add_argument("--seed", help="A,omega: start from Y(u=0) = A sin(theta)")
    ap.add_argument("--M", type=int)
    ap.add_argument("--J", type=int)
    ap.add_argument("--D", help="finite dimension (default: infinity)")
    ap.add_argument("--steps", type=int, default=1)
    ap.add_argument("--stop", type=float, default=0.0, help="stop once |change of Delta| is below this")
    ap.add_argument("--bits", type=int)
    ap.add_argument("--limit", type=float, help="largest relative move of w and Y(u=0) in one step")
    ap.add_argument("--out", help="write the new state here")
    ap.add_argument("--rho", help="weight of the powers in the norm (default: half the estimated radius)")
    ap.add_argument("--extra", type=int, default=60, help="powers formed past J")
    ap.add_argument("--Lc", type=int, help="harmonics kept in c and E (default 4 M)")
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--what", choices=["residual", "fields", "newton", "count"], help="table: which columns")
    ap.add_argument("--states", nargs="+", help="table: state files n<solution>_M<harmonics>.txt")
    ap.add_argument("--newton", help="table: folder of the logs of newton, <state>_to<M>.log")
    ap.add_argument("--csv", help="table: the CSV to add rows to")
    args = ap.parse_args()
    if args.cmd == "table":
        sys.exit(1 if table(args.what, args.states, args.csv, args.newton, args.D, args.mutate) else 0)
    if args.cmd == "count":
        print(json.dumps(count(State.load(args.state))))
    if args.cmd == "residual":
        st = State.load(args.state)
        if args.mutate == "coef":
            st.Y[(3, 3)] += acb(arb("1e-9"))
        if args.rho:
            rho = arb(args.rho)
        else:
            rho = arb("0.25") if st.a is not None else arb(radius(st) / 2)
        row = residual_row(st, rho, extra=args.extra, Lc=args.Lc)
        row.update(M=st.M, J=st.J, rho=float(rho.mid()), var="u" if st.a is None else "v",
                   Delta=(2 * arb.pi() / st.omega).mid().str(25, radius=False))
        if st.Z is not None:
            row["as_cut"] = as_cut(st)
        print(json.dumps(row))
        worst = row["as_cut"] if "as_cut" in row else max(row["eq1_kept"], row["eq2_kept"])
        sys.exit(0 if worst < args.tol else 1)
    if args.cmd == "fields":
        st = State.load(args.state)
        out = field_check(st, args.D, args.tol, extra=min(args.extra, 40), mutate=args.mutate, var=args.var)
        print(json.dumps(out))
        sys.exit(1 if out["failed"] else 0)
    if args.cmd == "planted":
        sys.exit(0 if planted(args.var, args.mutate) else 1)
    if args.cmd == "newton":
        flint.ctx.prec = args.bits or 900
        if args.seed:
            st = seed(*args.seed.split(","), args.M, args.J)
        else:
            st = resize(State.load(args.state), args.M, args.J, in_u=args.var == "u")
        e = None if args.D is None else 1 / (arb(args.D) - 2)
        steps = []
        for it in range(args.steps):
            t = time.time()
            st, info = newton(st, e=e, limit=args.limit, mutate=args.mutate)
            steps.append(info["step_Y"])
            info.update(step=it + 1, M=st.M, J=st.J, D=args.D or "inf", bits=flint.ctx.prec,
                        seconds=round(time.time() - t, 1))
            print(json.dumps(info), flush=True)
            if args.out:
                st.save(args.out, digits=80)
            if args.stop and abs(info["dDelta"]) < args.stop and info["lambda"] == 1 and it:
                break
        if len(steps) > 2:
            # Newton's ratio of steps squares from one step to the next; a wrong linearization repeats it
            small = steps[0] < 0.01 * info["abs_Y01_before"]
            quadratic = small and steps[2] / steps[1] < 10 * (steps[1] / steps[0]) ** 2
            print(json.dumps({"steps": steps, "first_step_small": small, "quadratic": quadratic}))
            sys.exit(0 if quadratic else 1)


if __name__ == "__main__":
    main()
