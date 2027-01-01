#!/usr/bin/env python3
"""The inner problem at the zigzag S = -S0 (#1326): does its series in 1/Y exist?  notes/SOURCE_INNER.md.

One segment of the center's curve, as a function of the rapidity f of its tangent, has p = kappa^2 with
    p_Y = p p_ff - p_f^2/2 - 2 p^2.
Away from its turning points p = u = sum_n Y^-(n+1) w_n(f, ln Y).  At a turning point p = F(Y, z), where
exp(-(Phi(Y) - f)) = sech z, and the two sides of the turn are u at Y - pi and at Y + pi.  Order by order,
F_n = sum_k R_nk(z) ln^k Y solves a linear equation in z.  This script solves it to n = 2 and reads the part of R
that no power of 1/Y in u can match: alpha e^(lambda z) + c.c., lambda = -1/2 + i sqrt(7)/2.

The free constants are Phi's (c_nk, even part) and the third derivative's at z = 0 (beta_nk, odd part), one real
number each for a complex alpha.  "obstruction" is the part of alpha that the real constant cannot remove.
u's terms at n = 1 hold any heat polynomial in (f, ln Y); a_j is the weight of the one that starts at f^j.

    python3 source_inner.py                           writes data/source_inner.csv, about 3 min
    python3 source_inner.py --check [--mutate=NAME]   exit 1 on a failed check, about 1 min
    python3 source_inner.py --plot                    writes data/source_inner.svg from the two tables

Any other word, an unknown NAME or --mutate without --check exits 2 and writes nothing.

Controls, each of which makes --check exit 1:
    flow      the curve flow in p with a wrong coefficient
    center    the center's exact solution with a wrong constant
    turn      the turning point moving 10% too fast
    phase     the ln Y in the turning point's position scaled by 1.01
    noshift   both sides of a turn at the same Y (no pi): the obstruction goes away
    odd       the first order's odd part scaled by 1.01 in the residual test
    nologs    the ln Y terms of R left out of the residual test
    exponent  the exact tail computed with a wrong hypergeometric parameter
    quad      the quadratic terms of the second order scaled by 1.01
    figure    one measured point moved: the stored figure no longer matches its tables
"""
import csv
import math
import os
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "source_inner.csv")
PARTS = os.path.join(HERE, "data", "ladder_law_parts_at_solutions.csv")
SOLVES = os.path.join(HERE, "data", "ladder_law_parts.csv")
FIGURE = os.path.join(HERE, "data", "source_inner.svg")
COLUMNS = ["case", "a1", "a2", "a3", "a4", "level", "parity", "tail_re", "tail_im", "per_re", "per_im",
           "obstruction", "predicted"]
MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
MUTATIONS = ("flow", "center", "turn", "phase", "noshift", "odd", "nologs", "exponent", "quad", "figure")

M = 44       # Taylor terms at z = 0
Z0 = 0.25    # where the series hands over to the integrator
Z1 = 36      # where order 1 is read
Z2 = 24      # where order 2 is read, and again at Z2 + 2
LAMBDA = complex(-0.5, math.sqrt(7) / 2)

# tanh and sech^2 as power series
TANH = np.zeros(M + 2)
TANH[1] = 1.0
for _j in range(1, M + 1):
    TANH[_j + 1] = -sum(TANH[i] * TANH[_j - i] for i in range(_j + 1)) / (_j + 1)
TANH = TANH[:M]


def smul(a, b):
    return np.convolve(a, b)[:M]


def sder(a):
    r = np.zeros(M)
    r[:-1] = a[1:] * np.arange(1, M)
    return r


def sshift(a, p):
    r = np.zeros(M)
    r[:M - p] = a[p:]
    return r


def sinv(a):
    r = np.zeros(M)
    r[0] = 1 / a[0]
    for j in range(1, M):
        r[j] = -np.dot(a[1:j + 1], r[j - 1::-1]) / a[0]
    return r


SECH2 = -smul(TANH, TANH)
SECH2[0] += 1
Z_OVER_TANH = sinv(sshift(TANH, 1))
Z_OVER_TANH2 = smul(Z_OVER_TANH, Z_OVER_TANH)


# ---------------------------------------------------------------- u away from the turning points

F, S, X, L, CHI = sp.symbols("f s x L chi")


def heat(j):
    """The polynomial solution of h_s = h_ff / 2 that starts at f^j."""
    return sum(sp.factorial(j) / (sp.factorial(j - 2 * m) * sp.factorial(m) * 2 ** m) * F ** (j - 2 * m) * S ** m
               for m in range(j // 2 + 1))


def interior(J, a):
    """w[n, k](f) of u = sum Y^-(n+1) w[n, k] ln^k Y, for n <= 2."""
    w1 = sp.expand(sum((a[j] * heat(j) for j in a), sp.Integer(0)))
    w = {(0, 0): sp.Rational(1, 2)}
    for k in range(J + 1):
        w[1, k] = w1.coeff(S, k)
    for k in range(2 * J, -1, -1):
        quad = 0
        for i in range(J + 1):
            if 0 <= k - i <= J:
                p, q = w[1, i], w[1, k - i]
                quad += p * sp.diff(q, F, 2) - sp.diff(p, F) * sp.diff(q, F) / 2 - 2 * p * q
        rhs = sp.expand(2 * (k + 1) * w.get((2, k + 1), 0) - 2 * quad)
        deg = int(sp.degree(rhs, F)) if rhs != 0 else 0
        co = sp.symbols(f"q0:{deg + 1}")
        trial = sum(co[i] * F ** i for i in range(deg + 1))
        sol = sp.solve(sp.Poly(sp.expand(sp.diff(trial, F, 2) + 2 * trial - rhs), F).coeffs(), co, dict=True)[0]
        w[2, k] = sp.expand(trial.subs(sol))
    return w


def farfields(J, a, c):
    """What F_nk must tend to on the two sides, as coefficients in chi = z - ln 2 + ..."""
    w = interior(J, a)
    shift = 0 if MUTATE == "noshift" else math.pi
    phase = X * sum((c.get((1, k), 0.0) * L ** k for k in range(J + 1)), sp.Integer(0))
    out = {}
    for sign in (1, -1):
        t = X * sign * shift
        inv_y = X * (1 + t + t ** 2)
        ln_y = L - t - t ** 2 / 2
        f = sign * (-(1.01 if MUTATE == "phase" else 1) * L / 2 + phase - CHI)
        total = 0
        for (n, k), term in w.items():
            if term != 0:
                total += inv_y ** (n + 1) * ln_y ** k * term.subs(F, f)
        total = sp.Poly(sp.expand(total), X)
        out[sign] = {}
        for n in (1, 2):
            co = sp.Poly(total.as_expr().coeff(X, n + 1), L, CHI)
            for k in range(n * J + 1):
                out[sign][n, k] = np.array([float(co.coeff_monomial(L ** k * CHI ** j)) for j in range(24)])
    return out


# ---------------------------------------------------------------- the turning point

def keys(J, order):
    return [(n, k, p) for n in range(1, order + 1) for k in range(n * J, -1, -1) for p in "eo"]


def source(J, n, k, p, val, c, mul):
    """The right side of M_n R_nk.  val[key] = (R, R_chi, R_chichi, R / tanh^2)."""
    tot = 0.0
    if (n, k + 1, p) in val:
        tot = tot + (k + 1) * val[n, k + 1, p][0]
    for m in range(1, n + 1):
        for j in range(m * J + 1):
            d = -m * c.get((m, j), 0.0) + (j + 1) * c.get((m, j + 1), 0.0)
            if d and (n - m, k - j, p) in val:
                tot = tot + d * val[n - m, k - j, p][1]
    for i in range(1, n):
        for a in range(k + 1):
            for first in "eo":
                second = first if p == "e" else "eo"[first == "e"]
                ki, kj = (i, a, first), (n - i, k - a, second)
                if ki in val and kj in val:
                    ri, di, _, ai = val[ki]
                    rj, dj, qj, _ = val[kj]
                    weight = 1.01 if MUTATE == "quad" else 1.0
                    tot = tot - weight * (mul(ai, qj) - mul(di, dj) / 2 - 2 * mul(ri, rj))
    return 2 * tot


def series(J, order, c, beta):
    """R_nk as Taylor series at z = 0: R(0) = 0, and beta is the free z^3 term of the odd part."""
    val = {(0, 0, "e"): (smul(TANH, TANH) / 2, SECH2.copy(), None, None)}
    q1 = -3 * SECH2
    q1[0] += 1
    for key in keys(J, order):
        n, k, p = key
        src = np.zeros(M) + source(J, n, k, p, val, c, smul)
        t_src = smul(TANH, src)
        r = np.zeros(M + 2)
        for j in range(M - 1):
            if j == 2:
                r[3] = beta.get((n, k), 0.0) if p == "o" else 0.0
                continue
            acc = t_src[j] - 2 * (n - 1) * np.dot(TANH[:j + 1], r[j::-1][:j + 1])
            for i in range(2, j + 1):
                m = j - i + 2
                acc -= TANH[i] * r[m] * m * (m - 1)
            for i in range(1, j + 1):
                m = j - i + 1
                acc -= q1[i] * r[m] * m
            r[j + 1] = acc / ((j + 1) * (j - 2))
        rr = r[:M].copy()
        d = smul(sshift(sder(rr), 1), Z_OVER_TANH)
        val[key] = (rr, d, sder(sder(rr)) - smul(SECH2, d), smul(sshift(rr, 2), Z_OVER_TANH2))
    return val


def integrate(J, order, c, beta, zs):
    """{z: {key: (R, R_z)}} for the equation R'' + (1 - 3 sech^2)/tanh R' + 2(n-1) R = source."""
    val = series(J, order, c, beta)
    ks = keys(J, order)
    pw = Z0 ** np.arange(M)
    y0 = []
    for key in ks:
        y0 += [val[key][0] @ pw, sder(val[key][0]) @ pw]

    def rhs(z, y):
        t = math.tanh(z)
        s2 = 1 / math.cosh(z) ** 2
        v = {(0, 0, "e"): (t * t / 2, s2, None, None)}
        out = np.empty_like(y)
        for i, key in enumerate(ks):
            n, k, p = key
            r, rz = y[2 * i], y[2 * i + 1]
            rzz = source(J, n, k, p, v, c, lambda a, b: a * b) - (1 - 3 * s2) / t * rz - 2 * (n - 1) * r
            out[2 * i], out[2 * i + 1] = rz, rzz
            d = rz / t
            v[key] = (r, d, rzz - s2 * d, r / (t * t))
        return out

    sol = solve_ivp(rhs, (Z0, max(zs)), y0, method="DOP853", rtol=1e-13, atol=1e-13, t_eval=sorted(zs))
    assert sol.success, sol.message
    return {z: {key: (sol.y[2 * i, j], sol.y[2 * i + 1, j]) for i, key in enumerate(ks)}
            for j, z in enumerate(sorted(zs))}


def mismatch(y, far, z, key):
    """R - far field and its z derivative."""
    n, k, p = key
    poly = (far[1][n, k] + (1 if p == "e" else -1) * far[-1][n, k]) / 2
    x = math.log(math.cosh(z))
    q = sum(poly[j] * x ** j for j in range(len(poly)))
    dq = sum(j * poly[j] * x ** (j - 1) for j in range(1, len(poly))) * math.tanh(z)
    return y[z][key][0] - q, y[z][key][1] - dq


def tail(y, far, z, k, p):
    """alpha of the order 2 mismatch alpha e^(lambda z) + c.c."""
    d, dz = mismatch(y, far, z, (2, k, p))
    return (dz - LAMBDA.conjugate() * d) / (LAMBDA - LAMBDA.conjugate()) * np.exp(-LAMBDA * z)


def order1(J, a):
    """c_1k and beta_1k from the constant mismatch of each level, top level first."""
    c, beta = {}, {}
    far = farfields(J, a, {})
    for k in range(J, -1, -1):
        y = integrate(J, 1, c, beta, [Z1])
        c[1, k] = -mismatch(y, far, Z1, (1, k, "e"))[0]
        y1 = integrate(J, 1, c, {**beta, (1, k): 1.0}, [Z1])
        m0 = mismatch(y, far, Z1, (1, k, "o"))[0]
        m1 = mismatch(y1, far, Z1, (1, k, "o"))[0]
        beta[1, k] = -m0 / (m1 - m0)
    y = integrate(J, 1, c, beta, [Z1])
    for k in range(J + 1):
        for p in "eo":
            # the integrator's tolerance is relative, so the roundoff grows with the far field
            size = 1 + sum(abs(v) * math.log(math.cosh(Z1)) ** j for j, v in enumerate(far[1][1, k]))
            left = abs(mismatch(y, far, Z1, (1, k, p))[0])
            assert left < 1e-10 * size, f"order 1 does not close at {k}{p}: {left} against size {size}"
    return c, beta


def order2(a):
    """Levels of order 2 from the top, up to the first one that has an obstruction."""
    J = max(a, default=0)
    c, beta = order1(J, a)
    far = farfields(J, a, c)
    rows = []
    for k in range(2 * J, -1, -1):
        stop = False
        for p, free in (("e", c), ("o", beta)):
            al = []
            for v in (0.0, 1.0):
                free[2, k] = v
                y = integrate(J, 2, c, beta, [Z2, Z2 + 2])
                al.append(tail(y, far, Z2, k, p))
                again = tail(y, far, Z2 + 2, k, p)
                assert abs(al[-1] - again) < 1e-2 * (1 + abs(again)), f"tail not settled: {k}{p} {al[-1]} {again}"
            a0, per = al[0], al[1] - al[0]
            free[2, k] = -(per.conjugate() * a0).real / abs(per) ** 2
            left = (per.conjugate() * a0).imag / abs(per)
            rows.append(dict(level=k, parity=p, tail_re=a0.real, tail_im=a0.imag, per_re=per.real,
                             per_im=per.imag, obstruction=left, constant=free[2, k]))
            stop = stop or abs(left) > 1e-3
        if stop:
            break
    return rows


# ---------------------------------------------------------------- the same numbers by another road

def exact_tail():
    """The coefficient of e^(lambda z) in the regular solution H (H(0) = 1) of M_2 H = 0."""
    with mp.workdps(50):
        rho = mp.mpf(1) / 4 - 1j * mp.sqrt(7) / 4
        if MUTATE == "exponent":
            rho += mp.mpf(1) / 100
        amp = (mp.gamma(-0.5) * mp.gamma(0.5 - 2 * rho)
               / (mp.gamma(-0.5 - rho) * mp.gamma(0.5 - rho)))
        return amp * mp.power(2, 2 * rho)


def quadrature_obstruction():
    """The obstruction with no logarithms, from the solvability integral: no ODE is integrated.
    M_2 is (P R')' / P + 2 R with P = cosh^3 / sinh^2, and the order 1 solution is known in closed form."""
    mp.mp.dps = 100          # tanh^2 z must stay below 1 out to z = 80
    rho = mp.mpf(1) / 4 - 1j * mp.sqrt(7) / 4
    a, b, cc = rho, rho - 1, mp.mpf(-1) / 2
    shift = mp.mpf(0) if MUTATE == "noshift" else mp.pi

    def h_and_slope(z):
        t, x = mp.tanh(z), mp.sech(z) ** 2
        f0 = mp.hyp2f1(a, b, cc, t * t)
        f1 = mp.hyp2f1(a + 1, b + 1, cc + 1, t * t)
        h = x ** rho * f0
        dh = -2 * rho * t * x ** rho * f0 + 2 * t * x ** (rho + 1) * a * b / cc * f1
        return h.real, dh.real

    def src(z):
        t, s = mp.tanh(z), mp.sech(z)
        amp = shift / mp.pi
        g = amp * (mp.atan(mp.sinh(z)) - s * t)
        g1 = amp * 2 * s * t
        g2 = amp * 2 * s * (s * s - t * t) / t
        return -2 * (g * g2 - g1 ** 2 / 2 - 2 * g * g)

    def weight(z):
        return mp.cosh(z) ** 3 / mp.sinh(z) ** 2

    end = mp.mpf(80)
    total = mp.quad(lambda z: weight(z) * h_and_slope(z)[0] * src(z), [0, 1, 3, 6, 10, 16, 24, 34, 46, 62, end],
                    maxdegree=5)
    far = shift ** 2 / 2
    total += far * weight(end) * h_and_slope(end)[1]
    h = exact_tail()
    return -total / (mp.sqrt(7) * abs(h))


def predicted(a, unit):
    """The level where the series first fails, and the obstruction there: unit (o + i pi J e)^2."""
    J = max(a, default=0)
    if J == 0:
        return 0, unit * math.pi ** 2 / 4, 0.0
    if J % 2:
        o = a[J] / 2 ** J
        return 2 * J, unit * o * o, 0.0
    e = a[J] / 2 ** J
    o = -a.get(J - 1, 0.0) / 2 ** (J - 1)
    return 2 * J - 2, unit * (o * o - (math.pi * J * e) ** 2), unit * 2 * math.pi * J * e * o


CASES = {
    "no logs": {},
    "a1": {1: 1.0},
    "a2": {2: 1.0},
    "a1 a2": {1: 1.0, 2: 1.0},
    "a1 = pi a2": {1: math.pi, 2: 1.0},
    "a3": {3: 1.0},
    "a4": {4: 1.0},
    "a3 = 2 pi a4": {3: 2 * math.pi, 4: 1.0},
}


def case_rows(name, unit):
    a = CASES[name]
    level, even, odd = predicted(a, unit)
    out = []
    for r in order2(a):
        want = 0.0 if r["level"] > level else {"e": even, "o": odd}[r["parity"]]
        row = {"case": name, **{f"a{j}": a.get(j, 0.0) for j in (1, 2, 3, 4)}, "predicted": want}
        row.update({k: r[k] for k in COLUMNS if k in r})
        out.append(row)
    return out


def unit_obstruction():
    return float(quadrature_obstruction()) / (math.pi ** 2 / 4)


def agrees(rows, name, unit):
    """Every computed level equals its prediction, and the last level is the predicted one and is obstructed."""
    level, even, odd = predicted(CASES[name], unit)
    close = all(abs(float(r["obstruction"]) - float(r["predicted"])) < 5e-4 for r in rows)
    return close and rows and min(int(r["level"]) for r in rows) == level and math.hypot(even, odd) > 1e-3


# ---------------------------------------------------------------- figure

def read_at(n):
    """The range of S/S0 behind a solution's ln_K_apart: the solves `ladder_law_tail.py parts` takes below it."""
    with open(SOLVES, newline="") as fh:
        below = [r for r in csv.DictReader(fh) if r["part"] == "tail" and int(r["solution"]) == n]
    below = sorted(below, key=lambda r: float(r["l"]))[-3:]
    return min(r["S_over_S0_from"] for r in below), max(r["to"] for r in below)


def picture():
    sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
    import data_graphs as G
    with open(OUT, newline="") as fh:
        row = next(r for r in csv.DictReader(fh) if r["case"] == "no logs" and r["parity"] == "e")
    a0 = complex(float(row["tail_re"]), float(row["tail_im"]))
    h = complex(float(row["per_re"]), float(row["per_im"]))
    near = a0 - (h.conjugate() * a0).real / abs(h) ** 2 * h
    with open(PARTS, newline="") as fh:
        measured = [(float(r["l"]), float(r["ln_K_apart"]), int(r["solution"])) for r in csv.DictReader(fh)
                    if r["ln_K_apart"]]
    if MUTATE == "figure":
        measured[0] = (measured[0][0], measured[0][1] + 0.05, measured[0][2])

    svg = G.Svg(760)
    blue, red = G.SERIES[0], G.SERIES[1]
    svg.text(16, 24, "The source at the zigzag: its own small problem has no series to read it from",
             size=14, fill=G.INK, weight="bold")
    top = G.caption(svg, 16, 50, "Top: the tail at order 1/Y^3 that the series leaves behind.",
                    "Blue line: every tail that the one free real constant c reaches. It misses zero, so no c removes it.")
    x, y, side = 200, top + 12, 360
    xm, ym = G.axes(svg, x, y, side, side, (-0.5, 2.5), (-1.0, 2.0), "real part of the tail", "imaginary part of the tail",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    ends = [a0 - 1.45 * h, a0 + 0.95 * h]
    svg.line(xm(ends[0].real), ym(ends[0].imag), xm(ends[1].real), ym(ends[1].imag), blue, 2.5)
    svg.line(xm(0), ym(0), xm(near.real), ym(near.imag), red, 2.5)
    G.marker(svg, "circle", xm(a0.real), ym(a0.imag), blue, f"c = 0: {a0.real:.5f} + {a0.imag:.5f}i")
    G.marker(svg, "diamond", xm(0), ym(0), red, "zero tail: what a series needs")
    svg.text(xm(0) - 10, ym(0) + 18, "no tail", size=11, fill=G.INK, anchor="end")
    svg.text(xm(a0.real) + 10, ym(a0.imag) - 4, "c = 0", size=11, fill=G.INK)
    svg.text(xm(0.12), ym(-0.28), "red: the closest it comes,", size=12, fill=red)
    svg.text(xm(0.12), ym(-0.45), f"{abs(near):.4f} from zero", size=12, fill=red)

    top2 = y + side + 66
    top2 = G.caption(svg, 16, top2, "Bottom: the measured size of the source, solutions 8 to 28 (dots).",
                     "No computed curve is drawn: this problem gives none. Dashed: where solutions 50 and 100 sit.")
    svg.text(16, top2 + 2, "Each was read at a finite S/S0, not taken to S/S0 = 0. Solution: range of S/S0.",
             size=12, fill=G.INK)
    ranges = (f"{n}: {lo} to {hi}" for lo, hi, n in ((*read_at(n), n) for _, _, n in measured))
    svg.text(16, top2 + 19, ",   ".join(ranges), size=11, fill=G.INK)
    y2, w, hh = top2 + 34, 640, 240
    xm, ym = G.axes(svg, 84, y2, w, hh, (5.0, 7.0), (3.0, 6.0), "l = ln(2 omega / artanh k)", "ln of the source's size",
                    xfmt=lambda v: f"{v:g}", yfmt=lambda v: f"{v:g}")
    for ell, n in ((6.405, 50), (6.818, 100)):
        svg.add(f'<line x1="{xm(ell):.1f}" y1="{y2}" x2="{xm(ell):.1f}" y2="{y2 + hh}" stroke="{G.INK_SOFT}" '
                'stroke-width="1" stroke-dasharray="4 4"/>')
        svg.text(xm(ell) + 4, y2 + 14, f"solution {n}", size=11)
    for ell, ln_k, n in measured:
        G.marker(svg, "circle", xm(ell), ym(ln_k), blue, f"solution {n}: l {ell:.4f}, ln size {ln_k:.4f}")
        svg.text(xm(ell), ym(ln_k) - 10, str(n), size=11, fill=G.INK, anchor="middle")
    bottom = G.footnote(svg, ["source_inner.py", "data/source_inner.csv", "data/ladder_law_parts_at_solutions.csv",
                              "data/ladder_law_parts.csv"],
                        "", [], y2 + hh + 50, "https://github.com/nmoinvaz/choptuik-large-d")
    return svg.finish(bottom)


# ---------------------------------------------------------------- checks

def check_symbols():
    """The flow, the center's solution and the leading turning point, by sympy."""
    f, y, b, z = sp.symbols("f y b z", positive=True)
    k = sp.Function("k")(f)
    # kappa_l = kappa kappa_f, and d/ds at fixed f is d/ds at fixed length less kappa_f f_s = kappa_f kappa_l
    dl = lambda g: k * sp.diff(g, f)
    k_s = dl(dl(k)) - k ** 3 - sp.diff(k, f) * dl(k)
    p = k ** 2
    half = sp.Rational(1, 3 if MUTATE == "flow" else 2)
    flow = sp.simplify(2 * k * k_s - (p * sp.diff(p, f, 2) - half * sp.diff(p, f) ** 2 - 2 * p ** 2))
    wrong = sp.Rational(11, 10) if MUTATE == "center" else 1
    c = wrong * b * sp.coth(2 * b * y) - b * sp.cosh(2 * f)
    center = sp.diff(c, y) - (c * sp.diff(c, f, 2) - sp.diff(c, f) ** 2 / 2 - 2 * c ** 2)
    center = max(abs(float(center.subs({y: a, f: q, b: 0.3}))) for a, q in ((0.7, 0.2), (2.0, 1.1), (5.0, 0.4)))
    # F = tanh^2 z / (2 Y), chi-derivative = z-derivative / tanh z, Phi' = -1 / (2 Y)
    top = sp.tanh(z) ** 2 / (2 * y)
    dchi = lambda g: sp.diff(g, z) / sp.tanh(z)
    speed = sp.Rational(11, 10) if MUTATE == "turn" else 1
    turn = sp.diff(top, y) - speed * dchi(top) / (2 * y) - (top * dchi(dchi(top)) - dchi(top) ** 2 / 2 - 2 * top ** 2)
    turn = max(abs(float(turn.subs({y: a, z: q}))) for a, q in ((0.7, 0.2), (2.0, 1.1), (5.0, 3.0)))
    return [("flow in p = kappa^2", flow == 0), ("center solution", center < 1e-10), ("leading turning point", turn < 1e-12)]


def check_residual():
    """The series F to order 2, with logarithms and arbitrary free constants, put back into the equation."""
    a = {1: 1.0, 2: 0.5}
    J = 2
    c, beta = order1(J, a)
    c[2, 0] = 0.7
    h = 2e-3
    points = (0.8, 1.7, 3.0)
    y = integrate(J, 2, c, beta, [q + i * h for q in points for i in range(-2, 3)])
    scale = []
    for q in points:
        res = []
        for eta in (1e5, 4e5):
            ln = math.log(eta)

            # each R_nk is differenced by itself: differencing the sum loses more than the residual
            def column(n, k, p, deriv):
                if deriv < 2:
                    return y[q][n, k, p][deriv]
                v = [y[q + i * h][n, k, p][1] for i in (-2, -1, 1, 2)]
                return (v[0] - 8 * v[1] + 8 * v[2] - v[3]) / (12 * h)

            def terms():
                for n, k, p in keys(J, 2):
                    if MUTATE == "nologs" and k:
                        continue
                    odd = 1.01 if MUTATE == "odd" and n == 1 and p == "o" else 1.0
                    yield n, k, [odd * column(n, k, p, d) for d in (0, 1, 2)]

            t, s2 = math.tanh(q), 1 / math.cosh(q) ** 2
            lead = (t * t / 2, t * s2, s2 * (s2 - 2 * t * t))
            f, fz, fzz = (lead[d] / eta + sum(r[d] * ln ** k / eta ** (n + 1) for n, k, r in terms())
                          for d in (0, 1, 2))
            f_chi = fz / t
            f_chichi = (fzz - s2 / t * fz) / t ** 2
            slope = lambda n, k: ((k * ln ** (k - 1) if k else 0.0) - n * ln ** k) / eta ** (n + 1)
            f_eta = -t * t / 2 / eta ** 2 + sum(
                r[0] * ((k * ln ** (k - 1) if k else 0.0) - (n + 1) * ln ** k) / eta ** (n + 2) for n, k, r in terms())
            phi = -0.5 / eta + sum(val * slope(n, k) for (n, k), val in c.items())
            r = f_eta + phi * f_chi - (f * f_chichi - f_chi ** 2 / 2 - 2 * f ** 2)
            res.append(abs(r) * eta ** 5 / ln ** 6)
        scale.append(res[1] / res[0])
    print("  residual eta^5 / ln^6 eta, value at 4e5 over value at 1e5:", " ".join(f"{s:.3g}" for s in scale))
    return [("series to order 2 in the equation", max(scale) < 1.5)]


def check():
    results = check_symbols()
    # read at z = 16: below it the cut at finite z shows, above it the roundoff, which grows like e^(z/2)
    per = integrate(0, 2, {(2, 0): 1.0}, {(1, 0): 2 / 3}, [16])
    base = integrate(0, 2, {}, {(1, 0): 2 / 3}, [16])
    far = farfields(0, {}, {})
    numeric = tail(per, far, 16, 0, "e") - tail(base, far, 16, 0, "e")
    exact = complex(exact_tail())
    miss = abs(numeric - exact) / abs(exact)
    print(f"  tail per unit constant: ODE {numeric:.12f}, hypergeometric {exact:.12f}, relative miss {miss:.1e}")
    results.append(("tail against the hypergeometric formula", miss < 1e-8))
    _, beta = order1(1, {1: 1.0})
    results.append(("order 1 constant of the ln Y term against -2/(3 pi)",
                    abs(beta[1, 1] + 2 / (3 * math.pi)) < 1e-9))
    _, beta = order1(0, {})
    results.append(("order 1 constant without logs", abs(beta[1, 0] - 2 / 3) < 1e-9))
    results += check_residual()
    unit = unit_obstruction()
    print(f"  obstruction without logs from the integral: {unit * math.pi ** 2 / 4:.10f}")
    # a planted case: with a2 = 1 the highest level solves with no tail, and its constant is (a2 / 4)^2
    try:
        top = order2(CASES["a2"])[0]
        print(f"  planted case: level {top['level']}{top['parity']}, miss {top['obstruction']:.1e},"
              f" constant {top['constant']:.7f}")
        ok = abs(top["obstruction"]) < 1e-4 and abs(top["constant"] - 1 / 16) < 1e-4
    except AssertionError as err:
        print("  planted case:", err)
        ok = False
    results.append(("planted case, the top level of a2", ok))
    for name in ("no logs", "a2", "a1 = pi a2"):
        try:
            ok = agrees(case_rows(name, unit), name, unit)
        except AssertionError as err:
            print(f"  {name}:", err)
            ok = False
        results.append((f"obstruction, {name}", ok))
    try:
        with open(OUT, newline="") as fh:
            stored = list(csv.DictReader(fh))
        ok = all(agrees([r for r in stored if r["case"] == name], name, unit) for name in CASES)
    except OSError:
        ok = False
    results.append(("stored table against the prediction", ok))
    try:
        with open(FIGURE) as fh:
            ok = fh.read() == picture()
    except OSError:
        ok = False
    results.append(("stored figure against its tables", ok))
    for name, ok in results:
        print(f"{'ok  ' if ok else 'FAIL'} {name}")
    return 0 if all(ok for _, ok in results) else 1


def main():
    args = sys.argv[1:]
    allowed = [[], ["--plot"], ["--check"]] + [sorted(["--check", f"--mutate={m}"]) for m in MUTATIONS]
    if sorted(args) not in allowed:
        print("usage: source_inner.py [--plot | --check [--mutate=NAME]], NAME one of", *MUTATIONS, file=sys.stderr)
        return 2
    if "--check" in sys.argv:
        return check()
    if "--plot" in sys.argv:
        with open(FIGURE, "w") as fh:
            fh.write(picture())
        print("wrote", os.path.relpath(FIGURE, HERE))
        return 0
    value = quadrature_obstruction()
    unit = float(value) / (math.pi ** 2 / 4)
    print(f"obstruction without logs, from the integral: {mp.nstr(value, 20)}")
    rows = []
    for name in CASES:
        got = case_rows(name, unit)
        rows += got
        for r in got:
            print(f"{name:14s} level {r['level']}{r['parity']} obstruction {r['obstruction']:12.6f}"
                  f"  predicted {r['predicted']:12.6f}", flush=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("wrote", os.path.relpath(OUT, HERE))
    return 0


if __name__ == "__main__":
    sys.exit(main())
