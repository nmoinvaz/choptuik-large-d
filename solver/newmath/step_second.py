#!/usr/bin/env python3
"""A second program for the passage factor of one exact reversal and the flux constant (#1326).

Note: notes/STEP_SECOND_PROGRAM.md. Table: step_second.csv, written by `python3 step_second.py write`.

    derive   field equations -> the linear equation through one exact reversal (sympy)
    passage  T(M) by Taylor integration of that equation at real and complex M (mpmath)
    write    recompute every number and write the table
    check    derive, passage, and recompute against the table

Each takes --mutate=NAME and then must exit 1: mass (m^2 = 2 in place of 2 - n/4), line (the reversal
line moved by 0.1).
"""
import argparse
import csv
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
TABLE = HERE / "step_second.csv"
DS = ("3.5", "4", "4.5", "5", "5.5")
DPS = 50
MOVE = mp.mpf("0.1")


def need(ok, text):
    print(("ok    " if ok else "FAIL  ") + text)
    if not ok:
        need.failed += 1


need.failed = 0

# ---------------------------------------------------------------- the linear equation


def ricci_check(sp, n):
    """Brute-force Ricci tensor of r^2 (h + dOmega_n^2), h = e^{2b}(dtheta^2 - dchi^2)/(n-1), r = e^u,
    against the two-dimensional form used below."""
    th, ch = sp.symbols("theta chi")
    angles = sp.symbols("a1:%d" % (n + 1))
    u = sp.Function("u")(th, ch)
    b = sp.Function("b")(th, ch)
    conf = sp.exp(2 * u)
    diag = [conf * sp.exp(2 * b) / (n - 1), -conf * sp.exp(2 * b) / (n - 1)]
    sphere = [sp.Integer(1)]
    for i in range(1, n):
        sphere.append(sphere[-1] * sp.sin(angles[i - 1]) ** 2)
    diag += [conf * g for g in sphere]
    x = [th, ch] + list(angles)
    dim = len(x)

    def gam(a, i, j):
        out = 0
        if i == a:
            out += sp.diff(diag[a], x[j])
        if j == a:
            out += sp.diff(diag[a], x[i])
        if i == j:
            out -= sp.diff(diag[i], x[a])
        return out / (2 * diag[a])

    G = [[[gam(a, i, j) for j in range(dim)] for i in range(dim)] for a in range(dim)]

    def ric(i, j):
        out = 0
        for a in range(dim):
            out += sp.diff(G[a][i][j], x[a]) - sp.diff(G[a][i][a], x[j])
            for c in range(dim):
                out += G[a][a][c] * G[c][i][j] - G[a][j][c] * G[c][i][a]
        return out

    ang, two = reduced_ricci(sp, n, th, ch, u, b)
    ok = True
    for i, j, want in ((0, 0, two[0]), (1, 1, two[1]), (0, 1, two[2]), (2, 2, ang)):
        ok = ok and sp.simplify(ric(i, j) - want) == 0
    need(ok, "Ricci tensor of the full metric equals the reduced form at n = %d" % n)


def reduced_ricci(sp, n, th, ch, u, b):
    """Angular component on the unit sphere and (theta theta, chi chi, theta chi)."""
    d = sp.diff
    box = d(u, th, 2) - d(u, ch, 2)
    grad = d(u, th) ** 2 - d(u, ch) ** 2
    conf = (n - 1) * sp.exp(-2 * b)
    trace = conf * (box + n * grad)
    ang = (n - 1) - trace
    gauss = -conf * (d(b, th, 2) - d(b, ch, 2))
    h = (sp.exp(2 * b) / (n - 1), -sp.exp(2 * b) / (n - 1), 0)
    bu = d(b, th) * d(u, th) - d(b, ch) * d(u, ch)
    hess = (d(u, th, 2) - 2 * d(b, th) * d(u, th) + bu,
            d(u, ch, 2) - 2 * d(b, ch) * d(u, ch) - bu,
            d(u, th, ch) - d(b, th) * d(u, ch) - d(b, ch) * d(u, th))
    du = (d(u, th) ** 2, d(u, ch) ** 2, d(u, th) * d(u, ch))
    two = tuple((gauss - trace) * h[i] - n * (hess[i] - du[i]) for i in range(3))
    return ang, two


def derive(mutate=None):
    import sympy as sp

    for n in (2, 3):
        ricci_check(sp, n)

    th, ch, eps, k, s, T = sp.symbols("theta chi epsilon k s T")
    n = s**2 - 1
    Q, P, B = (sp.Function(name)(ch) for name in "QPB")
    wave = sp.exp(k * th)
    lc = sp.log(sp.cosh(ch))
    u = (lc + s * th + eps * wave * Q) / n
    phi = -(th + s * lc + eps * wave * P) / (sp.sqrt(2) * n)
    b = eps * wave * B
    d = sp.diff
    ang, two = reduced_ricci(sp, n, th, ch, u, b)
    matter = (d(phi, th) ** 2, d(phi, ch) ** 2, d(phi, th) * d(phi, ch))
    eqs = [ang] + [two[i] - 2 * n * matter[i] for i in range(3)]
    eqs.append(d(phi, th, 2) - d(phi, ch, 2) + n * (d(u, th) * d(phi, th) - d(u, ch) * d(phi, ch)))
    y = (n - 1) * (sp.exp(2 * b) / ((n - 1) * (d(u, th) ** 2 - d(u, ch) ** 2)) - 1)

    q = sp.symbols("q0:6")
    p = sp.symbols("p0:5")
    bb = sp.symbols("b0:4")

    def rat(expr):
        """Jets to symbols, tanh to T."""
        for f, syms in ((Q, q), (P, p), (B, bb)):
            for m in range(len(syms) - 1, 0, -1):
                expr = expr.subs(d(f, ch, m), syms[m])
            expr = expr.subs(f, syms[0])
        expr = expr.subs(th, 0).doit()
        expr = expr.rewrite(sp.cosh).subs(sp.sinh(ch), T * sp.cosh(ch))
        expr = sp.powsimp(sp.expand_power_base(expr, force=True))
        # cosh^2 = 1/(1 - T^2)
        c = sp.Symbol("c", positive=True)
        expr = sp.together(expr.subs(sp.cosh(ch), c))
        num, den = sp.fraction(expr)
        num = sp.expand(num).subs(c, 1 / sp.sqrt(1 - T**2))
        den = sp.expand(den).subs(c, 1 / sp.sqrt(1 - T**2))
        return sp.cancel(sp.together(num / den))

    zero = [rat(e.subs(eps, 0).doit()) for e in eqs]
    need(all(z == 0 for z in zero), "the exact reversal solves the field equations, any n")
    lin = [rat(d(e, eps).subs(eps, 0).doit()) for e in eqs]
    y0 = rat(y.subs(eps, 0).doit())
    y1 = rat(d(y, eps).subs(eps, 0).doit())

    S = 1 - T**2

    def D(expr, rules):
        out = S * sp.diff(expr, T)
        for v, dv in rules.items():
            if expr.has(v):
                out += sp.diff(expr, v) * dv
        return out

    free = {q[0]: q[1], q[1]: q[2], q[2]: q[3], q[3]: q[4], p[0]: p[1], p[1]: p[2]}
    sol_b = sp.solve(lin[0], bb[0])[0]
    b_of = {bb[0]: sol_b}
    b_of[bb[1]] = D(sol_b, free)
    b_of[bb[2]] = D(b_of[bb[1]], free)
    lin = [sp.together(e.subs(b_of)) for e in lin]
    y1 = sp.together(y1.subs(b_of))
    # theta theta + chi chi and theta chi are third order in q; one combination is a constraint
    top = [lin[1] + lin[2], lin[3]]
    c3 = [sp.cancel(sp.diff(e, q[3])) for e in top]
    con = sp.cancel(c3[1] * top[0] - c3[0] * top[1])
    need(not con.has(q[3]), "one combination of the equations holds no third derivative")
    Q2 = sp.factor(sp.solve(sp.numer(con), q[2])[0])
    P2 = sp.factor(sp.solve(sp.numer(sp.together(lin[4])), p[2])[0])
    rules = {q[0]: q[1], q[1]: Q2, p[0]: p[1], p[1]: P2}
    Q3 = D(Q2, rules)
    Q4 = D(Q3, rules)
    rest = [sp.cancel(sp.together(e.subs(q[4], Q4).subs(q[3], Q3).subs(p[2], P2).subs(q[2], Q2))) for e in lin[1:]]
    need(all(r == 0 for r in rest), "the five linear equations close on the state (q, q', p, p')")

    # the part of delta y that no change of coordinates moves: Z = ln cosh chi is a function of r and phi
    dz = (s * p[0] - q[0]) / n
    y_inv = sp.together(y1 - sp.cancel(D(y0, {}) / T) * dz)
    y_inv = sp.together(y_inv.subs(p[2], P2).subs(q[2], Q2))

    waves = []
    for sgn in (1, -1):
        xt = sp.exp(k * (th + sgn * ch)) / 2
        xc = sgn * xt
        gq = sp.exp(-k * th) * (s * xt + sp.tanh(ch) * xc)
        gp = sp.exp(-k * th) * (xt + s * sp.tanh(ch) * xc)
        gb = sp.exp(-k * th) * sp.diff(xt, th)
        waves.append((gq, gp, gb))
    t_of = {sp.tanh(ch): T}

    def at(expr, f):
        gq, gp, gb = f
        vals = {}
        for syms, g in ((q, gq), (p, gp), (bb, gb)):
            g = g.subs(th, 0)
            for m, sym in enumerate(syms[:4]):
                vals[sym] = sp.diff(g, ch, m)
        out = expr.subs(vals).subs(t_of).subs(T, sp.tanh(ch))
        return sp.simplify(out.subs({ch: sp.Rational(7, 10), s: sp.sqrt(3), k: sp.Rational(3, 10)}).evalf(30))

    yfull = y1.subs(b_of)
    yfull = sp.together(yfull - sp.cancel(D(y0, {}) / T) * dz)
    need(all(abs(at(yfull, f)) < 1e-20 for f in waves), "a change of coordinates leaves it unmoved (two of them)")
    flat = sp.cancel(y_inv - (k**2 * q[0] - Q2))
    need(all(sp.cancel(flat.subs(T, e)) == 0 for e in (1, -1)), "on a rest it is delta y = box q")

    # Psi = r^(n/2) delta y (n + S)^2/(n^2 T), with r^(n/2) = cosh^(1/2) e^(s theta/2), S = 1/cosh^2
    grow = T / 2 - 4 * T * S / (n + S) - S / T
    Y = sp.together(y_inv)
    Y1 = sp.together(D(Y, rules))
    Y2 = sp.together(D(Y1, rules))
    F1 = Y1 + grow * Y
    F2 = Y2 + 2 * grow * Y1 + (D(grow, {}) + grow**2) * Y
    K = k + s / 2
    m2 = 2 if mutate == "mass" else 2 - n / 4
    TT = T
    if mutate == "line":
        t = sp.Rational(1, 10)  # tanh of the shift
        TT = (T - t) / (1 - t * T)
    V = 2 * (1 - TT**2) / TT**2 - sp.Rational(3, 4) * (1 - TT**2)
    res = sp.together(F2 - (K**2 + m2 + V) * Y)
    num = sp.numer(res)
    zero = all(sp.expand(sp.cancel(sp.diff(num, v))) == 0 for v in (q[0], q[1], p[0], p[1]))
    need(zero, "Psi'' = (K^2 + 2 - n/4 + 2/sinh^2 - 3/(4 cosh^2)) Psi, any n and K")

    c, x = sp.cosh(ch), sp.sinh(ch)
    V0 = 1 / (4 * c**2)
    V1 = 2 / x**2 - 3 / (4 * c**2)
    for name, seed, partner in (
        ("odd seed cosh^(1/2) sinh, the potential above", sp.sqrt(c) * x, V1),
        ("even seed of REST_WAVE.md", sp.sqrt(c) * (1 + x * sp.atan(x)), None),
    ):
        eq = -sp.diff(seed, ch, 2) + V0 * seed + sp.Rational(9, 4) * seed
        ok = abs(sp.N(eq.subs(ch, sp.Rational(7, 10)), 30)) < 1e-25
        need(ok, "Darboux of the test-field potential 1/(4 cosh^2) at -9/4: " + name)
        if partner is not None:
            made = V0 - 2 * sp.diff(sp.log(seed), ch, 2)
            need(abs(sp.N((made - partner).subs(ch, sp.Rational(7, 10)), 30)) < 1e-25, "and it gives that potential")
        slope = sp.diff(seed, ch) / seed
        ends = [sp.N(slope.subs(ch, v), 20) for v in (30, -30)]
        need(abs(ends[0] - 1.5) < 1e-10 and abs(ends[1] + 1.5) < 1e-10, "with log-slopes +-3/2 at the two ends")


# ---------------------------------------------------------------- the passage factor


def jost(M, x_abs):
    """Value and derivative of e^{M chi} sum a_k e^{2 k chi} at chi = -x_abs: the solution with one exponential."""
    x = mp.exp(-2 * x_abs)
    a = [mp.mpc(1)]
    val, der = mp.mpc(1), mp.mpc(M)
    tiny = mp.mpf(10) ** (-mp.mp.dps)
    xk = mp.mpf(1)
    k, small = 0, 0
    while small < 4:
        k += 1
        v = mp.fsum(j * (8 + 3 * (-1) ** j) * a[k - j] for j in range(1, k + 1))
        a.append(v / (4 * k * (M + k)))
        xk *= x
        term = a[k] * xk
        val += term
        der += (M + 2 * k) * term
        small = small + 1 if abs(term) * (abs(M) + 2 * k) < tiny * abs(val) else 0
    e = mp.exp(-M * x_abs)
    return e * val, e * der


def taylor_step(z, h, psi, dpsi, M2, shift):
    """One Taylor step of psi'' = (M^2 + 2/sinh^2 - 3/(4 cosh^2)) psi from z to z + h."""
    order = int(mp.mp.dps * 1.75) + 12
    w = z - shift
    sh, ch = mp.sinh(w), mp.cosh(w)
    fact = [mp.mpf(1)]
    for j in range(1, order):
        fact.append(fact[-1] / j)
    s = [(sh if j % 2 == 0 else ch) * fact[j] for j in range(order)]
    c = [(ch if j % 2 == 0 else sh) * fact[j] for j in range(order)]

    def square(f):
        return [mp.fsum(f[i] * f[j - i] for i in range(j + 1)) for j in range(order)]

    def inverse(f):
        g = [1 / f[0]]
        for j in range(1, order):
            g.append(-mp.fsum(f[i] * g[j - i] for i in range(1, j + 1)) / f[0])
        return g

    a, b = inverse(square(s)), inverse(square(c))
    W = [2 * a[j] - mp.mpf(3) / 4 * b[j] for j in range(order)]
    W[0] += M2
    co = [psi, dpsi]
    for m in range(order - 2):
        co.append(mp.fsum(W[j] * co[m - j] for j in range(m + 1)) / ((m + 2) * (m + 1)))
    val, der, hp = mp.mpc(0), mp.mpc(0), mp.mpf(1)
    for m in range(order - 1):
        val += co[m] * hp
        der += (m + 1) * co[m + 1] * hp
        hp *= h
    return val, der


def integrate(path, psi, dpsi, M, shift=0):
    M2 = M * M
    z = path[0]
    for goal in path[1:]:
        while abs(goal - z) > mp.mpf(10) ** (-mp.mp.dps + 5):
            w = z - shift
            near = min(abs(w), abs(w - mp.j * mp.pi / 2), abs(w + mp.j * mp.pi / 2))
            h = min(near / 4, 6 / (1 + abs(M)), abs(goal - z))
            step = h * (goal - z) / abs(goal - z)
            psi, dpsi = taylor_step(z, step, psi, dpsi, M2, shift)
            z += step
    return psi, dpsi


END = mp.mpf("1.5")


def passage_ode(M, side=1, dps=None, shift=0, height="0.8", end=END):
    """T(M) by integration along Im chi = side * height, past the line."""
    with mp.workdps(dps or DPS + int(1.4 * float(abs(M)) * float(end))):
        M = mp.mpc(M)
        H = side * mp.mpf(height) * mp.j
        psi, dpsi = jost(M, end)
        psi, dpsi = integrate([-end, -end / 2 + H, end / 2 + H, end], psi, dpsi, M, shift)
        # after the line psi = T e^{M chi}(...) + R g, g(chi) = jost(M)(-chi), and the two have Wronskian -2M
        g, dg = jost(M, end)
        dg = -dg
        T = (psi * dg - dpsi * g) / (-2 * M)
    return +T


def riccati_coefficients(order):
    """ln T(M) = sum I_k / (2M)^k from p' + 2 M p + p^2 = V, exact rationals in t = tanh chi."""
    from fractions import Fraction

    def add(a, b, f=1):
        for e, c in b.items():
            a[e] = a.get(e, 0) + f * c
        return a

    def mul(a, b):
        out = {}
        for e1, c1 in a.items():
            for e2, c2 in b.items():
                out[e1 + e2] = out.get(e1 + e2, 0) + c1 * c2
        return out

    sech2 = {0: 1, 2: -1}
    # p_k = (1 - t^2) r_k
    r = [None, {-2: Fraction(2), 0: Fraction(-3, 4)}]
    for k in range(1, order):
        p = mul(sech2, r[k])
        dr = {e - 1: e * c for e, c in p.items() if e}  # d p/dt, so that p' = (1 - t^2) dr
        new = add({}, dr, -1)
        for i in range(1, k):
            add(new, mul(sech2, mul(r[i], r[k - i])), -1)
        r.append({e: c for e, c in new.items() if c})
    out = [Fraction(0)]
    for k in range(1, order + 1):
        assert r[k].get(-1, 0) == 0, "a logarithm at the line"
        out.append(sum((c * Fraction(2 if (e + 1) % 2 else 0, e + 1) for e, c in r[k].items() if e != -1), Fraction(0)))
    return out


RICCATI = []


def passage_series(M):
    if not RICCATI:
        RICCATI.extend(riccati_coefficients(48))
    total, x = mp.mpc(0), 1 / (2 * mp.mpc(M))
    xk = mp.mpf(1)
    for k in range(1, len(RICCATI)):
        xk *= x
        term = xk * RICCATI[k].numerator / RICCATI[k].denominator
        total += term
        if k > 4 and abs(term) < mp.mpf(10) ** (-45) and RICCATI[k] and RICCATI[k - 1]:
            break
    return mp.exp(total)


LARGE = 40
CACHE = {}


def passage(M):
    """T(M): integration up to |M| = 40, the large-M series of the same equation above."""
    key = (mp.nstr(mp.re(M), 45), mp.nstr(mp.im(M), 45))
    if key not in CACHE:
        CACHE[key] = passage_ode(M) if abs(M) <= LARGE else passage_series(M)
    return CACHE[key]


# ---------------------------------------------------------------- the two products


def setup(D, mutate=None):
    D = mp.mpf(D)
    n = D - 2
    s = mp.sqrt(D - 1)
    m = mp.sqrt(2) if mutate == "mass" else mp.sqrt(2 - n / 4)
    return n, s, m, 2 * mp.acoth(s), mp.atanh(s / 3)


def core_rapidity(D, F=None, mutate=None):
    n, s, m, w0, th0 = setup(D, mutate)
    F = 3 / s if F is None else mp.mpf(F)
    roots = mp.polyroots([F * F - 1, n * F * F, 2 * n * F * F], maxsteps=200, extraprec=200)
    for g in roots:
        g = mp.mpc(g)
        cq = g / (mp.sqrt(n) * F)
        sq = mp.sqrt(n) / 2 + g / mp.sqrt(n)
        q = mp.log((cq + sq) / m)
        if mp.im(q) < 0:
            if mutate is None:
                assert abs(m * mp.cosh(q) - cq) < mp.mpf(10) ** (-30)
                assert abs(m * mp.sinh(q) - sq) < mp.mpf(10) ** (-30)
            return q, g
    raise ValueError("no root with Im q < 0")


def product(Ms, tol=mp.mpf(10) ** (-36)):
    """prod 1/T(M_i) over an increasing list, until the rest is below tol."""
    total, i = mp.mpc(1), 0
    while True:
        M = Ms(i)
        T = passage(M)
        total /= T
        if abs(T - 1) < tol:
            return total
        i += 1


def theta_of(D, mutate=None, first=1):
    n, s, m, w0, th0 = setup(D, mutate)
    return abs(product(lambda i: m * mp.cosh(th0 + (i + first) * w0)))


def f_of(D, F=None, mutate=None, first=0):
    n, s, m, w0, th0 = setup(D, mutate)
    q = core_rapidity(D, F, mutate)[0]
    return product(lambda i: m * mp.cosh(q + w0 / 2 + (i + first) * w0))


def passage_checks(mutate=None):
    mp.mp.dps = DPS
    shift = MOVE if mutate == "line" else 0
    # the exact reversal's own small part, 1/(cosh^(1/2) sinh), through the line
    z0, z1 = -END, END
    seed = lambda z: 1 / (mp.sqrt(mp.cosh(z)) * mp.sinh(z))
    psi, dpsi = seed(z0), mp.diff(seed, z0)
    H = mp.mpf("0.8") * mp.j
    psi, dpsi = integrate([z0, z0 / 2 + H, z1 / 2 + H, z1], psi, dpsi, mp.mpc("1.5"), shift)
    miss = abs(psi / seed(z1) - 1)
    need(miss < mp.mpf(10) ** (-30), "the background's tail leaves the line as it must: miss %s" % mp.nstr(miss, 3))
    # the tail's rate against the line
    for D in DS:
        n, s, m, w0, th0 = setup(D, mutate)
        M = m * mp.cosh(th0)
        T = passage_ode(M)
        need(abs(T) < mp.mpf(10) ** (-30), "D %s: one exponential on both sides for the tail, T = %s" % (D, mp.nstr(abs(T), 3)))
    for M in (mp.mpf("4.5"), mp.mpc("2", "-3"), mp.mpc("-1.7", "-2.4")):
        a = passage_ode(M, side=1)
        b = passage_ode(M, side=-1)
        c = passage_ode(M, side=1, dps=75, height="1.0", end=mp.mpf("1.8"))
        need(max(abs(a - b), abs(a - c)) < mp.mpf(10) ** (-32) * abs(a),
             "T(%s): the same above and below the line and on another path" % mp.nstr(M, 3))
    for M in (mp.mpf("45"), mp.mpc("-20", "-42")):
        a, b = passage_ode(M), passage_series(M)
        need(abs(a / b - 1) < mp.mpf(10) ** (-30), "T(%s): integration and large-M series agree" % mp.nstr(M, 3))


# ---------------------------------------------------------------- the table


def s30(x):
    return mp.nstr(x, 30, strip_zeros=False)


def rows_passage(mutate=None):
    rows = []

    def put(D, quantity, i, M, z, how):
        z = mp.mpc(z)
        rows.append(dict(D=D, quantity=quantity, index=i,
                         M_re="" if M is None else s30(mp.re(M)), M_im="" if M is None else s30(mp.im(M)),
                         re=s30(z.real), im=s30(z.imag), size=s30(abs(z)), turn=s30(mp.arg(z) / (2 * mp.pi)),
                         method=how))

    for D in DS:
        n, s, m, w0, th0 = setup(D, mutate)
        q = core_rapidity(D, None, mutate)[0]
        for i in range(1, 4):
            M = m * mp.cosh(th0 + i * w0)
            put(D, "T at the tail", i, M, passage(M), "integration" if abs(M) <= LARGE else "series")
        for i in range(0, 3):
            M = m * mp.cosh(q + w0 / 2 + i * w0)
            put(D, "T at the core, F = 3/s", i, M, passage(M), "integration" if abs(M) <= LARGE else "series")
        put(D, "Theta", "", None, theta_of(D, mutate), "product from i = 1")
        put(D, "f, F = 3/s", "", None, f_of(D, None, mutate), "product from i = 0")
    for first in (0, 1):
        put("4", "f, F = 2", "", None, f_of("4", 2, mutate, first), "product from i = %d" % first)
    return rows


FIELDS = ("D", "quantity", "index", "M_re", "M_im", "re", "im", "size", "turn", "method")


def all_rows(mutate=None):
    mp.mp.dps = DPS
    return rows_passage(mutate)


def compare_table(rows):
    with open(TABLE, encoding="utf-8", newline="") as fh:
        old = list(csv.DictReader(fh))
    need(len(old) == len(rows), "the table has %d rows, recomputed %d" % (len(old), len(rows)))
    worst = mp.mpf(0)
    for a, b in zip(old, rows):
        x = mp.mpc(a["re"], a["im"])
        y = mp.mpc(b["re"], b["im"])
        worst = max(worst, abs(x - y) / max(abs(x), mp.mpf(1)))
    need(worst < mp.mpf(10) ** (-27), "recomputed against the table, largest difference %s" % mp.nstr(worst, 3))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=("derive", "passage", "write", "check"))
    ap.add_argument("--mutate", choices=("mass", "line"))
    a = ap.parse_args()
    mp.mp.dps = DPS
    if a.command in ("derive", "check"):
        derive(a.mutate)
    if a.command in ("passage", "check"):
        passage_checks(a.mutate)
    if a.command == "write":
        rows = all_rows(a.mutate)
        with open(TABLE, "w", encoding="utf-8", newline="") as fh:
            out = csv.DictWriter(fh, FIELDS, lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
        print("wrote", len(rows), "rows to", TABLE.name)
    if a.command == "check":
        compare_table(all_rows(a.mutate))
    print("failed checks:", need.failed)
    sys.exit(1 if need.failed else 0)


if __name__ == "__main__":
    main()
