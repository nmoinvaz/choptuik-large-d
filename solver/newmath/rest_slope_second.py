#!/usr/bin/env python3
"""A falling rate at the center and the second condition on the past light cone (#1326).

Note: notes/REST_SLOPE_SECOND.md. Table: rest_slope_second.csv, written by
`python3 solver/newmath/rest_slope_second.py write --other=DIR`, where DIR holds the calculation it is compared with:
`git archive 083b3c481 solver hp | tar -x -C DIR` (branch wip/i1326-tilt).

    equation  field equations -> one equation for f = |grad r|^2 in the (ln r, phi) plane (sympy), its linearization
    tails     what the tails leave at the powers q = 0, 1, 2, on the summed tails (mpmath)
    core      the tails of the steady core and their first order in the slope; residual of the full equation
    wave      the saddle formula for the core's wave against quadrature, on a planted spectrum
    scan      how far the second condition is from holding, by saddle and over one rest
    against   the roots of the other calculation, on each of its two curves and by saddle (needs --other)
    write     recompute the scan and the roots above, and write the table
    check     all but against, and the scan against the table

With --mutate=NAME a command must exit 1: coef (a coefficient of the equation) in equation, sign (the tails
without (-1)^J) in tails, source (the slope's source dropped) in core, corr (a correction dropped) in wave,
same (the first power taken again in place of the second) in scan and check, onecurve (one curve taken twice) in against.
"""
import argparse
import csv
import random
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from numpy.polynomial import chebyshev
from scipy.integrate import solve_ivp
from scipy.special import loggamma

HERE = Path(__file__).resolve().parent
TABLE = HERE / "rest_slope_second.csv"
FIELDS = ("D", "method", "solution", "b", "F0", "c0", "h", "delta", "turn", "inside")
DS = (3.5, 4.0, 4.5, 5.0)
SLOPES = (-0.06, -0.03, -0.012, 0.012, 0.03, 0.06)
RING = np.exp(2j * np.pi * np.arange(16) / 16)


def need(ok, text):
    print("ok   " if ok else "FAIL ", text, flush=True)
    need.failed += 0 if ok else 1


need.failed = 0


# ---------------------------------------------------------------- the equation


def operator(n, f, fX, fp, fXX, fXp, fpp, last=1):
    """The field equations as one equation for f(X, phi), X = ln r."""
    E = fX - (n - 1) * (1 - f)
    return (-E * fpp + fp * fXp - 2 * f * fXX + (n - 2) * fp**2 / 2 + 2 * fX**2
            + 2 * (2 * n * f - 3 * n + 3) * fX + 4 * (n - 1) * (f - 1) * (n * f - n + last))


def jet_residual(sp, n, seed, last):
    """The operator on a random jet of a solution of the field equations, written in (theta, chi)."""
    from step_second import reduced_ricci

    th, ch = sp.symbols("theta chi")
    U, P, B = (sp.Function(name)(th, ch) for name in ("u", "p", "b"))
    d = sp.diff

    def jet(F, i, j):
        return sp.Symbol("%s_%d%d" % (F.func.__name__, i, j))

    def to_jets(e):
        e = e.doit()
        reps = {}
        for der in e.atoms(sp.Derivative):
            i = sum(c for v, c in der.variable_count if v == th)
            j = sum(c for v, c in der.variable_count if v == ch)
            reps[der] = jet(der.expr, i, j)
        return e.subs(reps).subs({F: jet(F, 0, 0) for F in (U, P, B)})

    ang, two = reduced_ricci(sp, n, th, ch, U, B)
    matter = (d(P, th) ** 2, d(P, ch) ** 2, d(P, th) * d(P, ch))
    eqs = [ang] + [two[i] - 2 * n * matter[i] for i in range(3)]
    eqs.append(d(P, th, 2) - d(P, ch, 2) + n * (d(U, th) * d(P, th) - d(U, ch) * d(P, ch)))
    rnd = random.Random(seed)
    vals = {}

    def val(sym):
        if sym not in vals:
            vals[sym] = sp.Rational(rnd.randint(-40, 40), 100)
        return vals[sym]

    for F, i, j, v in ((U, 1, 0, "13/10"), (U, 0, 1, "2/5"), (P, 1, 0, "-3/10"), (P, 0, 1, "-9/10"), (B, 0, 0, "0")):
        vals[jet(F, i, j)] = sp.Rational(v)
    for level, order in enumerate((eqs, [d(e, v) for e in eqs for v in (th, ch)])):
        top = level + 2
        dep = [jet(U, i, top - i) for i in range(top + 1)]
        dep += [jet(F, i, top - i) for F in (P, B) for i in range(top - 1)]
        system = [to_jets(e) for e in order]
        known = {s: val(s) for e in system for s in e.free_symbols if s not in dep}
        system = [sp.numer(sp.together(e.subs(known))) for e in system]
        sol = sp.solve(system, dep, dict=True)[0]
        left = {s: val(s) for s in dep if s not in sol}
        vals.update({s: sp.cancel(v.subs(left)) for s, v in sol.items()})
    f = (n - 1) * sp.exp(-2 * B) * (d(U, th) ** 2 - d(U, ch) ** 2)
    det = d(U, th) * d(P, ch) - d(P, th) * d(U, ch)

    def dX(g):
        return (d(P, ch) * d(g, th) - d(P, th) * d(g, ch)) / det

    def dphi(g):
        return (d(U, th) * d(g, ch) - d(U, ch) * d(g, th)) / det

    fX, fp = dX(f), dphi(f)
    nums = []
    for g in (f, fX, fp, dX(fX), dphi(fX), dphi(fp)):
        e = to_jets(g)
        nums.append(sp.N(e.subs({s: val(s) for s in e.free_symbols}), 60))
    return abs(operator(n, *nums, last=last))


def equation_checks(mutate=None):
    import sympy as sp

    last = 2 if mutate == "coef" else 1
    for n in (2, 3, 5):
        worst = max(jet_residual(sp, n, seed, last) for seed in (1, 2))
        need(worst < 1e-40, "the equation holds on random jets of the field equations, n = %d: %.1e" % (n, float(worst)))

    n, F, eps, z, w = sp.symbols("n F epsilon z w", positive=True)
    X, p = sp.symbols("X phi")
    dl = sp.Function("delta")(X, p)
    f = (n - 1) / n + eps * dl
    d = sp.diff
    res = operator(n, f, d(f, X), d(f, p), d(f, X, 2), d(f, X, p), d(f, p, 2), last=last)
    lin = sp.simplify(d(res, eps).subs(eps, 0))
    wave = (n - 1) / n * (d(dl, p, 2) - 2 * d(dl, X, 2) - 2 * n * d(dl, X) - 4 * n * dl)
    need(sp.simplify(lin - wave) == 0, "about y = 1 it is delta_phiphi = 2 delta_XX + 2n delta_X + 4n delta")

    a = F**2 / (n + 1)
    a4 = a**2 * n * (n + 1 - 1 / F**2) / (n + 3)
    u = 1 - a * sp.exp(2 * z) + a4 * sp.exp(4 * z)
    k = sp.sqrt(2) / F
    res = operator(n, u, d(u, z), k * d(u, z), d(u, z, 2), k * d(u, z, 2), k**2 * d(u, z, 2), last=last)
    res = sp.expand(res.subs(z, sp.log(w) / 2))
    need(all(sp.simplify(res.coeff(w, j)) == 0 for j in (0, 1, 2)), "the regular center's series solves it to order 4")


# ---------------------------------------------------------------- what the tails leave


def tails_checks(mutate=None):
    """sum_J (-1)^J e^(-J d) Theta_J exp(-v e^(J w0)) holds the powers v^lambda_q with Gamma(-lambda_q) Theta / w0."""
    mp.mp.dps = 40
    d, w0, v = mp.mpf("3.7"), mp.mpf("1.317"), mp.mpf("0.4")
    sign = 1 if mutate == "sign" else -1
    total = mp.fsum(sign**J * mp.exp(-J * d - v * mp.exp(J * w0)) for J in range(60))
    # the part that is smooth at v = 0, from the poles of Gamma
    smooth = mp.fsum((-v) ** m / mp.factorial(m) / (1 + mp.exp(-d + m * w0)) for m in range(60))
    lam = lambda k: (d + 1j * mp.pi * (2 * k + 1)) / w0
    term = lambda k: mp.gamma(-lam(k)) * v ** lam(k) / w0
    rest = total - smooth - mp.fsum(term(k) for k in range(-40, 40))
    need(abs(rest) < 1e-25, "the summed tails are the smooth series plus every power v^lambda_q: rest %s"
         % mp.nstr(abs(rest), 3))
    for q in (0, 1, 2):
        others = mp.fsum(term(k) for k in range(-40, 40) if k not in (q, -q - 1))
        got = total - smooth - others
        want = 2 * mp.re(term(q))
        need(abs(got - want) < 1e-6 * abs(want), "the coefficient at q = %d is Gamma(-lambda_q)/w0, not zero: %s"
             % (q, mp.nstr(abs(mp.gamma(-lam(q)) / w0), 3)))
    mp.mp.dps = 15


# ---------------------------------------------------------------- the core and its first order in the slope

Z0, ZM = -8.0, -1.0


def roots(F, n):
    """g of the two tails e^(g z); the first has Im q < 0."""
    sq = 1j * np.sqrt(8 * n * F * F * (F * F - 1) - n * n * F**4 + 0j)
    den = 2 * (F * F - 1)
    return (-n * F * F - sq) / den, (-n * F * F + sq) / den


def dg_dF(F, g, n):
    return -(2 * F * g * g + 2 * n * F * g + 4 * n * F) / (2 * (F * F - 1) * g + n * F * F)


def rhs(z, y, F, n, center, mutate):
    """y = (p, f', df/dF, (df/dF)', f1, f1'), p = 1 - f near the center and f - (n-1)/n outside."""
    p, vp, w, wp, h, hp = y.reshape(6, -1)
    u, v = (p, 1 / n - p) if center else (1 / n - p, p)
    f = 1 - u
    k, k1 = np.sqrt(2) / F, -np.sqrt(2) / F**2
    k2 = k * k
    A = k2 * (n - 1) * u - 2 * f
    upp = -((n - 2) * k2 * vp**2 / 2 + 2 * vp**2 + 2 * (2 * n * f - 3 * n + 3) * vp - 4 * (n - 1) * u * n * v) / A
    dfp = (n - 2) * k2 * vp + 4 * vp + 2 * (2 * n * f - 3 * n + 3)
    df = (-k2 * (n - 1) - 2) * upp + 4 * n * vp + 4 * (n - 1) * (2 * n * f - 2 * n + 1)
    dF = -4 / F**3 * ((n - 1) * u * upp + (n - 2) * vp**2 / 2)
    wpp = -(dF + dfp * wp + df * w) / A
    E = vp - (n - 1) * u
    S = -E * (k1 * vp + 2 * k * wp) + k * (vp * wp + upp * w) + (n - 2) * k * vp * w
    if mutate == "source":
        S = 0 * S
    hpp = -(S + dfp * hp + df * h) / A
    return np.array([-vp if center else vp, upp, wp, wpp, hp, hpp]).ravel()


def integrate(F, n, zmax, mutate=None, dense=False):
    F = np.atleast_1d(np.asarray(F, dtype=complex))
    a, da = F * F / (n + 1), 2 * F / (n + 1)
    a4 = a * a * n * (n + 1 - 1 / F**2) / (n + 3)
    da4 = n * (4 * (n + 1) * F**3 - 2 * F) / ((n + 1) ** 2 * (n + 3))
    b = 2 * np.sqrt(2) * F * F * (1 - n) / (n + 1) ** 2 / (4 * (n + 3))
    e = np.exp(2 * Z0)
    y = np.array([a * e - a4 * e * e, -2 * a * e + 4 * a4 * e * e, -da * e + da4 * e * e,
                  -2 * da * e + 4 * da4 * e * e, b * e * e, 4 * b * e * e], dtype=complex).ravel()
    opts = dict(method="DOP853", rtol=1e-12, atol=1e-40, dense_output=dense)
    one = solve_ivp(rhs, (Z0, ZM), y, args=(F, n, True, mutate), **opts)
    y = one.y[:, -1].copy().reshape(6, -1)
    y[0] = 1 / n - y[0]
    two = solve_ivp(rhs, (ZM, zmax), y.ravel(), args=(F, n, False, mutate), **opts)
    assert one.status == 0 and two.status == 0
    return two


def core_tails(F, n, depth=24.0):
    """For each tail e^(g z): C, dC/dF and the coefficient alpha of the first order in dF/dphi."""
    F = np.atleast_1d(np.asarray(F, dtype=complex))
    g1, g2 = roots(F, n)
    zmax = depth / np.min(np.minimum(-np.real(g1), -np.real(g2)))
    sol = integrate(F, n, zmax)
    z = sol.t[-1]
    v, vp, w, wp, h, hp = sol.y[:, -1].reshape(6, -1)
    out = [{"g": g1}, {"g": g2}]
    for i, t in enumerate(out):
        g, go = t["g"], out[1 - i]["g"]
        t["dg"] = dg_dF(F, g, n)
        t["C"] = np.exp(-g * z) * (vp - go * v) / (g - go)
    rw = w - sum(t["C"] * t["dg"] * z * np.exp(t["g"] * z) for t in out)
    rwp = wp - sum(t["C"] * t["dg"] * (1 + t["g"] * z) * np.exp(t["g"] * z) for t in out)
    k, k1 = np.sqrt(2) / F, -np.sqrt(2) / F**2
    for i, t in enumerate(out):
        g, go, C, dg = t["g"], out[1 - i]["g"], t["C"], t["dg"]
        t["dC"] = np.exp(-g * z) * (rwp - go * rw) / (g - go)
        P1 = 2 * (k * k - 2) * g - 2 * n
        t["gamma"] = -k * g * dg * C / P1
        t["beta"] = (-(k1 * g * C + 2 * k * (dg * C + g * t["dC"])) - 2 * (k * k - 2) * t["gamma"]) / P1
    rh = h - sum(np.exp(t["g"] * z) * (t["beta"] * z + t["gamma"] * z * z) for t in out)
    rhp = hp - sum(np.exp(t["g"] * z) * (t["g"] * (t["beta"] * z + t["gamma"] * z * z) + t["beta"]
                                         + 2 * t["gamma"] * z) for t in out)
    for i, t in enumerate(out):
        g, go = t["g"], out[1 - i]["g"]
        t["alpha"] = np.exp(-g * z) * (rhp - go * rh) / (g - go)
    return out


def residual(n, F0, eps, zs, mutate=None):
    """The full equation on f0(z, F) + eps f1(z, F) with F = F0 + eps phi, at phi = 0."""
    sol = integrate(F0, n, max(zs) + 1, mutate, dense=True)
    k, k1 = np.sqrt(2) / F0, -np.sqrt(2) / F0**2
    out = []
    for z in zs:
        y = sol.sol(z)
        dy = rhs(z, y, np.atleast_1d(F0 + 0j), n, False, mutate)
        v, up, w, wp, h, hp = y
        u2, w2, h2 = dy[1], dy[3], dy[5]
        f = (n - 1) / n + v + eps * h
        fX, fXX = up + eps * hp, u2 + eps * h2
        fp = k * fX + eps * w
        fXp = k * fXX + eps * wp
        fpp = k1 * eps * fX + k**2 * fXX + 2 * k * eps * wp
        out.append(abs(operator(n, f, fX, fp, fXX, fXp, fpp)))
    return np.array(out)


def core_checks(mutate=None):
    for n, F in ((2.0, 1.75), (3.0, 1.6)):
        a, b = core_tails(F, n, 22.0)[0], core_tails(F, n, 28.0)[0]
        miss = max(abs(a[key][0] / b[key][0] - 1) for key in ("C", "dC", "alpha"))
        need(miss < 1e-6, "n = %d: C, dC/dF and alpha agree between two depths within %.1e" % (n, miss))
        d = 1e-4
        diff = (core_tails(F + d, n)[0]["C"][0] - core_tails(F - d, n)[0]["C"][0]) / (2 * d)
        miss = abs(diff / b["dC"][0] - 1)
        need(miss < 1e-5, "n = %d: dC/dF of the variational equation against differences: %.1e" % (n, miss))
        zs = (-1.0, 0.0, 1.0, 2.0)
        ratio = residual(n, F, 0.01, zs, mutate) / residual(n, F, 0.005, zs, mutate)
        need(bool(np.all(np.abs(ratio - 4) < 0.3)),
             "n = %d: with f1 the full equation is missed at second order, ratios %s" % (n, np.round(ratio, 2)))


# ---------------------------------------------------------------- passage factors and the two conditions


def ln_T(M):
    """ln of the passage factor of notes/STEP_SECOND_PROGRAM.md."""
    M = np.asarray(M, dtype=complex)
    big = np.abs(M) > 2000
    out = np.empty_like(M)
    out[big] = -11 / (4 * M[big])
    S = M[~big]
    out[~big] = np.log((S - 1.5) / (S + 1.5)) + loggamma(S) + loggamma(S + 1) - 2 * loggamma(S + 0.5)
    return out


class Dim:
    def __init__(self, D, mutate=None):
        self.D = D
        self.n = D - 2
        self.s = np.sqrt(D - 1)
        self.w0 = np.log((self.s + 1) / (self.s - 1))
        self.m = np.sqrt(2 - self.n / 4)
        theta = np.arctanh(self.s / 3)
        self.Q = theta + self.w0 / 2
        self.second = 0 if mutate == "same" else 1
        self.Theta = abs(self.later(theta + self.w0))

    def later(self, x0):
        """prod 1/T(m cosh(x0 + i w0)) over i >= 0."""
        total = 0
        M = 0
        for i in range(int(40 / self.w0)):
            M = self.m * np.cosh(x0 + i * self.w0)
            total += ln_T(M)[()]
            if abs(M) > 1e7:
                break
        total += -11 / (4 * M) * np.exp(-self.w0) / (1 - np.exp(-self.w0))
        return np.exp(-total)

    def f(self, q):
        return np.array([self.later(x + self.w0 / 2) for x in np.atleast_1d(q)])

    def g(self, F):
        return roots(F, self.n)[0]

    def q(self, F, g):
        rn = np.sqrt(self.n)
        q = np.log((g / (rn * F) + rn / 2 + g / rn) / self.m)
        return q

    def lam(self, h, j):
        return (self.n * h / 2 + 1j * np.pi * (2 * j + 1)) / self.w0

    def amplitude(self):
        return -self.n**2 / (self.n - 1)


def derivs(values, r):
    """Derivatives 0 to 4 from values on a circle of radius r."""
    c = np.fft.fft(values) / len(values)
    return [c[k] / r**k * (1, 1, 2, 6, 24)[k] for k in range(5)]


def course(d, t, y0, b, tau=False):
    """y = arcoth F, dy/dt and T: y linear in t, or (tau) in the center's log proper time"""
    rn = np.sqrt(d.n)
    if tau:
        y = np.arcsinh(np.sinh(y0) * np.exp(b * t / rn))
        return y, b * np.tanh(y) / rn, (y - y0) / b
    y = y0 + b * t
    return y, b + 0 * y, np.log(np.cosh(y) / np.cosh(y0)) / (b * rn)


def law(d, t, y0, b, c0, tau=False):
    """F, g, q, Sigma, w = dT/dt, dw/dt and dF/dt"""
    y, dy, T = course(d, t, y0, b, tau)
    F = 1 / np.tanh(y)
    rn = np.sqrt(d.n)
    w = np.tanh(y) / rn
    g = d.g(F)
    return F, g, d.q(F, g), g * (c0 + T - t * w), w, dy / np.cosh(y) ** 2 / rn, -dy / np.sinh(y) ** 2


def saddle(d, lam, y0, b, c0, tau=False, guess=None):
    """The zero of lam + sqrt(n) m cosh q (c0 + T) - t m sinh q, which is dPhi/dt over dq/dt."""
    rn = np.sqrt(d.n)
    if guess is None:
        F = 1 / np.tanh(y0)
        g = d.g(F)
        ch, sh = g / (rn * F) / d.m, (rn / 2 + g / rn) / d.m
        guess = (lam + rn * d.m * ch * c0) / (d.m * sh - d.m * ch / F)
    t = complex(guess)
    for _ in range(200):
        y, dy, T = course(d, t, y0, b, tau)
        F = 1 / np.tanh(y)
        g = d.g(F)
        ch, sh = g / (rn * F) / d.m, (rn / 2 + g / rn) / d.m
        dq = dg_dF(F, g, d.n) * (-dy / np.sinh(y) ** 2) / (rn * d.m * sh)
        val = lam + rn * d.m * ch * (c0 + T) - t * d.m * sh
        der = rn * d.m * sh * dq * (c0 + T) + d.m * ch / F - d.m * sh - t * d.m * ch * dq
        step = -val / der
        step *= min(1, 0.3 / max(abs(step), 1e-300))
        t += step
        if abs(step) < 1e-11:
            return t
    raise ValueError("no saddle")


def reversal(d, h, y0, b, c0, sign, tau=False):
    """t where the path meets the line of the exact reversal that begins (sign -1) or ends (1) the rest"""
    rn = np.sqrt(d.n)
    t = 0.0 if sign < 0 else 15.0
    for _ in range(300):
        y, _, T = course(d, t, y0, b, tau) if b else (y0, 0, t * np.tanh(y0) / rn)
        v = t * d.s - sign * rn * (c0 + T) - d.n * h / 2 * rn
        step = v / (d.s - sign * np.tanh(y))
        t -= step * min(1, 2 / max(abs(step), 1e-300))
        if abs(v) < 1e-9:
            return t
    raise ValueError("no reversal line")


def corrections(a, g, w, Phi, mutate=None):
    """The two Laplace corrections: of matching the data (a, g, w on the circle) and of the flux (Phi)."""
    a, g, w, P = derivs(a, 1.0), derivs(g, 1.0), derivs(w, 1.0), derivs(Phi, 1.0)
    H = g[0] * w[1]
    P3 = -3 * g[1] * w[1] - 2 * g[0] * w[2]
    P4 = -6 * g[2] * w[1] - 8 * g[1] * w[2] - 3 * g[0] * w[3]
    of_data = a[2] / (2 * a[0] * H) + a[1] * P3 / (2 * a[0] * H**2) + P4 / (8 * H**2) + 5 * P3**2 / (24 * H**3)
    if mutate == "corr":
        of_data = 0
    J = -P[2]
    return of_data, J, P


def flux_correction(A, J, P):
    A = derivs(A, 1.0)
    return A[2] / (2 * A[0] * J) + A[1] * P[3] / (2 * A[0] * J**2) + P[4] / (8 * J**2) + 5 * P[3] ** 2 / (24 * J**3)


def condition(d, lam, h, y0, b, c0, tau=False, guess=None):
    """ln(core side) - ln(tail side) at the power lam, and the saddle time"""
    n = d.n
    t = saddle(d, lam, y0, b, c0, tau, guess)
    F, g, q, S, w, wd, _ = law(d, t + RING, y0, b, c0, tau)
    F0, g0, q0, S0, _, wd0, dF0 = law(d, np.array([t]), y0, b, c0, tau)
    out = core_tails(np.concatenate([F0, F]), n)
    C, alpha = out[0]["C"], out[0]["alpha"][0]
    a0 = C[1:] * np.sqrt(g * wd / (2 * np.pi))
    of_data, J, P = corrections(a0, g, w, lam * q + S)
    of_flux = flux_correction(a0 * d.f(q), J, P)
    X = np.sqrt(2 * n) * dF0[0] * alpha / C[0] - of_data + of_flux
    H = g0[0] * wd0[0]
    L = (np.log(d.amplitude() + 0j) + np.log(d.f(q0)[0]) + np.log(C[0]) + lam * q0[0] + S0[0]
         + 0.5 * np.log(H / J) + np.log(1 + X))
    E = L + n * h - lam * d.Q - np.log(4 * d.Theta)
    return E.real + 1j * ((E.imag + np.pi) % (2 * np.pi) - np.pi), t


def start(d, F):
    """h and c0 of the first condition at a constant rate F: linear in both."""
    n = d.n
    g = d.g(F)
    q = d.q(F, g)
    C = core_tails(F, n)[0]["C"][0]
    rest = np.log(d.amplitude() + 0j) + np.log(d.f(q)[0]) + np.log(C) - np.log(4 * d.Theta)
    slope = n / (2 * d.w0) * (q - d.Q) + n
    best = None
    for k in range(-6, 7):
        right = -(rest + 1j * np.pi / d.w0 * (q - d.Q)) + 2j * np.pi * k
        h, c0 = np.linalg.solve([[slope.real, g.real], [slope.imag, g.imag]], [right.real, right.imag])
        if h > 0 and c0 > 0 and (best is None or abs(h - 11 / np.sqrt(d.D - 2) ** 1.5) < best[0]):
            best = (abs(h - 11 / np.sqrt(d.D - 2) ** 1.5), h, c0)
    return best[1], best[2]


def follow(d, v, b):
    """The nearest (h, y0, c0) with the first condition, by least steps."""
    v = np.array(v, float)
    for _ in range(40):
        E = condition(d, d.lam(v[0], 0), v[0], v[1], b, v[2])[0]
        r = np.array([E.real, E.imag])
        if np.abs(r).max() < 1e-7:
            return v
        J = []
        for e in 1e-6 * np.eye(3):
            u = v + e
            Eu = condition(d, d.lam(u[0], 0), u[0], u[1], b, u[2])[0]
            J.append((np.array([Eu.real, Eu.imag]) - r) / 1e-6)
        step = -np.linalg.pinv(np.array(J).T) @ r
        v = v + step * min(1, 0.3 / max(np.abs(step).max(), 1e-300))
    raise ValueError("first condition not met at b = %g" % b)


def scan_saddle(d):
    rows = []
    F = 1.75
    h, c0 = start(d, F)
    first = [h, np.arctanh(1 / F), c0]
    for side in (-1, 1):
        v = first
        for b in sorted((b for b in SLOPES if b * side > 0), key=abs):
            v = follow(d, v, b)
            E1, t1 = condition(d, d.lam(v[0], d.second), v[0], v[1], b, v[2])
            rows.append(dict(D=d.D, method="saddle", solution=0, b=b, F0=1 / np.tanh(v[1]), c0=v[2], h=v[0],
                             delta=E1.real, turn=E1.imag / (2 * np.pi),
                             inside=t1.real - reversal(d, v[0], v[1], b, v[2], -1)))
    return rows


class Stretch:
    """The flux along ln(r/T) = 0 from one reversal line to the next, data of the steady core of the moment."""

    def __init__(self, d, F_lo=1.2, F_hi=4.0, K=60):
        self.d = d
        self.y = (np.arctanh(1 / F_hi), np.arctanh(1 / F_lo))
        nodes = np.cos(np.pi * (np.arange(K) + 0.5) / K)
        F = 1 / np.tanh((sum(self.y) + (self.y[1] - self.y[0]) * nodes) / 2)
        br = core_tails(F, d.n, 22.0)[0]
        A = d.amplitude() * br["C"] * d.f(d.q(F, br["g"]))
        self.A = chebyshev.chebfit(nodes, A, K - 1)
        x, w = np.polynomial.legendre.leggauss(24)
        self.x = np.concatenate([(i + (x + 1) / 2) / 5 for i in range(5)])
        self.w = np.concatenate([w / 10] * 5)

    def __call__(self, lam, h, y0, b, c0):
        d, rn = self.d, np.sqrt(self.d.n)
        yof = lambda t: y0 + b * t
        T = lambda t: np.log(np.cosh(yof(t)) / np.cosh(y0)) / (b * rn) if b else t * np.tanh(y0) / rn
        xof = lambda t: -rn * (c0 + T(t))
        ends = [reversal(d, h, y0, b, c0, sign) for sign in (-1, 1)]
        t = ends[0] + (ends[1] - ends[0]) * self.x
        y = yof(t)
        if y.min() < self.y[0] or y.max() > self.y[1]:
            return None
        x = xof(t)
        dx = -np.tanh(y)
        g = d.g(1 / np.tanh(y))
        q = d.q(1 / np.tanh(y), g)
        A = chebyshev.chebval((2 * y - sum(self.y)) / (self.y[1] - self.y[0]), self.A)
        psi = A * np.exp(rn * x / 2)
        pt, px = psi * d.m * np.cosh(q), psi * d.m * np.sinh(q)
        lam = mp.mpc(lam)
        total = 0
        for i in range(len(t)):
            rho = mp.sqrt(x[i] ** 2 - t[i] ** 2)
            eta = mp.atanh(-t[i] / x[i])
            z = d.m * rho
            lo, hi = mp.besselj(-lam - 1, z), mp.besselj(-lam + 1, z)
            J, dJ = (lo + hi) * z / (-2 * lam), (lo - hi) / 2
            E = mp.exp(lam * eta)
            phi = E * J
            ft = E * (lam * J * (-x[i] / rho**2) + d.m * dJ * (-t[i] / rho))
            fx = E * (lam * J * (t[i] / rho**2) + d.m * dJ * (x[i] / rho))
            total += self.w[i] * ((psi[i] * ft - phi * pt[i]) * dx[i] + (psi[i] * fx - phi * px[i]))
        return complex(total) * (ends[1] - ends[0])


def scan_stretch(d, h, c0):
    seg = Stretch(d)
    rows = []
    for b in (0.0, 0.03, 0.06):
        for F0 in (1.75, 2.2, 3.0):
            for shift in (-1, 0, 1):
                y0 = np.arctanh(1 / F0)
                I = [seg(d.lam(h, j), h, y0, b, c0 + shift) for j in (0, d.second)]
                if I[0] is None:
                    continue
                r = I[1] / I[0] * np.exp(-(d.lam(h, d.second) - d.lam(h, 0)) * d.Q)
                rows.append(dict(D=d.D, method="stretch", solution=0, b=b, F0=F0, c0=c0 + shift, h=h,
                                 delta=np.log(abs(r)), turn=np.angle(r) / (2 * np.pi), inside=0))
    return rows


def scan(mutate=None):
    rows = []
    for D in DS:
        d = Dim(D, mutate)
        sad = scan_saddle(d)
        rows += sad
        base = next(r for r in sad if r["b"] == 0.012)
        rows += scan_stretch(d, base["h"], base["c0"])
        # how close to real the rapidity comes for rates near the real axis
        F = np.linspace(1.02, 4, 300)[None, :] + 1j * np.linspace(-0.6, 0.6, 121)[:, None]
        im = np.abs(d.q(F, d.g(F)).imag)
        rows.append(dict(D=D, method="least 2 pi |Im q| / w0", solution=0, b=0, F0=0, c0=0, h=0,
                         delta=2 * np.pi * im.min() / d.w0, turn=0, inside=0))
        print("D", D, "done", flush=True)
    return rows


def scan_checks(rows):
    for D in DS:
        inside = [float(r["inside"]) for r in rows if float(r["D"]) == D and r["method"] == "saddle"]
        need(min(inside) > 0 if D < 4 else max(inside) < 0,
             "D %.1f: the saddle at q = 1 is %s the start of the rest (Re t from it: %.2f to %.2f)"
             % (D, "after" if D < 4 else "before", min(inside), max(inside)))
        for method in ("saddle", "stretch", "least 2 pi |Im q| / w0"):
            vals = [float(r["delta"]) for r in rows if float(r["D"]) == D and r["method"] == method]
            need(len(vals) > 0 and min(vals) > 5,
                 "D %.1f %s: the core at q = 1 is over the tails by at least e^%.1f (%d cases), so no root"
                 % (D, method, min(vals) if vals else 0, len(vals)))


# ---------------------------------------------------------------- the saddle formula on a planted spectrum


def planted(d, b, y0, c0, lam, mutate=None):
    """Relative miss of the saddle formula for int a(t0) e^(lam q + Sigma) dt0, from data along the path."""
    rn = np.sqrt(d.n)
    x, w = np.polynomial.legendre.leggauss(600)

    def parts(t):
        y = y0 + b * t
        T = np.log(np.cosh(y) / np.cosh(y0)) / (b * rn)
        ww = np.tanh(y) / rn
        F = 1 / np.tanh(y)
        g = d.g(F)
        return F, g, d.q(F, g), T, ww

    def a(t):
        _, g, _, _, _ = parts(t)
        slow = b * (t - 5)
        return np.sqrt(g / np.cosh(y0 + b * t) ** 2) * (1 + 2 * slow + 5 * slow**2)

    def line(center, curve, values):
        """A straight path through center, turned so that exp(-curve s^2/2) falls along it."""
        turn = np.conj(np.sqrt(curve)) / abs(np.sqrt(curve))
        half = 7.0 / np.sqrt(abs(curve))
        t0 = center + turn * half * x
        return turn * half * np.sum(w * values(t0))

    def data(t):
        _, g, _, T, ww = parts(t)

        def f(t0):
            _, g0, _, T0, w0 = parts(t0)
            return a(t0) * np.exp(g0 * (T0 - T + (t - t0) * w0))

        return line(t, g * b / np.cosh(y0 + b * t) ** 2 / rn, f)

    ts = saddle(d, lam, y0, b, c0)
    ring = ts + RING
    _, g, q, T, ww = parts(ring)
    D = np.array([data(t) for t in ring])
    wd = b / np.cosh(y0 + b * ring) ** 2 / rn
    a0 = D * np.sqrt(g * wd / (2 * np.pi))
    Phi = lam * q + g * (c0 + T - ring * ww)
    of_data, J, P = corrections(a0, g, ww, Phi, mutate)
    of_flux = flux_correction(a0, J, P)
    _, g0, q0, T0, w00 = parts(ts)
    S0 = lam * q0 + g0 * (c0 + T0 - ts * w00)
    H = g0 * b / np.cosh(y0 + b * ts) ** 2 / rn

    def f(t0):
        _, g1, q1, T1, w1 = parts(t0)
        return a(t0) * np.exp(lam * q1 + g1 * (c0 + T1 - t0 * w1) - S0)

    exact = line(ts, J, f)
    guess = data(ts) * np.sqrt(H / J) * (1 - of_data + of_flux)
    return abs(guess / exact - 1)


def wave_checks(mutate=None):
    d = Dim(4.0)
    y0, c0 = np.arctanh(1 / 1.75), 6.0
    for j in (0, 1):
        lam = d.lam(5.96, j)
        m1, m2 = planted(d, 0.004, y0, c0, lam, mutate), planted(d, 0.002, y0, c0, lam, mutate)
        need(m1 / m2 > 3.5 and m1 < 1e-3,
             "planted, q = %d: the formula misses by %.2e and %.2e at half the slope (second order or better)" % (j, m1, m2))


# ---------------------------------------------------------------- the other calculation's roots


def against(folder, mutate=None):
    """Their h, b and place: their sum over the tails' T at q = 1 on each curve, and the saddle there."""
    sys.path[:0] = [str(Path(folder) / "solver" / "newmath"), str(Path(folder) / "hp")]
    argv, sys.argv = sys.argv, sys.argv[:1]
    import period_tilt as other
    sys.argv = argv
    rows = []
    with open(other.CSV, encoding="utf-8") as fh:
        table = list(csv.DictReader(fh))
    for row in table:
        D, k = float(row["D"]), int(row["solution"])
        if not row["stop"] or D not in (3.4, 4.0, 4.5) or k > 6:
            continue
        line, d, rn = other.Line(D), Dim(D), np.sqrt(D - 2)
        h, b, T0, X0 = (float(row[c]) for c in ("h", "b", "T", "X"))
        u, stop = np.array([h, b, T0, X0]), float(row["stop"])
        curves = (0.6, 0.6) if mutate == "onecurve" else (0.6, 1.0)
        got = [other.sums(line, u, (1,), late=stop, curves=(z,))[0][0] for z in curves]
        base = dict(D=D, solution=k, b=b, F0=0, c0=0, h=h, inside=0)
        for name, v in zip(("their curve 0.6", "their curve 1.0", "their mean"), (*got, sum(got) / 2)):
            rows.append(dict(base, method=name, delta=np.log(abs(v)), turn=np.angle(v) / (2 * np.pi)))
        # their line in this script's coordinates
        yF = np.arctanh(1 / line.F0)
        y0 = np.arcsinh(np.sinh(yF) * np.exp(-b * T0))
        c0 = X0 + (y0 - yF) / b
        mid = rn * (T0 + np.log(np.sinh(np.arctanh(1 / 1.8)) / np.sinh(yF)) / b)
        for guess in (mid, 5, 10, 0):
            try:
                E, t = condition(d, d.lam(h, 1), h, y0, b, c0, tau=True, guess=guess)
                break
            except (ValueError, FloatingPointError):
                continue
        rows.append(dict(base, method="their root by saddle", c0=c0, F0=1 / np.tanh(y0), delta=E.real,
                         turn=E.imag / (2 * np.pi), inside=t.real - reversal(d, h, y0, b, c0, -1, tau=True)))
        print("D", D, "solution", k, "done", flush=True)
    return rows


def against_checks(rows):
    of = lambda name: [r for r in rows if r["method"] == name]
    low, mean = min(r["delta"] for r in of("their curve 0.6") + of("their curve 1.0")), max(
        r["delta"] for r in of("their mean"))
    need(low > np.log(10) and mean < np.log(10),
         "at their roots I_1/T_1 is at least %.0f on each curve and at most %.1f in the mean of the two"
         % (np.exp(low), np.exp(mean)))
    inside = [r for r in of("their root by saddle") if r["inside"] > 0]
    need(len(inside) > 0 and min(r["delta"] for r in inside) > 4,
         "where its saddle is inside the rest (%d roots), the core there is over the tails by at least e^%.1f"
         % (len(inside), min(r["delta"] for r in inside) if inside else 0))


# ---------------------------------------------------------------- table


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("command", choices=("equation", "tails", "core", "wave", "scan", "against", "write", "check"))
    ap.add_argument("--mutate", choices=("coef", "sign", "source", "corr", "same", "onecurve"))
    ap.add_argument("--other", help="folder with the branch wip/i1326-tilt")
    a = ap.parse_args()
    if a.mutate and a.command == "write":
        ap.error("the table is not written from mutated input")
    if a.command in ("against", "write") and not a.other:
        ap.error("give --other=DIR")
    if a.command in ("equation", "check"):
        equation_checks(a.mutate)
    if a.command in ("tails", "check"):
        tails_checks(a.mutate)
    if a.command in ("core", "check"):
        core_checks(a.mutate)
    if a.command in ("wave", "check"):
        wave_checks(a.mutate)
    if a.command in ("scan", "write", "check"):
        rows = scan(a.mutate)
        scan_checks(rows)
    if a.command in ("against", "write"):
        theirs = against(a.other, a.mutate)
        against_checks(theirs)
        rows = theirs if a.command == "against" else rows + theirs
    if a.command == "write":
        with open(TABLE, "w", encoding="utf-8", newline="") as fh:
            out = csv.DictWriter(fh, FIELDS, lineterminator="\n")
            out.writeheader()
            out.writerows({k: (r[k] if k == "method" else "%.6g" % r[k]) for k in FIELDS} for r in rows)
        print("wrote", len(rows), "rows to", TABLE.name)
    if a.command == "check":
        with open(TABLE, encoding="utf-8", newline="") as fh:
            old = [r for r in csv.DictReader(fh) if not r["method"].startswith("their")]
        worst = max((abs(float(o["delta"]) - r["delta"]) for o, r in zip(old, rows)), default=1.0)
        need(len(old) == len(rows) and worst < 1e-3,
             "the table has %d rows, recomputed %d, largest difference in delta %.1e" % (len(old), len(rows), worst))
    print("failed checks:", need.failed)
    sys.exit(1 if need.failed else 0)


if __name__ == "__main__":
    main()
