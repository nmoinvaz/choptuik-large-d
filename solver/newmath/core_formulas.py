#!/usr/bin/env python3
"""The formulas of notes/CORE_FORMULAS.md, each derived or calculated again (#1326).

n = D - 2, s = sqrt(D - 1), w = 2 artanh(1/s), m^2 = 2 - n/4, sigma = sqrt2 phi, L = ln r, E = -ln |grad r|^2, y = (n - 1)(e^E - 1), h half the period.

    python3 solver/newmath/core_formulas.py CMD      from the repository's root; exits 1 when a check misses its bar

  check [NAME ...] [--mutate=NAME]   one check for each formula; --mutate plants one mistake in the formula NAME and runs that check alone
  mutants                            every planted mistake, each must be caught
  write                              core_formulas.csv, the numbers that the note quotes
  state DIR [--write]                formula 1 on stored solutions 3 and 4 at D 4, derivatives taken on the stored field (DIR as in reversal_core.py)
  curved [--D=4] [--write]           formula 12 with a center at a constant distance from the fixed point of the boost, and formula 15 against it (a minute)

NAME: one echo speed reversal rest tail beside wave grow pass power smooth ladder count mean. Float64, sympy and mpmath."""
import cmath
import csv
import functools
import math
import os
import sys

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV = os.path.join(HERE, "core_formulas.csv")
OPT = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
ARGS, MUT = [a for a in sys.argv[1:] if not a.startswith("--")], OPT.get("mutate", "")
sys.argv = sys.argv[:1]
sys.path.insert(0, HERE)


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text, flush=True)
    return bool(ok)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


def read(name):
    return list(csv.DictReader(v for v in open(os.path.join(HERE, name), encoding="utf-8") if v[0] != "#"))


@functools.lru_cache(None)
def halves():
    """{D: {solution: half the period}}"""
    out = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "hp/data/solutions_all_D.csv"))):
        if r["best"] == "1":
            out.setdefault(float(r["D"]), {})[int(r["solution"])] = float(r["Delta"]) / 2
    return out


# formula 1

N = sp.symbols("n", positive=True)
LR, SG = sp.symbols("L sigma", real=True)


def strength(E):
    return (N - 1) * (sp.exp(E) - 1)


def equation(E, k=2):
    """the one equation, left side minus right side; k = 2, another value is the planted mistake"""
    y, a, b = strength(E), sp.diff(E, LR), sp.diff(E, SG)
    return (a + y) * sp.diff(b, SG) - b * sp.diff(a, SG) - sp.diff(a, LR) - k * (y - 1) * (a + b**2 / 4 + y) - (y + N - 1) * (a + b**2 / 2)


def one():
    k = 3 if MUT == "one" else 2
    # the field equations in double-null form, ds^2 = -f du dv + r^2 dOmega_n, R_ab = 2n d_a phi d_b phi: the change along a ray v = const, per unit of ln r
    r, f, ru, rv, pu, pv, lf = sp.symbols("r f r_u r_v phi_u phi_v lnf_u")
    ruv = -(N - 1) * (ru * rv + f / 4) / r
    puv, ruu = -N / 2 * (ru * pv + rv * pu) / r, ru * lf - 2 * r * pu**2
    a, b = sp.sqrt(2) * r * pu / ru, sp.sqrt(2) * r * pv / rv
    y = (N - 1) * (-f / (4 * ru * rv) - 1)
    dE = -r / ru * (ruu / ru + ruv / rv - lf)
    db = r / ru * (sp.sqrt(2) * (ru * pv + r * puv) / rv - sp.sqrt(2) * r * pv * ruv / rv**2)
    ok = verdict(zero(dE - (a**2 - y)) and zero(db + N / 2 * a + (y + N / 2 - 1) * b), "on a light ray: dE/d ln r = a^2 - y, and db/d ln r = -(n/2) a - (y + n/2 - 1) b for the rate b of the other rays")
    # with E_sigma = a + b and E_L = -ab - y the laws of both kinds of rays are one equation for E
    E, A, B = (sp.Function(v)(LR, SG) for v in "EAB")
    Y = strength(E)
    EL, ES = -A * B - Y, A + B
    put = {sp.diff(E, LR): EL, sp.diff(E, SG): ES}

    def along(g, v):
        return sp.diff(g, LR) + v * sp.diff(g, SG)
    ray_a, ray_b = along(B, A) + N / 2 * A + (Y + N / 2 - 1) * B, along(A, B) + N / 2 * B + (Y + N / 2 - 1) * A
    whole = (EL + Y) * sp.diff(ES, SG) - ES * sp.diff(ES, LR) - sp.diff(EL, LR) - k * (Y - 1) * (EL + ES**2 / 4 + Y) - (Y + N - 1) * (EL + ES**2 / 2)
    ok &= verdict(zero((whole + B * ray_a + A * ray_b).subs(put).doit()) and zero((sp.diff(EL, SG) - sp.diff(ES, LR) + ray_a + ray_b).subs(put).doit()), "both kinds of rays together are the one equation for E(ln r, sigma)")
    # Navarro 1998, Eq. (25), with the dilaton r^n
    F, P = sp.Function("E")(LR, SG), sp.exp(N * LR)
    J, Om, V = N**2 * sp.exp((N - 1) * LR), 2 * N * P, N * (N - 1) * sp.exp(-LR)
    D = J * (sp.exp(-F) - 1)

    def dP(g):
        return sp.diff(g, LR) / (N * P)
    D_f = sp.diff(D, SG)
    his = -2 * dP(D) * sp.diff(D, SG, 2) + 2 * D_f * sp.diff(dP(D), SG) + (D + J) * (dP(Om) * dP(D) - Om * dP(dP(D))) - Om * V * dP(D) + Om * dP(D)**2 - dP(Om) / Om * D_f**2
    return verdict(zero(his * sp.exp(2 * F - (N - 2) * LR) + 2 * N**3 * equation(F, k)), "it is Eq. (25) of Navarro, gr-qc/9805070, with the dilaton r^n, over -2 n^3 r^(n-2) e^(-2E)") and ok


def echo():
    R = read("solution_harmonics.csv")
    odd = all(int(r["n"]) % 2 == (0 if r["function"] == "radius" else 1) for r in R)
    ok = verdict(odd, "solutions 1 to 6 at D 4: the field has odd harmonics only, the radius even ones")
    V = {(r["solution"], r["name"]): float(r["value"]) for r in read("story_gravity.csv") if r["table"] == "flow" and r["D"] == "4"}
    miss = max(abs(V[str(k), "mean_q2"] / V[str(k), "mean_g2"] - 1) for k in range(1, 7))
    w = 2 * math.atanh(1 / math.sqrt(4 if MUT == "echo" else 3))
    area = max(abs(V[str(k), "half_period"] * (1 - V[str(k), "mean_g2"]) / w - 1) for k in range(3, 7))
    return verdict(miss < 1e-6 and area < 2e-3, f"mean of y over a period = mean of g^2 within {miss:.0e}; h less the integral of g^2 is w within {area:.1e}, solutions 3 to 6") and ok


# formula 3

def slope(n, c, E, E1):
    """E'' of a shape E(L + c sigma)"""
    y = (n - 1) * math.expm1(E)
    return (2 * (y - 1) * (y + E1 + c * c * E1 * E1 / 4) + (y + n - 1) * (E1 + c * c * E1 * E1 / 2)) / (c * c * y - 1)


@functools.lru_cache(None)
def core(n, F):
    """a of the tail y - 1 = Re a e^(g z), z = ln(r/T), of the regular center with the steady rate F. E starts as (F r/(s T))^2"""
    from scipy.integrate import solve_ivp
    c, g = 1 / F, plane(n, 1 / F)[0]
    far, e = 14 / abs(g.real), F * F / (n + 1) * math.exp(-14)
    o = solve_ivp(lambda z, u: [u[1], slope(n, c, *u)], [-7, far], [e, 2 * e], rtol=1e-11, atol=1e-15, method="DOP853", dense_output=True)
    out = []
    for z in (0.7 * far, 0.85 * far):
        (E, E1), p = o.sol(z), cmath.exp(g * z)
        out.append(complex(*np.linalg.solve([[p.real, -p.imag], [(g * p).real, -(g * p).imag]], [(n - 1) * math.expm1(E) - 1, (n - 1) * math.exp(E) * E1])))
    if abs(out[0] / out[1] - 1) > 2e-3:
        raise RuntimeError("the tail is not reached")
    return out[1]


# a of the same tail from center_course.py, which integrates the field along the two kinds of rays
TAILS = {(4.0, 1.7): -0.199919 + 0.329778j, (4.0, 2.0): -0.061681 + 0.327874j, (5.0, 1.7): -0.243915 + 0.110759j, (5.0, 2.0): -0.127837 + 0.154727j}


def speed():
    c, z = sp.symbols("c zeta")
    f = sp.Function("f")
    moving = equation(f(LR + c * SG)).doit().subs(SG, (z - LR) / c).doit()
    f0, f1, f2 = f(z), sp.diff(f(z), z), sp.diff(f(z), z, 2)
    y = strength(f0)
    k = sp.Rational(101, 100) if MUT == "speed" else 1
    ok = verdict(zero(moving - ((c**2 * y - 1) * f2 - k * 2 * (y - 1) * (y + f1 + c**2 * f1**2 / 4) - (y + N - 1) * (f1 + c**2 * f1**2 / 2))), "E(ln r + c sigma): one ordinary equation for every speed c")
    miss = max(abs(core(D - 2, F) / a - 1) for (D, F), a in TAILS.items())
    return verdict(miss < 1e-4, f"with c = 1/F it gives the steady center: size and phase of its tail as from another program within {miss:.0e}") and ok


def reversal():
    th, ch, x = sp.symbols("theta chi T", real=True)
    s = sp.sqrt(N + 1)
    c = sp.sqrt(N + 2) if MUT == "reversal" else s
    ok = verdict(zero(equation(-sp.log((1 - 1 / N) * (1 + sp.exp(2 * (LR + c * SG)) / N)))), "|grad r|^2 = (1 - 1/n)(1 + r^2 e^(2 s sigma)/n) solves the one equation")
    # Kol's metric r^2[(dtheta^2 - dchi^2)/(n - 1) + dOmega], r^n = cosh(chi) e^(s theta), n sigma = -(theta + s ln cosh chi)
    lnc, T = sp.log(sp.cosh(ch)), sp.tanh(ch)
    place = (lnc + s * th) / N - s * (th + s * lnc) / N + lnc
    ok &= verdict(zero(place) and zero((1 - 1 / N) * (1 + sp.sech(ch)**2 / N) - (N - 1) * (s**2 - T**2) / N**2), "it is Kol's reversal: r e^(s sigma) = 1/cosh chi")
    S, g = sp.symbols("S g", positive=True)
    ray = -(1 + S * x) / (S + x)
    rate = -sp.diff(ray, x) * (1 - x**2) * (S**2 - 1) / (x + S)           # d/dtau on theta = chi + const, tau = -ln r
    ok &= verdict(zero(rate - (1 - ray**2) * (S + ray)), "on a light ray dg/dtau = (1 - g^2)(s + g)")
    return verdict(zero(sp.diff(sp.log(S + g), g) - 1 / (S + g)) and abs(math.log((math.sqrt(3) + 1) / (math.sqrt(3) - 1)) - 2 * math.atanh(1 / math.sqrt(3))) < 1e-15, "its area is the integral of dg/(s + g) from -1 to 1: w = ln((s + 1)/(s - 1)) = 2 arcoth s") and ok


def rest():
    E = sp.log(N / (N - (2 if MUT == "rest" else 1))) + 0 * LR
    return verdict(zero(equation(E)) and zero(strength(E) - 1) and zero(1 - sp.exp(-E) - 1 / N), "E constant: y = 1 and 2m/r^(n-1) = 1/n")


# small waves

def plane(n, c):
    """g and the rapidity q of the wave e^(g(L + c sigma)) in a rest: (1 - c^2) g^2 + n g + 2 n = 0, m e^q = sqrt(n)/2 + g(1 + c)/sqrt(n). Im q < 0, or g > 0 where g is real"""
    m, rn = math.sqrt(2 - n / 4), math.sqrt(n)
    roots = np.roots([1 - c * c, n, 2 * n]).astype(complex)
    q = [cmath.log((rn / 2 + g * (1 + c) / rn) / m) for g in roots]
    i = int(np.argmin([v.imag for v in q])) if abs(roots[0].imag) > 1e-12 else int(np.argmax(roots.real))
    return complex(roots[i]), q[i], m


def linear(E0, e):
    k = sp.symbols("k")
    return sp.diff(equation(E0 + k * e), k).subs(k, 0).doit()


QUIET = sp.log(N / (N - 1)) + 0 * LR


def wave():
    e, psi = sp.Function("e")(LR, SG), sp.Function("psi")(LR, SG)
    lin = linear(QUIET, e)
    ok = verdict(zero(lin - (sp.diff(e, SG, 2) - sp.diff(e, LR, 2) - N * sp.diff(e, LR) - 2 * N * e)), "a small change e of E in a rest: e_ss = e_LL + n e_L + 2 n e")
    m2 = 2 - N / (5 if MUT == "wave" else 4)
    return verdict(zero(lin.subs(e, psi * sp.exp(-N * LR / 2)).doit() * sp.exp(N * LR / 2) - (sp.diff(psi, SG, 2) - sp.diff(psi, LR, 2) - N * m2 * psi)), "e = r^(-n/2) psi, x = sqrt(n) ln r, t = sqrt(n) sigma: psi_tt = psi_xx + (2 - n/4) psi") and ok


def tail():
    g, c, F = sp.symbols("g c F", positive=True)
    k = sp.Rational(101, 100) if MUT == "tail" else 1
    ok = verdict(zero(linear(QUIET, sp.exp(g * (LR + c * SG))) * sp.exp(-g * (LR + c * SG)) + (1 - c**2) * g**2 + N * g + k * 2 * N), "the wave e^(g(ln r + c sigma)) needs (1 - c^2) g^2 + n g + 2 n = 0")
    ok &= verdict(zero((1 - (N + 1)) * g**2 + N * g + 2 * N + N * (g - 2) * (g + 1)), "at the speed s of a reversal g = 2 or -1")
    both = N**2 / 4 - N * (2 - N / 4) * (F**2 - 1)
    ok &= verdict(zero(N**2 - 8 * N * (1 - 1 / F**2) - 4 * both / F**2) and zero(both.subs(F, sp.sqrt(8 / (8 - N)))), "its discriminant is 4 (Lp Lm)/F^2 with the two rates Lp, Lm of formula 9: it swings for F^2 > 8/(8 - n)")
    far = max(abs(math.tanh(plane(n, 1 / v)[1].real) - 1 / v) for n in (1.5, 2, 3) for v in (1.9, 2.4, 3.1))
    damp = max(abs(math.cos(math.pi + plane(n, 1 / v)[1].imag) - math.sqrt(n / (8 - n) / (v * v - 1))) for n in (1.5, 2, 3) for v in (1.9, 2.4, 3.1))
    return verdict(far < 1e-12 and damp < 1e-12, f"where it swings tanh(Re q) = 1/F, the slope of the center's own path, and m e^q = -K e^(i delta) with cos(delta) = sqrt(n/((8 - n)(F^2 - 1))), within {max(far, damp):.0e}") and ok


def grow():
    g, l, F = sp.symbols("g lambda F", positive=True)
    law = (F**2 - 1) * g**2 + (N * F**2 - 2 * l) * g + 2 * N * F**2 - l**2
    e = g * LR + (g + l) * SG / F
    ok = verdict(zero(linear(QUIET, sp.exp(e)) * sp.exp(-e) * F**2 + law), "a change e^(lambda tau) of a center of rate F leaves as r^g: (F^2 - 1) g^2 + (n F^2 - 2 lambda) g + 2 n F^2 - lambda^2 = 0")
    half = sp.sqrt(N * (8 - N) * (F**2 - (2 if MUT == "grow" else 1))) / 2
    disc = sp.discriminant(law, g)
    return verdict(zero(disc.subs(l, N / 2 + half)) and zero(disc.subs(l, N / 2 - half)), "its two g meet at lambda = n/2 +- sqrt(n (8 - n)(F^2 - 1))/2") and ok


def beside():
    """formula 7: the one equation linearized about the reversal, rational in T = tanh chi. P[i, j] is d_theta^i d_chi^j Psi, and the factor r^(-n/2) = e^(-s theta/2) cosh^(-1/2) chi is carried by hand"""
    s, T = sp.symbols("s T", positive=True)
    n, P = s**2 - 1, {(i, j): sp.Symbol(f"P{i}{j}") for i in range(4) for j in range(4)}

    def dchi(f, p):
        return sp.diff(f, T) * (1 - T**2) + sum(sp.diff(f, P[i, j]) * P[i, j + 1] for i, j in P if j < 3) - (T / 2 * f if p else 0)

    def dth(f, p):
        return sum(sp.diff(f, P[i, j]) * P[i + 1, j] for i, j in P if i < 3) - (s / 2 * f if p else 0)
    inv = sp.Matrix([[s / n, T / n], [-1 / n, -s * T / n]]).inv().applyfunc(sp.factor)       # d(theta, chi)/d(L, sigma)

    def dL(f, p=False):
        return dth(f, p) * inv[0, 0] + dchi(f, p) * inv[1, 0]

    def dS(f, p=False):
        return dth(f, p) * inv[0, 1] + dchi(f, p) * inv[1, 1]
    G = n**2 / ((n - 1) * (n + 1 - T**2))
    y, a, b = (n - 1) * (G - 1), sp.factor(dL(G) / G), sp.factor(dS(G) / G)
    aa, ab, bb = (sp.factor(v) for v in (dL(a), dS(a), dS(b)))
    e = P[0, 0] * T / (1 + (1 - T**2) / n)
    u, v, dy = dL(e, True), dS(e, True), (y + n - 1) * e
    lin = (u + dy) * bb + (a + y) * dS(v, True) - v * ab - b * dS(u, True) - dL(u, True) - 2 * dy * (a + b**2 / 4 + y) - 2 * (y - 1) * (u + b * v / 2 + dy) - dy * (a + b**2 / 2) - (y + n - 1) * (u + b * v)
    pot = 2 * (1 - T**2) / T**2 - sp.Rational(3, 5 if MUT == "beside" else 4) * (1 - T**2)
    ok = verdict(sp.expand(sp.together(lin - n * T / (1 + (1 - T**2) / n)**2 * (P[0, 2] - P[2, 0] - (2 - n / 4 + pot) * P[0, 0]))) == 0,
                 "delta E = r^(-n/2) tanh(chi)/(1 + sech^2(chi)/n) Psi at fixed r and phi: Psi'' = Psi_thth + [m^2 + 2/sinh^2 - 3/(4 cosh^2)] Psi, every n")
    test = (1 - T**2) / 4                                                                       # 1/(4 cosh^2)
    U = 1 / T + T / 2                                                                           # (ln u)', u = sinh sqrt(cosh)
    U1 = sp.diff(U, T) * (1 - T**2)
    return verdict(zero(U1 + U**2 - sp.Rational(9, 4) - test) and zero(test - 2 * U1 - 2 * (1 - T**2) / T**2 + sp.Rational(3, 4) * (1 - T**2)), "it is the Darboux partner of 1/(4 cosh^2), what a test field meets, by u = sinh(chi) sqrt(cosh(chi)) at kappa = 3/2") and ok


# formula 10

def passes(k):
    """what e^(kappa chi) is multiplied by from before a reversal to after it"""
    from scipy.special import loggamma
    return cmath.exp(loggamma(1 + k) + loggamma(k) - 2 * loggamma(0.5 + k)) * (k - 1.5) / (k + (1.6 if MUT == "pass" else 1.5))


def by_hand(k):
    """the same from the solutions sinh^p cosh^(3/2) F(.; p + 1/2; -sinh^2), p = 2 and -1, and their Wronskian -3"""
    k = mp.mpmathify(k)

    def grows(p):
        return mp.gamma(p + mp.mpf(1) / 2) * mp.gamma(k) * 2**-k / mp.gamma((p + 1.5 + k) / 2) / mp.gamma((p - 0.5 + k) / 2)
    return complex(-4 * k / 3 * grows(2) * grows(-1))


def integrated(k, far=12.0, side=1):
    """the wave equation beside a reversal along a path past chi = 0, above or below: what goes through and what is thrown back"""
    from scipy.integrate import solve_ivp
    k, path, y = complex(k), [-far, -1, 0.7j * side, 1, far], np.array([1, k], complex)
    for a, b in zip(path, path[1:]):
        y = solve_ivp(lambda t, y, a=a, b=b: [(b - a) * y[1], (b - a) * (k * k + 2 / np.sinh(a + (b - a) * t)**2 - 0.75 / np.cosh(a + (b - a) * t)**2) * y[0]], [0, 1], y, rtol=1e-12, atol=1e-14, method="DOP853").y[:, -1]
    return (y[0] + y[1] / k) / 2 * np.exp(-2 * k * far), (y[0] - y[1] / k) / 2


def passing():
    ks = (0.7, 2, 3.3, 0.4 + 1.2j, 0.3 - 0.8j)
    a = max(abs(passes(k) / by_hand(k) - 1) for k in ks)
    b = max(abs(passes(k) / integrated(k, side=v)[0] - 1) for k in ks for v in (1, -1))
    ok = verdict(a < 1e-12 and b < 1e-7, f"Gamma(k)Gamma(k+1)/Gamma(k+1/2)^2 (k-3/2)/(k+3/2): from the hypergeometric solutions within {a:.0e}, integrated past chi = 0 on both sides within {b:.0e}")
    back = [integrated(k)[1] * cmath.sin(math.pi * k) for k in (0.3 + 0.8j, 0.2 - 0.9j, 0.9j)]
    c = max(abs(v - back[0]) for v in back)
    return verdict(c < 1e-6 and abs(abs(back[0]) - 1) < 1e-6, f"the part thrown back is {back[0].real:+.6f}/sin(pi kappa), within {c:.0e}") and ok


# formulas 11 and 12

def weight(n, q):
    """Pi: the product of 1/T over all reversals that a wave of rapidity q passes on its way back to the light cone"""
    w, m, out = 2 * math.atanh(1 / math.sqrt(n + 1)), math.sqrt(2 - n / 4), 1
    for i in range(200):
        k = m * cmath.cosh(q + w / 2 + i * w)
        if abs(k) > 1e9:
            return out
        out /= passes(k)


def power():
    mp.mp.dps, far = 160, 0
    for D, k in ((4.0, 3), (5.0, 4)):
        n, h = D - 2, halves()[D][k]
        w, d, K = 2 * mp.atanh(1 / mp.sqrt(D - 1)), mp.mpf(n * h / 2), mp.mpf(1.7)
        lam = [(d + 1j * mp.pi * (2 * j + (0 if MUT == "power" else 1))) / w for j in range(-12, 12)]
        far = max(far, max(abs(mp.exp(-v * w + d) + 1) for v in lam))
        v, M = mp.mpf("0.05"), int(d / w) + 1
        total = mp.fsum((-1)**j * mp.exp(-j * d) * (mp.exp(-K * v * mp.exp(j * w)) - mp.fsum((-K * v * mp.exp(j * w))**i / mp.factorial(i) for i in range(M))) for j in range(-60, 60))
        far = max(far, abs(total * w / mp.re(mp.fsum(mp.gamma(-u) * (K * v)**u for u in lam)) - 1))
    mp.mp.dps = 15
    V = {(r["solution"], r["name"]): float(r["value"]) for r in read("story_gravity.csv") if r["table"] == "flow" and r["D"] == "4"}
    own = [V[str(k), "half_period"] / V[str(k), "reversal_area_over_w0"] / 2 / math.atanh(1 / math.sqrt(3)) for k in range(1, 7)]
    print("     D 4, real part with the solution's own area, solutions 1 to 6: " + " ".join(f"{v:.2f}" for v in own))
    return verdict(far < 1e-4, f"e^(-lambda w) = -e^(-nh/2); the images of a plane wave, less their smooth part, are the sum of Gamma(-lambda)(K v)^lambda/w over these powers, within {float(far):.0e}")


def side(n, c, a, h):
    """ln Z(c), Z = a Pi(q) exp[lambda q + (g s h/2)(1/c - c)], lambda = (n h/2 + i pi)/w"""
    s, (g, q, _) = math.sqrt(n + 1), plane(n, c)
    return cmath.log(a) + cmath.log(weight(n, q)) + complex(n * h / 2, math.pi) / (2 * math.atanh(1 / s)) * q + g * s * h / 2 * (1 / c - c)


def ratio(n, F):
    """alpha, beta with ln(-Z(1/F)/Z(s)) = alpha h + beta"""
    a, b = (side(n, 1 / F, core(n, F) / 2, h) - side(n, math.sqrt(n + 1), 4 if MUT == "smooth" else -4, h) for h in (1.0, 0.0))
    return a - b, b - 1j * math.pi


def straight(D, d=1e-3):
    """the ladder for long rests, h = (k + offset) step: ratio() to first order about F = 3/s, D below 98/17. Returns step and offset, the offset up to a whole number"""
    n, F = D - 2, 3 / math.sqrt(D - 1)
    (a, b), lo, hi = ratio(n, F), ratio(n, F - d)[0], ratio(n, F + d)[0]
    bend = (hi - lo).imag / (hi - lo).real
    return 2 * math.pi / abs(a.imag), ((b.imag - bend * b.real) / 2 / math.pi * -math.copysign(1, a.imag)) % 1


@functools.lru_cache(None)
def roots(D, lo=3.0, hi=14.0):
    """(h, F) with Z(1/F) + Z(s) = 0. ln of the ratio is alpha(F) h + beta(F); both by splines through 80 rates"""
    from scipy.interpolate import CubicSpline
    n = D - 2
    Fs = np.linspace(1.01 * math.sqrt(8 / (8 - n)) + 0.03, 3.0, 80)

    a, b = np.array([ratio(n, F) for F in Fs]).T
    a, b = CubicSpline(Fs, a), CubicSpline(Fs, b.real + 1j * np.unwrap(b.imag))
    Fs = np.linspace(Fs[0], Fs[-1], 40001)
    a, b = a(Fs), b(Fs)
    h = -b.real / a.real
    t, out = (a.imag * h + b.imag) / 2 / math.pi, []
    for i in range(len(Fs) - 1):
        if lo < h[i] < hi and lo < h[i + 1] < hi:
            for j in range(math.ceil(min(t[i], t[i + 1])), math.floor(max(t[i], t[i + 1])) + 1):
                u = (j - t[i]) / (t[i + 1] - t[i])
                out.append((h[i] + u * (h[i + 1] - h[i]), Fs[i] + u * (Fs[i + 1] - Fs[i])))
    return sorted(out)


def smooth():
    mp.mp.dps, far = 20, 0
    for lam, q, eta in ((-1.5, 0.3, -1), (-0.7 + 2j, 0.4 - 0.6j, -1.2), (-2.2 - 1j, 0.2 + 0.5j, -1.5)):
        v = mp.quad(lambda r, lam=lam, q=q, eta=eta: (lam - r * mp.cosh(eta - q)) * mp.exp(lam * eta + r * mp.sinh(eta - q)) * mp.besselj(-lam, r) / r, [0, 1, 4, 10, 30, 80])
        far = max(far, abs(v / (-2 * mp.exp(lam * q)) - 1))
    mp.mp.dps = 15
    ok = verdict(far < 1e-8, f"a plane wave of rapidity q leaves -2 e^(lambda q) on the light cone, within {float(far):.0e}")
    worst, text = 0, []
    for D in (4.0, 5.0):
        for k, h in sorted(halves()[D].items()):
            if k > 2:
                v = 100 * (min((u for u, _ in roots(D)), key=lambda u, h=h: abs(u - h)) / h - 1)
                worst, text = max(worst, abs(v)), text + [f"{k}: {v:+.1f} %"]
    far = max(abs(h / one - o - round(h / one - o)) for D in (4.0, 5.0) for one, o in [straight(D)] for h, _ in roots(D))
    ok &= verdict(far < 0.02, f"all its roots from h 3 to 14 lie at (k + offset) times one step, offset {straight(4.0)[1]:.3f} at D 4 and {straight(5.0)[1]:.3f} at D 5, within {far:.3f} of a step")
    return verdict(worst < 5, "Z(1/F) + Z(s) = 0 with a constant rate: calculated less solved half period at D 4, then 5, solution " + "  ".join(text)) and ok


def reviewed():
    """the same condition in the separate program period_from_ends.py"""
    import period_from_ends as pe
    far = 0
    for D in (4.0, 5.0):
        for F in (1.7, 2.0):
            a, b = pe.closed(D, F)
            far = max(far, abs(cmath.exp(side(D - 2, 1 / F, core(D - 2, F) / 2, 7.5) - side(D - 2, math.sqrt(D - 1), -4, 7.5) - a * 7.5 - b) + 1))
    return verdict(far < 1e-3, f"ln(-Z(1/F)/Z(s)) is alpha h + beta of PERIOD_FROM_ENDS.md within {far:.0e}")


# formulas 13 to 15

def angle(n):
    c = math.sqrt(n * (n + 1)) / (8 - n) if n < 8 else 2
    return math.acos(c) if c < 1 else 0.0


def added(n):
    """what one more solution adds to half the period"""
    d, w = angle(n), 2 * math.atanh(1 / math.sqrt(n + 1))
    return 2 * math.pi / ((8 - n) * math.sqrt(n) * math.sin(d) / 4 + n * (math.pi - d) / (2 * w) * (1.1 if MUT == "ladder" else 1))


def ladder():
    far = abs(added(4.5) / (8 * math.atanh(1 / math.sqrt(5.5)) / 4.5) - 1)
    for n in (1.2, 2, 3, 3.7):
        long = math.sqrt(n * (64 - 17 * n)) / 4 + n / 4 / math.atanh(1 / math.sqrt(n + 1)) * math.acos(-math.sqrt(n * (n + 1)) / (8 - n))
        far = max(far, abs(added(n) * long / 2 / math.pi - 1))
    ok = verdict(far < 1e-12, "2 pi/[(8 - n) sqrt(n) sin(delta)/4 + n(pi - delta)/(2w)], cos(delta) = sqrt(n(n + 1))/(8 - n), is the form with 64 - 17n below D = 98/17, and 4w/n above")
    both = N**2 / 4 - N * (2 - N / 4) * (9 / (N + 1) - 1)
    ok &= verdict(zero(both * (N + 1) / 4 + N * (64 - 17 * N) / 16) and zero((8 - N)**2 - N * (N + 1) - (64 - 17 * N)), "at F = 3/s the first term is (s/2) sqrt(-Lp Lm), and 64 - 17n = (8 - n)^2 - n(n + 1)")
    R = [(D, 100 * (added(D - 2) / (v[k + 1] - v[k]) - 1)) for D, v in halves().items() if 3.2 <= D <= 12 for k in v if k > 2 and k + 1 in v]
    rms = math.sqrt(np.mean([v * v for D, v in R if 4.3 <= D <= 5.3]))
    return verdict(max(abs(v) for _, v in R) < 4.3 and rms < 0.6, f"{len(R)} solved steps from solution 3 on, D 3.2 to 12: {min(v for _, v in R):+.1f} to {max(v for _, v in R):+.1f} %, rms {rms:.2f} % from D 4.3 to 5.3; at D 4 it is {added(2.0):.4f}") and ok


def count():
    V = {(float(r["D"]), int(r["solution"])): int(float(r["value"])) for r in read("story_gravity.csv") if r["table"] == "modes" and r["name"] == "count"}
    good = sum(v == 2 * k - (2 if MUT == "count" else 1) for (_, k), v in V.items())
    return verdict(good == len(V), f"{good} of {len(V)} stored counts of growing modes are 2k - 1, solutions 1 to {max(k for _, k in V)}, D {min(V)[0]:g} to {max(V)[0]:g}")


def mean_rate(D):
    """mean rate of a center at a constant distance b from the fixed point of the boost: coth of the middle of its rest, the saddle eta*, the middle. nan where b lies inside the turning point mu/m of the wave"""
    from scipy.optimize import brentq
    n, s = D - 2, math.sqrt(D - 1)
    w = 2 * math.atanh(1 / s)
    e = brentq(lambda x: x - 1 / math.tanh(x) - math.atanh(s / 3) + (1 if MUT == "mean" else 1.5) * w, 1e-3, 9)
    mid = math.asinh(math.sqrt(n) * w / 2 * math.sinh(e))
    return (1 / math.tanh(mid) if math.sqrt(2 - n / 4) * w > math.sinh(mid) else math.nan), e, mid


@functools.lru_cache(None)
def sizes():
    """{D: {solution: (h, A)}}, A the largest sqrt2 |phi| at the center"""
    out = {}
    for name in ("modes_offset.csv", "growth_low_d.csv"):
        for r in read(name):
            out.setdefault(round(float(r["D"]), 5), {})[int(r["solution"])] = float(r["period"]) / 2, float(r["size"])
    return out


def solved_rate(v, k):
    """2 dA/dh from solution k to k + 1"""
    return 2 * (v[k + 1][1] - v[k][1]) / (v[k + 1][0] - v[k][0])


def mean():
    text, worst = [], 0
    for D, v in sorted(sizes().items()):
        k = max(v) - 1
        if 3.5 <= D < 5.9 and k > 2 and k in v:
            f, got = mean_rate(D)[0], solved_rate(v, k)
            worst = max(worst, abs(f / got - 1))
            text.append(f"D {D:g}: {f:.3f} for {got:.3f} ({k} to {k + 1})")
    return verdict(worst < 0.06 and len(text) > 3, "rate that one more solution adds at the center, 2 dA/dh, from eta - coth(eta) = theta - 3w/2: " + ", ".join(text))


CHECKS = dict(zip("one echo speed reversal rest tail beside wave grow pass power smooth ladder count mean".split(),
                  (one, echo, speed, reversal, rest, tail, beside, wave, grow, passing, power, smooth, ladder, count, mean)))


def check():
    if MUT and MUT not in CHECKS:
        sys.exit(f"no formula is called {MUT}")
    ok = True
    for name in [MUT] if MUT else ARGS[1:] or CHECKS:
        print(name)
        ok &= CHECKS[name]()
    return ok if MUT or ARGS[1:] else reviewed() and ok


def mutants():
    import subprocess
    ok = True
    for name in CHECKS:
        done = subprocess.run([sys.executable, os.path.abspath(__file__), "check", "--mutate=" + name], capture_output=True, text=True, cwd=ROOT)
        ok &= verdict(done.returncode == 1 and "FAIL" in done.stdout, f"mistake in {name}: exit {done.returncode}")
    return ok


def save(rows, mine):
    """rows of the formulas `mine` are replaced, the others stay"""
    old = [tuple(r.values()) for r in csv.DictReader(open(CSV, encoding="utf-8")) if r["formula"] not in mine] if os.path.exists(CSV) else []
    with open(CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["formula", "D", "solution", "name", "value"])
        w.writerows(sorted(old + [(a, f"{b:g}", str(c), d, f"{e:.6g}") for a, b, c, d, e in rows if math.isfinite(e)], key=lambda q: (q[0], float(q[1]))))
    return True


def table():
    rows = []
    for D in (3.2, 3.5, 4, 4.5, 5, 5.5, 6, 7):
        n, (f, e, mid), v = D - 2, mean_rate(D), sizes().get(D, {})
        rows += [("ladder", D, "", "offset", straight(D)[1]), ("smooth", D, "", "next_power_too_large", math.exp(2 * math.pi * abs(plane(n, math.sqrt(D - 1) / 3)[1].imag) / 2 / math.atanh(1 / math.sqrt(D - 1))))] if angle(n) else []
        rows += [("ladder", D, "", "step", added(n)), ("ladder", D, "", "delta_degrees", math.degrees(angle(n)))]
        rows += [("mean", D, "", "rate", f), ("mean", D, "", "rate_constant", 3 / math.sqrt(D - 1)), ("mean", D, "", "saddle", e), ("mean", D, "", "middle", mid)]
        rows += [("mean", D, k + 1, "solved_rate", solved_rate(v, k)) for k in sorted(v) if k > 1 and k + 1 in v]
    lo, hi = 5.0, 6.5                                                            # where the path of formula 15 reaches the turning point of the wave
    while hi - lo > 1e-9:
        lo, hi = ((lo + hi) / 2, hi) if math.isfinite(mean_rate((lo + hi) / 2)[0]) else (lo, (lo + hi) / 2)
    rows += [("mean", lo, "", "last_D", lo)]
    for D in (3.5, 4.0, 4.5, 5.0, 5.5):
        for h, F in roots(D):
            k, h0 = min(((k, v) for k, v in halves().get(D, {}).items() if k > 2), key=lambda q, h=h: abs(q[1] - h), default=(0, math.inf))
            if abs(h / h0 - 1) < 0.07:
                rows += [("smooth", D, k, "h", h), ("smooth", D, k, "too_long_percent", 100 * (h / h0 - 1)), ("smooth", D, k, "rate", F)]
    return save(rows, {"ladder", "mean", "smooth"})


def state(directory):
    """formula 1 on a stored solution: E, ln r and sigma at seven depths 0.01 apart; derivatives in time by Fourier series, in depth by differences of sixth order, then turned into those in ln r and sigma"""
    import reversal_core as rc
    rows, ok, H, D1, D2 = [], True, 0.01, np.array([-1, 9, -45, 0, 45, -9, 1]) / 0.6, np.array([2, -27, 270, -490, 270, -27, 2]) / 0.018
    for key in ((3, 4.0), (4, 4.0)):
        S = rc.State(directory, key)
        n, t = S.n, S.grid
        S.deepen(sorted({round(x + H * j, 6) for x in (0.2, 0.4, 0.6, 0.8) for j in range(-3, 4)}))

        def turn(f, odd, up):
            g = np.r_[f, -f] if odd else f
            k = 1j * np.fft.fftfreq(g.size, 1 / t.size)
            k[0] = 1
            g = np.fft.fft(g) * (k if up else 1 / k)
            g[0] = 0
            return np.fft.ifft(g).real[:t.size]
        for x0 in (0.2, 0.4, 0.6, 0.8):
            E, L, Q, lev = [], [], [], []
            for j in range(-3, 4):
                x = round(x0 + H * j, 6)
                s2, d2, w, s4, d4 = (S.rs.fourier(S.st["f"][q][x], t, q in ("s4", "d4")) for q in ("s2", "d2", "w", "s4", "d4"))
                E.append(np.log((S.mu + x * (w - s2) / 2)**2 / ((S.mu - x * (s2 + d2) / 2) * (S.mu - x * (s2 - d2) / 2))))
                S.lnr(0.0, x)
                L.append(S.waves[x])
                Q.append(turn((d4 - x * s4) / 2, True, False))
                lev.append(1 / x - s2.mean() / 2 / S.mu)                           # slope of the mean of ln r in depth
            part = []
            for f, odd, rise, extra in ((E, False, 0, (0, 0)), (L, False, -S.Delta / 4 / math.pi, (lev[3], D1 @ np.array(lev))), (Q, True, 0, (0, 0))):
                f = np.array(f)
                ft = np.array([turn(v, odd, True) for v in f])
                part.append((ft[3] + rise, D1 @ f + extra[0], turn(ft[3], odd, True), D1 @ ft, D2 @ f + extra[1]))
            (Et, Ex, Ett, Etx, Exx), (Lt, Lx, Ltt, Ltx, Lxx), (St, Sx, Stt, Stx, Sxx) = part
            J = Lt * Sx - Lx * St
            EL, ES = (Et * Sx - Ex * St) / J, (Lt * Ex - Lx * Et) / J
            M = np.array([[Lt * Lt, 2 * Lt * St, St * St], [Lt * Lx, Lt * Sx + Lx * St, St * Sx], [Lx * Lx, 2 * Lx * Sx, Sx * Sx]]).transpose(2, 0, 1)
            R = np.array([Ett - EL * Ltt - ES * Stt, Etx - EL * Ltx - ES * Stx, Exx - EL * Lxx - ES * Sxx]).T
            ELL, ELS, ESS = np.linalg.solve(M, R[:, :, None])[:, :, 0].T
            y = (n - 1) * np.expm1(E[3])
            terms = np.array([(EL + y) * ESS, -ES * ELS, -ELL, -2 * (y - 1) * (EL + ES**2 / 4 + y), -(y + n - 1) * (EL + ES**2 / 2)])
            far = abs(J) > 0.05 * np.median(abs(J))                                # not where grad r and grad phi are parallel
            miss = math.sqrt(np.mean(terms.sum(0)[far]**2) / np.mean(abs(terms).sum(0)[far]**2))
            rows.append(("one", key[1], key[0], f"miss_at_depth_{x0}", miss))
            ok &= verdict(miss < 1e-6, f"solution {key[0]}, D {key[1]:g}, depth {x0}: the one equation misses by {miss:.0e} of its terms (rms over a period, {far.mean():.0%} of the points)")
    return (save(rows, {"one"}) if "write" in OPT else True) and ok


class Path:
    """a center at a constant distance b from the fixed point of the boost, for period_from_ends.solve: F = coth(eta), eta from mid - w/2 to mid + w/2, both ends on the lines of the exact reversals"""
    first = 0.04

    def __init__(self, D):
        self.n, self.w = D - 2, 2 * math.atanh(1 / math.sqrt(D - 1))

    def place(self, h):
        return 0.0

    def course(self, h, m, points=1601):
        b, t, e0 = self.n * h / 2 / math.sinh(m[0]), np.linspace(0, h, points), m[0] - self.w / 2
        k = math.sqrt(self.n) / b
        e = np.maximum(np.arccosh(np.maximum(math.cosh(e0) + k * t, 1)), 1e-3)
        return t, (np.sinh(e) - math.sinh(e0)) / k, 1 / np.tanh(e), -k / np.sinh(e)**3, h / 2 / math.tanh(m[0])


def curved():
    import period_from_ends as pe
    D, ok, rows = float(OPT.get("D", 4)), True, []
    mid = mean_rate(D)[2]
    for k, h0 in sorted(halves()[D].items()):
        if k > 2:
            u = next((u for a in (1, 1.02, 1.05) for u in [pe.solve(Path(D), D, h0 * a, (mid,))] if np.isfinite(u[0])), (math.nan, math.nan))
            A, seen = u[0] / 2 / math.tanh(u[1]), sizes()[D].get(k, (0, math.nan))[1]
            ok &= abs(u[0] / h0 - 1) < 0.06
            rows += [(f"curved {D:g}", D, k, a, b) for a, b in (("h", u[0]), ("too_long_percent", 100 * (u[0] / h0 - 1)), ("size_too_large_percent", 100 * (A / seen - 1)), ("middle", u[1]))]
            print(f"D {D:g}, solution {k}: h {u[0]:.4f}, {100 * (u[0] / h0 - 1):+.1f} %; size at the center {A:.3f} for {seen:.3f}, {100 * (A / seen - 1):+.1f} %; middle {u[1]:.4f} for {mid:.4f} by formula 15", flush=True)
    return (save(rows, {f"curved {D:g}"}) if "write" in OPT else True) and verdict(ok, "every half period from solution 3 on within 6 %")


if __name__ == "__main__":
    todo = {"check": check, "mutants": mutants, "write": table, "curved": curved, "state": lambda: state(ARGS[1])}.get(ARGS[0] if ARGS else "")
    sys.exit(__doc__ if not todo else 0 if todo() else 1)
