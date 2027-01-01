#!/usr/bin/env python3
"""kink_formula.py: the rate of a kink at the past light cone, lambda = n/2 - a s (#1326; notes/KINK_RATE.md).

    kink_formula.py wave     [--mutate=coef]     box phi of ds^2 = -2 e^(2 sigma) du dv + r^2 dOmega_n from the metric, n = 2, 3, 4
    kink_formula.py ricci    [--mutate=factor]   R_vv of the same metric from the Christoffel symbols, n = 2, 3
    kink_formula.py orders   [--mutate=sign|order]   phi = A(u)|v - v0|^s: the orders of the linearized equations at the cone
    kink_formula.py flow     [--mutate=sign|drop|shift]   the same law from the linearized flow equation at X = 1
    kink_formula.py files    [--mutate=a|shift]  a = kappa / h against the stored rates and exponents
    kink_formula.py gas      [--mutate=slope|power]   the same law at the sonic point of a collapsing isothermal gas
    kink_formula.py all

s is the exponent of delta phi, delta phi ~ |1 - X|^s, so H = phi + (2/n) X phi_X ~ |1 - X|^(s-1). On the outgoing cone u = const
the perturbation grows as e^(lambda (-ln R)) with lambda = n/2 - a s, a the rate at which light rays leave the cone, n = D - 2.
`orders` derives it in double-null coordinates, `flow` from the flow equation of growth_low_d.Flow, `files` ties a to the stored
numbers. `gas` linearizes Eqs. (A1a) and (A1b) of Ori and Piran, Mon. Not. R. Astron. Soc. 234, 821 (1988), for a velocity ~ x^N behind
the sonic point: the rate is their Eq. (22), (N + 1)V' - N, and equals 1 - a s with a = 1 - V' and s = N + 1, the exponent of the
velocity potential. Every mode of `--mutate` must exit 1. Status: checked symbolically (sympy)."""
import csv
import math
import os
import sys

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
NEW = os.path.join(ROOT, "solver", "newmath")
KW = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
MUT = KW.get("mutate")
A_RAY = sp.Symbol("a")


def verdict(ok, text):
    print(("PASS " if ok else "FAIL ") + text)
    return ok


def metric(n):
    """coordinates (u, v, angles) and the metric -2 e^(2 sigma) du dv + r^2 dOmega_n, and sigma and r as functions of u, v"""
    u, v = sp.symbols("u v", real=True)
    sig, r = sp.Function("sigma")(u, v), sp.Function("r")(u, v)
    ang = sp.symbols(f"th1:{n + 1}", real=True)
    g = sp.zeros(n + 2)
    g[0, 1] = g[1, 0] = -sp.exp(2 * sig)
    w = 1
    for i, t in enumerate(ang):
        g[2 + i, 2 + i] = r ** 2 * w
        w = w * sp.sin(t) ** 2
    return (u, v) + ang, g, sig, r


def christoffel(x, g):
    gi, N = g.inv(), len(x)
    return [[[sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d])) for d in range(N)) / 2
              for c in range(N)] for b in range(N)] for a in range(N)]


def ricci(x, g, a, b):
    """R_ab = d_c G^c_ab - d_b G^c_ac + G^c_cd G^d_ab - G^c_bd G^d_ac"""
    N, G = len(x), christoffel(x, g)
    return sp.simplify(sum(sp.diff(G[c][a][b], x[c]) - sp.diff(G[c][a][c], x[b]) for c in range(N))
                       + sum(G[c][c][d] * G[d][a][b] - G[c][b][d] * G[d][a][c] for c in range(N) for d in range(N)))


def wave(argv=None):
    ok = True
    for n in (2, 3, 4):
        x, g, sig, r = metric(n)
        u, v = x[:2]
        phi = sp.Function("phi")(u, v)
        sq = sp.sqrt(-g.det())
        gi = g.inv()
        box = sum(sp.diff(sq * gi[i, j] * sp.diff(phi, x[j]), x[i]) for i in range(len(x)) for j in range(len(x))) / sq
        c = n - 1 if MUT == "coef" else n
        want = -sp.exp(-2 * sig) * (2 * sp.diff(phi, u, v) + c / r * (sp.diff(r, u) * sp.diff(phi, v) + sp.diff(r, v) * sp.diff(phi, u)))
        ok &= verdict(sp.simplify(box - want) == 0, f"n = {n} (D = {n + 2}): box phi = -e^(-2 sigma)[2 phi_uv + (n/r)(r_u phi_v + r_v phi_u)]")
    return ok


def ricci_vv(argv=None):
    ok = True
    for n in (2, 3):
        x, g, sig, r = metric(n)
        u, v = x[:2]
        got = ricci(x, g, 1, 1)
        f = 1 if MUT == "factor" else 2
        want = -n / r * (sp.diff(r, v, 2) - f * sp.diff(sig, v) * sp.diff(r, v))
        ok &= verdict(sp.simplify(got - want) == 0, f"n = {n}: R_vv = -(n/r)(r_vv - 2 sigma_v r_v)")
    return ok


def orders(argv=None):
    """phi = phi0 + t A(u) y^s with y = v - v0 > 0. The metric functions respond at the orders the constraint allows."""
    u, y, t, s, n, k = sp.symbols("u y t s n k", positive=True)
    A, rho, tau = (sp.Function(q)(u) for q in ("A", "rho", "tau"))
    f0, f1, r0, r1, r2, s0, s1 = (sp.Function(q)(u) for q in ("f0", "f1", "r0", "r1", "r2", "s0", "s1"))
    r = r0 + r1 * y + r2 * y ** 2 + t * rho * y ** (s if MUT == "order" else s + 1)
    sig = s0 + s1 * y + t * tau * y ** s
    phi = f0 + f1 * y + t * A * y ** s
    sign = -1 if MUT == "sign" else 1
    e_wave = 2 * sp.diff(phi, u, y) + n * (sp.diff(r, u) * sp.diff(phi, y) + sign * sp.diff(r, y) * sp.diff(phi, u)) / r
    e_vv = -n / r * (sp.diff(r, y, 2) - 2 * sp.diff(sig, y) * sp.diff(r, y)) - k * sp.diff(phi, y) ** 2
    ok = True
    lin = {}
    for name, e in (("wave", e_wave), ("vv", e_vv)):
        d = sp.diff(e, t).subs(t, 0)
        d = sp.expand(sp.powsimp(sp.expand(d / y ** (s - 1)), force=True))
        lin[name] = d
    lead = {}
    for name in lin:
        lead[name] = sp.simplify(sp.limit(sp.simplify(lin[name].subs(s, sp.Rational(23, 10))), y, 0).subs(s, sp.Rational(23, 10)))
    want = s * (2 * sp.diff(A, u) + n * sp.diff(r0, u) / r0 * A)
    got = sp.simplify(sp.limit(sp.simplify(lin["wave"].subs(s, sp.Rational(23, 10))), y, 0))
    ok &= verdict(sp.simplify(got - want.subs(s, sp.Rational(23, 10))) == 0,
                  "linearized wave equation at order y^(s-1): s (2 A' + n (r0'/r0) A) at s = 2.3; rho and tau do not enter")
    for s_val in (sp.Rational(12, 10), sp.Rational(16, 10), sp.Rational(5, 2), sp.Rational(7, 2)):
        g = sp.simplify(sp.limit(sp.simplify(lin["wave"].subs(s, s_val)), y, 0))
        ok &= verdict(sp.simplify(g - want.subs(s, s_val)) == 0, f"same at s = {s_val}")
    vv = sp.simplify(sp.limit(sp.simplify(lin["vv"].subs(s, sp.Rational(23, 10))), y, 0))
    sol = sp.solve(vv, rho)
    ok &= verdict(len(sol) == 1 and sol[0].has(A) and not sol[0].has(sp.Derivative(A, u)),
                  "the constraint at order y^(s-1) fixes rho (delta r ~ y^(s+1)) from A and tau: " + str(sp.simplify(sol[0])) if sol else "no solution")
    low = {}
    for name in ("wave", "vv"):
        d = sp.diff({"wave": e_wave, "vv": e_vv}[name], t).subs(t, 0).subs(s, sp.Rational(23, 10))
        d = sp.expand(d / y ** sp.Rational(3, 10))
        low[name] = sp.simplify(sp.limit(sp.simplify(d), y, 0))
    ok &= verdict(all(sp.simplify(v) == 0 for v in low.values()),
                  "nothing at order y^(s-2) in either equation: the metric responds at delta r ~ y^(s+1), delta sigma ~ y^s")
    alpha = sp.symbols("alpha")
    r_bad = r0 + t * rho * y ** alpha
    bad = sp.diff(-n / r_bad * sp.diff(r_bad, y, 2), t).subs(t, 0)
    lead_bad = sp.simplify(sp.limit(sp.simplify(bad / y ** (alpha - 2)), y, 0))
    ok &= verdict(sp.simplify(lead_bad + n / r0 * alpha * (alpha - 1) * rho) == 0 and alpha not in sol[0].free_symbols if sol else False,
                  "a delta r ~ y^alpha with alpha < s + 1 has the term -(n/r0) alpha (alpha - 1) rho y^(alpha - 2) and no partner, so rho = 0 unless alpha is 0 or 1")
    # transport: A = c r0^(-n/2) solves the order y^(s-1) equation
    c = sp.symbols("c", positive=True)
    Asol = c * r0 ** (-n / 2)
    ok &= verdict(sp.simplify((2 * sp.diff(Asol, u) + n * sp.diff(r0, u) / r0 * Asol)) == 0, "A = c r0^(-n/2) solves it")
    # conversion to the flow variables: y = (1 - X) R / |r_v|, R = r0 = e^(-sigma_c), |r_v| / R = b e^(a sigma_c)
    sc, a, b = sp.symbols("sigma_c a b", positive=True)
    X1 = sp.symbols("Y", positive=True)  # Y = 1 - X
    R = sp.exp(-sc)
    ysub = X1 * R / (b * sp.exp(a * sc) * R)
    dphi = Asol.subs(r0, R) * ysub ** s
    lam = n / 2 - a * s
    if MUT == "sign":
        lam = n / 2 + a * s
    ok &= verdict(sp.simplify(sp.powsimp(sp.expand(dphi * sp.exp(-lam * sc) * b ** s / (c * X1 ** s)), force=True)) == 1,
                  "delta phi = c R^(-n/2) y^s becomes e^((n/2 - a s) sigma_c) (1 - X)^s / b^s with sigma_c = -ln R")
    return ok


def flow_law(argv=None):
    """dH/ds = (2/g1)[p b/n + a_X H_X] with a_X = (g - X g1)/2 (growth_low_d.Flow.rhs). Linearize about a regular H and put
    delta H = c(s) y^q (y = 1 - X): the coefficient of y^q."""
    X, y, q, n, G1, g1, gX = sp.symbols("X y q n G1 g1 gX", positive=True)
    c = sp.Function("c")
    s = sp.symbols("s")
    # values at the cone: G(1) = G1, g(1) = g1, g_X(1) = (n - 1)(G1 - g1) from g + X g_X/(n - 1) = G
    gXv = (n - 1) * (G1 - g1)
    aX = sp.symbols("aX")  # a(X) = (g - X g1)/2 ~ a1 (X - 1) = -a1 y, a1 = (g_X - g1)/2
    a1 = (gXv - g1) / 2
    b = (n - 1) * G1 - n / 2 * g1  # b = (n - 1) G - (n/2) g at X = 1
    dH = c(s) * y ** q
    dH_X = -sp.diff(dH, y)  # d/dX = -d/dy
    dp = n / 2 * dH  # delta phi_X = (n/2)(delta H - delta phi)/X, and delta phi ~ y^(q+1)
    mult = -1 if MUT == "sign" else 1
    rhs = 2 / g1 * (dp * b / n + mult * (-a1 * y) * dH_X)
    lhs = sp.diff(dH, s)
    eq = sp.simplify(sp.expand((lhs - rhs) / y ** q))
    rate = sp.solve(eq, sp.diff(c(s), s))[0] / c(s)
    lam_g = n - (n - 1) * G1 / g1  # Flow.cone: the rate at which rays leave the cone
    ok = verdict(sp.simplify(rate - (n / 2 - lam_g * (1 + q))) == 0, "the coefficient of y^q obeys c'/c = n/2 - lambda_g (1 + q)")
    ok &= verdict(sp.simplify(-2 * a1 / g1 - lam_g) == 0, "lambda_g = -2 a'(1)/g(1) = n - (n - 1) G/g = Flow.cone: y grows as e^(lambda_g s)")
    sval = sp.symbols("s_phi")
    law = n / 2 - lam_g * sval
    if MUT == "drop":
        law = -lam_g * sval
    if MUT == "shift":
        law = n / 2 - lam_g * (sval - 1)
    ok &= verdict(sp.simplify(law - rate.subs(q, sval - 1)) == 0, "H ~ y^q = y^(s-1) is delta phi ~ y^s: the rate is n/2 - a s")
    return ok


def gas(argv=None):
    """delta V = c x^N + c1 x^(N+1), delta E = -c x^N + e1 x^(N+1) in the linearized equations at x = X - X_s > 0, where
    V_b - X = 1 + (V' - 1) x and E_b' = -V'; their difference at order x^N holds no c1 and no e1"""
    x, V, c, c1, e1 = sp.symbols("x V c c_1 e_1")
    ok = True
    for N in range(1, 7):
        dV, dE = c * x ** N + c1 * x ** (N + 1), -c * x ** N + e1 * x ** (N + 1)
        speed, slope = 1 + (V - 1) * x, (1 if MUT == "slope" else -1) * V
        a1 = speed * sp.diff(dV, x) + V * dV + sp.diff(dE, x)
        a2 = speed * sp.diff(dE, x) + slope * dV + sp.diff(dV, x)
        low = [sp.expand(e).coeff(x, N - 1) for e in (a1, a2)]
        rate = sp.expand((sp.expand(a1 - a2)).coeff(x, N) / (2 * c))
        s = N if MUT == "power" else N + 1
        good = low == [0, 0] and sp.expand(rate - ((N + 1) * V - N)) == 0 and sp.expand(rate.subs(V, 1 - A_RAY) - (1 - A_RAY * s)) == 0
        ok &= verdict(good, f"N = {N}: rate {rate} = 1 - {s} a with a = 1 - V'")
    return ok


def values():
    cone = {(r["solution"], r["D"]): r for r in csv.DictReader(open(os.path.join(NEW, "flow_period_cone.csv")))}
    per = {(r["solution"], r["D"]): r for r in csv.DictReader(open(os.path.join(NEW, "flow_period.csv")))}
    own = {}
    for r in csv.DictReader(open(os.path.join(NEW, "growth_flow.csv"))):
        if r["D"] == "4" and float(r["phase"]) == 0:
            own.setdefault(r["solution"], []).append(float(r["rate"]))
    return cone, per, own


def files(argv=None):
    ok = True
    cone, per, own = values()
    for k in "123456":
        r = cone.get((k, "4"))
        if r is None:
            continue
        kappa, h = float(r["kappa"]), float(per[(k, "4")]["period"]) / 2
        a = kappa / h
        if MUT == "a":
            a *= 1.02
        exp_want = 1 / a - 1  # H's exponent where the rate is 0 at D 4: n/2 = 1
        if MUT == "shift":
            exp_want += 1
        got = float(r["exponent"])
        good = abs(exp_want - got) < 0.012 + 1e-3 * got
        line = f"solution {k}: a = kappa/h = {a:.5f}, 1/a - 1 = {exp_want:.4f}, stored exponent {got}"
        near = min(own.get(k, [9.0]), key=lambda v: abs(v - a))
        line += f", nearest growth_flow rate {near:.6f}"
        good &= abs(near - a) < 1e-5
        ok &= verdict(good, line)
    return ok


def main():
    what = [a for a in sys.argv[1:] if not a.startswith("--")]
    fns = dict(wave=wave, ricci=ricci_vv, orders=orders, flow=flow_law, files=files, gas=gas)
    todo = list(fns) if what == ["all"] else what
    if not todo or any(w not in fns for w in todo):
        print(__doc__)
        return 2
    ok = True
    for w in todo:
        print(f"== {w}")
        ok &= bool(fns[w]())
    print("kink_formula:", "passed" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
