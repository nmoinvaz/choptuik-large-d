"""Massless scalar collapse on outgoing null cones in D = n + 2 (n real): equations, data and analysis for the Rust
program in null_collapse/.

    python3 near_null.py eqs [--mutate=NAME]       the equations against the covariant ones (sympy, about a minute)

Metric (Garfinkle, PRD 51, 5558 (1995), after Goldwirth and Piran, PRD 36, 3575 (1987)), u = const the outgoing cones,
r the areal radius:
    ds^2 = -g e^{-2 d} du^2 - 2 e^{-d} du dr + r^2 dOmega_n^2,      d(u, 0) = 0,  g(u, 0) = 1,
so u is the proper time at the center. Einstein's equations G_ab = 2 n T_ab (the project's normalization), T_ab = d_a f
d_b f - 1/2 g_ab (d f)^2, are R_ab = 2 n d_a f d_b f. With w = g e^{-d} / 2 (the ingoing null rays are dr/du = -w) and
fdot = f_u - w f_r, the derivative along them:
    d_r     = -2 r f_r^2                                     (R_rr)
    g_r     = (n - 1)(1 - g) / r - 2 r g f_r^2               (R_thth)
    2 fdot_r + n fdot / r = n w f_r / r                      (the wave equation)
    g_u     = 4 r e^d (fdot^2 - w^2 f_r^2)                   (R_uu, given R_ur)
R_ur is then the wave equation times f_r. On a cone the first three are ordinary differential equations in r from the
center, with no boundary condition, so the cone's inner part does not depend on the data outside it.
"""
import sys
import sympy as sp
from struct_common import sphere, report

u, r = sp.symbols("u r", positive=True)
KAPPA = lambda n: 2 * n


def metric_functions():
    g = sp.Function("g")(u, r)
    d = sp.Function("d")(u, r)
    f = sp.Function("f")(u, r)
    return g, d, f


def brute_ricci(n, g, d):
    """R_rr, R_ur, R_uu and R_thth / h_1 of the null metric by brute force."""
    th, h, nv = sphere(n)
    X = [u, r] + list(th)
    D = n + 2
    G = sp.zeros(D, D)
    G[0, 0] = -g * sp.exp(-2 * d)
    G[0, 1] = G[1, 0] = -sp.exp(-d)
    for i in range(n):
        G[2 + i, 2 + i] = r ** 2 * h[i]
    Gi = G.inv()
    Gam = [[[sp.simplify(sum(Gi[a, e] * (sp.diff(G[e, b], X[c]) + sp.diff(G[e, c], X[b]) - sp.diff(G[b, c], X[e]))
                             for e in range(D)) / 2) for c in range(D)] for b in range(D)] for a in range(D)]

    def ric(b, c):
        s = 0
        for a in range(D):
            s += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
            for e in range(D):
                s += Gam[a][a][e] * Gam[e][b][c] - Gam[a][c][e] * Gam[e][b][a]
        return sp.simplify(s)
    return ric(1, 1), ric(0, 1), ric(0, 0), ric(2, 2) / h[0]


def formulas(n, g, d, mutate=None):
    """The general-n Ricci components claimed above (R_ur and R_uu in terms of g_u, d_ru)."""
    dr, gr = sp.diff(d, r), sp.diff(g, r)
    sg = -1 if mutate == "ricci" else 1
    Rrr = -n * dr / r
    Rth = r * g * dr - r * gr - (n - 1) * (g - 1)
    N = (r * g * dr ** 2 - r * g * sp.diff(d, r, 2) + r * sp.exp(d) * sp.diff(d, r, u) - sp.Rational(3, 2) * r * dr * gr
         + r * sp.diff(g, r, 2) / 2 - sg * n * g * dr + n * gr / 2)
    Rur = sp.exp(-d) * N / r
    Ruu = g * sp.exp(-d) * Rur + n * sp.exp(-d) * sp.diff(g, u) / (2 * r)
    return Rrr, Rur, Ruu, Rth


def reduced(n, g, d, f, mutate=None):
    """The reduced equations as substitution rules for d_r, g_r and the derivatives that follow from them."""
    fr = sp.diff(f, r)
    sd = 1 if mutate == "dr" else -1
    dr = sd * 2 * r * fr ** 2
    gr = (n - 1) * (1 - g) / r - 2 * r * g * fr ** 2
    if mutate == "gr":
        gr = (n - 1) * (1 - g) / r + 2 * r * g * fr ** 2
    return dr, gr


def check_eqs(mutate=None):
    res = []

    def ck(label, expr, simp=sp.simplify):
        res.append(report(label, expr, simp))

    g, d, f = metric_functions()
    n = sp.Symbol("n", positive=True)

    print("1. Ricci tensor of the null metric: the general-n formulas against brute force")
    for nn in (2, 3, 4):
        bf = brute_ricci(nn, g, d)
        fm = formulas(nn, g, d, mutate)
        for name, a, b in zip(("R_rr", "R_ur", "R_uu", "R_thth/h"), bf, fm):
            ck(f"n = {nn}: {name}", a - b)

    print("2. The field equation: covariant box against the form used in the program")
    for nn in (2, 3):
        th, h, nv = sphere(nn)
        X = [u, r] + list(th)
        D = nn + 2
        G = sp.zeros(D, D)
        G[0, 0] = -g * sp.exp(-2 * d)
        G[0, 1] = G[1, 0] = -sp.exp(-d)
        for i in range(nn):
            G[2 + i, 2 + i] = r ** 2 * h[i]
        Gi = G.inv()
        sq = sp.exp(-d) * r ** nn * sp.sqrt(sp.prod(h))
        box = sum(sp.diff(sq * Gi[a, b] * sp.diff(f, X[b]), X[a]) for a in range(2) for b in range(2)) / sq
        w = g * sp.exp(-d) / 2
        fd = sp.diff(f, u) - w * sp.diff(f, r)
        sgn = -1 if mutate == "wave" else 1
        mine = sp.exp(d) * (-2 * sp.diff(f, u, r) - nn * sp.diff(f, u) / r
                            + r ** (-nn) * sp.diff(r ** nn * g * sp.exp(-d) * sp.diff(f, r), r))
        ck(f"n = {nn}: box f", box - mine)
        # 2 fdot_r + n fdot / r - n w f_r / r times -e^d is the box
        ode = 2 * sp.diff(fd, r) + nn * fd / r - sgn * nn * w * sp.diff(f, r) / r
        ck(f"n = {nn}: box f = -e^d (2 fdot_r + n fdot / r - n w f_r / r)", box + sp.exp(d) * ode)

    print("3. The reduced equations imply R_ur and R_uu")
    dr, gr = reduced(n, g, d, f, mutate)
    fr = sp.diff(f, r)
    kap = KAPPA(n)
    Rrr, Rur, Ruu, Rth = formulas(n, g, d)

    def sub(e):
        """Replace d_r, g_r and the derivatives of d_r and g_r that appear by the reduced equations."""
        grr = sp.diff(gr, r).subs(sp.Derivative(g, r), gr)
        drr = sp.diff(dr, r)
        dru = sp.diff(dr, u)
        e = e.subs(sp.Derivative(d, r, u), dru).subs(sp.Derivative(d, (r, 2)), drr)
        e = e.subs(sp.Derivative(g, (r, 2)), grr)
        e = e.subs(sp.Derivative(d, r), dr).subs(sp.Derivative(g, r), gr)
        return e

    ck("R_rr = 2 n f_r^2", sub(Rrr) - kap * fr ** 2)
    ck("R_thth / h = 0", sub(Rth))
    w = g * sp.exp(-d) / 2
    wave = (-2 * sp.diff(f, u, r) - n * sp.diff(f, u) / r
            + r ** (-n) * sp.diff(r ** n * g * sp.exp(-d) * fr, r))
    wave = sub(wave.doit())
    e_ur = sub(Rur) - kap * sp.diff(f, u) * fr
    ck("R_ur - 2 n f_u f_r = 2 r f_r (wave operator)", e_ur - 2 * r * fr * wave)
    gu = 4 * r * sp.exp(d) * ((sp.diff(f, u) - w * fr) ** 2 - w ** 2 * fr ** 2)
    e_uu = Ruu - kap * sp.diff(f, u) ** 2
    e_uu = sub(e_uu.subs(sp.Derivative(g, u), gu))
    ck("R_uu - 2 n f_u^2 = 2 w (R_ur - 2 n f_u f_r) once g_u is the program's", e_uu - 2 * w * e_ur)
    return all(res)


if __name__ == "__main__":
    args = sys.argv[1:]
    mut = None
    for a in list(args):
        if a.startswith("--mutate="):
            mut = a.split("=", 1)[1]
            args.remove(a)
    if args[:1] == ["eqs"]:
        ok = check_eqs(mut)
        print("all checks passed" if ok else "CHECK FAILED")
        sys.exit(0 if ok else 1)
    print(__doc__)
    sys.exit(2)
