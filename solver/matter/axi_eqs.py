"""The twist-free axisymmetric Einstein-scalar equations on outgoing null cones for real n = D - 2 (#1335),
derived from the covariant equations, checked, and compared with the Rust sources of solver/matter/axi_collapse.

    python3 axi_eqs.py check [--mutate=ricci|shear|source|round|warp]   (exit 1 with a FAIL line)
    python3 axi_eqs.py rust BIN [--mutate=shear|laplacian|twist]        (BIN: the built axi_collapse)

Metric (n = 2: Gundlach, Hilditch, Baumgarte, arXiv:2404.15105, in the gauge R = r)

    ds^2 = -2 e^gam du dr - 2 e^gam B du^2
           + r^2 [ e^{2(n-1)F} (dy + S b du)^2 / S + e^{-2F} S dOmega_{n-1}^2 ],   S = 1 - y^2, F = S f,

y = -cos(theta), R_ab = 8 pi psi_a psi_b, box psi = 0.  X = d_u - B d_r - S b d_y is the ingoing null derivative.
The sphere S^{n-1} enters as a warped product over (u, r, y) with warp Phi = r sqrt(S) e^{-F} and fiber dimension
m = n - 1, in which every formula is analytic in m.
"""
import itertools
import random
import subprocess
import sys

import mpmath
import sympy as sp

u, r, y = sp.symbols("u r y")
n = sp.Symbol("n", positive=True)
S = 1 - y**2
X3 = (u, r, y)
gam, B, b, f, psi = [sp.Function(name)(u, r, y) for name in ("gam", "B", "b", "f", "psi")]
F = sp.Function("F")(u, r, y)

MUTATE = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")


def covariant():
    """(E_rr, E_ry, E_yy, E_fib, wave) as jets of gam, B, b, F, psi; E_fib is the orthonormal fiber component."""
    m = n - 1
    G = sp.exp(gam)
    H = 2 * G * B
    F2 = sp.exp(2 * (n - 1) * F)
    g = sp.Matrix([[-H + r**2 * F2 * S * b**2, -G, r**2 * F2 * b], [-G, 0, 0], [r**2 * F2 * b, 0, r**2 * F2 / S]])
    gi = sp.Matrix([[0, -1 / G, 0], [-1 / G, H / G**2, S * b / G], [0, S * b / G, S / (r**2 * F2)]])
    assert (g * gi - sp.eye(3)).applyfunc(sp.simplify) == sp.zeros(3, 3)
    dg = [[[sp.diff(g[i, j], x) for x in X3] for j in range(3)] for i in range(3)]
    low = [[[(dg[d][i][j] + dg[d][j][i] - dg[i][j][d]) / 2 for j in range(3)] for i in range(3)] for d in range(3)]
    Gam = [[[sum(gi[a, d] * low[d][i][j] for d in range(3)) for j in range(3)] for i in range(3)] for a in range(3)]
    Phi = r * sp.sqrt(S) * sp.exp(-F)
    dPhi = [sp.diff(Phi, x) for x in X3]

    def hess(i, j):
        return sp.diff(dPhi[j], X3[i]) - sum(Gam[c][i][j] * dPhi[c] for c in range(3))

    def ricci(i, j):
        out = 0
        for a in range(3):
            out += sp.diff(Gam[a][i][j], X3[a]) - sp.diff(Gam[a][i][a], X3[j])
            for d in range(3):
                out += Gam[a][a][d] * Gam[d][i][j] - Gam[a][j][d] * Gam[d][i][a]
        warp = m * hess(i, j) / Phi
        if MUTATE == "warp" and (i, j) == (1, 1):
            warp = warp * m
        return out - warp

    dpsi = [sp.diff(psi, x) for x in X3]
    E = {}
    E["rr"] = ricci(1, 1) - 8 * sp.pi * dpsi[1] ** 2
    E["ry"] = ricci(1, 2) - 8 * sp.pi * dpsi[1] * dpsi[2]
    E["yy"] = ricci(2, 2) - 8 * sp.pi * dpsi[2] ** 2
    box_phi = sum(gi[i, j] * hess(i, j) for i in range(3) for j in range(3))
    grad2 = sum(gi[i, j] * dPhi[i] * dPhi[j] for i in range(3) for j in range(3))
    E["fib"] = (m - 1) / Phi**2 - box_phi / Phi - (m - 1) * grad2 / Phi**2
    box = 0
    for i, j in itertools.product(range(3), repeat=2):
        box += gi[i, j] * (sp.diff(dpsi[j], X3[i]) - sum(Gam[c][i][j] * dpsi[c] for c in range(3)))
    box += m * sum(gi[i, j] * dPhi[i] * dpsi[j] for i in range(3) for j in range(3)) / Phi
    E["wave"] = box
    return E


# ---------------------------------------------------------------- jets
NAMES = {gam: "gam", B: "B", b: "b", f: "f", psi: "psi", F: "F"}


def jname(base, urs):
    return base + ("_" + urs if urs else "")


def J(base, urs=""):
    return sp.Symbol(jname(base, urs))


def to_jets(expr):
    """Replace functions and their derivatives by symbols, f_ry and the like."""
    rep = {}
    for d in expr.atoms(sp.Derivative):
        base = NAMES[d.expr]
        word = "".join(str(v) * k for v, k in d.variable_count)
        rep[d] = J(base, "".join(sorted(word, key="ury".index)))
    expr = expr.xreplace(rep)
    return expr.xreplace({fn: sp.Symbol(name) for fn, name in NAMES.items()})


def leibniz(word):
    """All splits of the derivative word into two parts, with multiplicity."""
    for mask in itertools.product((0, 1), repeat=len(word)):
        yield "".join(c for c, k in zip(word, mask) if k), "".join(c for c, k in zip(word, mask) if not k)


def f_of_F(word):
    """d_word (S f) in jets of f."""
    out = 0
    for p, q in leibniz(word):
        if set(p) <= {"y"}:
            dS = {0: S, 1: -2 * y, 2: -2}.get(len(p), 0)
            out += dS * J("f", q)
    return out


E_F, E_G = sp.symbols("E_F E_G", positive=True)


def exps(expr):
    """exp(a F + c gam) -> E_F^a E_G^c."""
    def one(e):
        arg = sp.expand(e.args[0])
        a, c = arg.coeff(J("F")), arg.coeff(J("gam"))
        assert sp.simplify(arg - a * J("F") - c * J("gam")) == 0, arg
        return E_F**a * E_G**c

    return expr.replace(lambda e: isinstance(e, sp.exp), one)


def reduce_u(expr):
    """Replace u-derivatives of f and psi by X = d_u - B d_r - S b d_y of them."""
    rep = {}
    for base, X in (("f", "Xf"), ("psi", "Xpsi")):
        rep[J(base, "u")] = J(X) + J("B") * J(base, "r") + S * J("b") * J(base, "y")
        rep[J(base, "ur")] = (J(X, "r") + J("B", "r") * J(base, "r") + J("B") * J(base, "rr")
                              + S * J("b", "r") * J(base, "y") + S * J("b") * J(base, "ry"))
    return expr.xreplace(rep)


def jets():
    E = covariant()
    out = {}
    for key, expr in E.items():
        e = exps(to_jets(expr))
        rep = {}
        for s in e.free_symbols:
            name = s.name
            if name == "F" or name.startswith("F_"):
                word = name[2:] if "_" in name else ""
                rep[s] = f_of_F(word)
        out[key] = e.xreplace(rep)
        out[key] = reduce_u(out[key])
    return out


def linsolve(expr, X):
    a = sp.together(sp.diff(expr, X))
    assert not a.has(X), X
    return -expr.xreplace({X: 0}) / a


def dword(expr, v):
    """Total derivative of a jet expression in v = 'y' (the only one needed)."""
    assert v == "y"
    out = sp.diff(expr, y)
    for s in expr.free_symbols:
        name = s.name
        if name in ("u", "r", "y", "n", "pi"):
            continue
        if name == "E_F":
            out += sp.diff(expr, s) * s * f_of_F("y")
            continue
        if name == "E_G":
            out += sp.diff(expr, s) * s * J("gam", "y")
            continue
        base, _, word = name.partition("_")
        out += sp.diff(expr, s) * J(base, "".join(sorted(word + v, key="ury".index)))
    return out


def tidy(expr):
    num, den = sp.fraction(sp.together(sp.powsimp(expr, deep=True)))
    num = sp.factor_terms(sp.expand(num))
    return sp.powsimp(num / sp.factor(den), deep=True)


def derive(E=None):
    """The hierarchy: each equation solved for its own radial derivative.

    gam_r, b_rr, B_r, Xf_r, Xpsi_r as functions of r-values and y-derivatives only."""
    E = E or jets()
    sol = {}
    sol["gam_r"] = sp.expand(sp.cancel(linsolve(E["rr"], J("gam", "r"))))
    gam_ry = dword(sol["gam_r"], "y")
    eq = E["ry"].xreplace({J("gam", "r"): sol["gam_r"], J("gam", "ry"): gam_ry})
    sol["b_rr"] = tidy(linsolve(eq, J("b", "rr")))
    b_rry = dword(sol["b_rr"], "y")

    def lower(e):
        return e.xreplace({J("gam", "r"): sol["gam_r"], J("gam", "ry"): gam_ry,
                           J("b", "rr"): sol["b_rr"], J("b", "rry"): b_rry})

    gyy = S / (r**2 * E_F ** (2 * (n - 1)))
    trace = lower(gyy * E["yy"] + (n - 1) * E["fib"])
    sol["B_r"] = tidy(linsolve(sp.expand(sp.powsimp(sp.expand(trace), deep=True)), J("B", "r")))
    free = lower((gyy * E["yy"] - E["fib"]))
    free = free.xreplace({J("B", "r"): sol["B_r"]})
    sol["Xf_r"] = tidy(linsolve(sp.expand(sp.powsimp(sp.expand(free), deep=True)), J("Xf", "r")))
    wave = lower(E["wave"]).xreplace({J("B", "r"): sol["B_r"]})
    sol["Xpsi_r"] = tidy(linsolve(sp.expand(sp.powsimp(sp.expand(wave), deep=True)), J("Xpsi", "r")))
    for key, val in sol.items():
        bad = [s for s in val.free_symbols if s.name.endswith("_rr") or "_u" in s.name]
        assert not bad, (key, bad)
    return sol


# ---------------------------------------------------------------- the form that is integrated
def integrands(sol):
    """Sources of D(gam), D(Q_b), D(Q_B), D(Q_f), D(Q_psi), with

    Q_b = r^{n+2} E_F^{2(n-1)} e^{-gam} b_r,  Q_B = r^{n-1} B,  Q_f = r^{n/2} Xf,  Q_psi = r^{n/2} Xpsi."""
    w_b = r ** (n + 2) * E_F ** (2 * (n - 1)) / E_G
    b_r = J("b", "r")
    dlnw = (n + 2) / r + 2 * (n - 1) * f_of_F("r") - sol["gam_r"]
    out = {}
    out["gam"] = sol["gam_r"]
    out["b"] = tidy(w_b * (sol["b_rr"] + dlnw * b_r)) / r**n
    out["B"] = tidy(r ** (n - 1) * (sol["B_r"] + (n - 1) / r * J("B"))) / r ** (n - 2)
    out["f"] = tidy(sol["Xf_r"] + n / (2 * r) * J("Xf"))
    out["psi"] = tidy(sol["Xpsi_r"] + n / (2 * r) * J("Xpsi"))
    return {k: sp.powsimp(v, deep=True) for k, v in out.items()}


# ---------------------------------------------------------------- checks
FAILED = []


def report(label, ok, detail=""):
    print(f"{'ok  ' if ok else 'FAIL'} {label} {detail}", flush=True)
    if not ok:
        FAILED.append(label)


def zero(label, expr, nval=None):
    """expr == 0 identically: the numerator over a common denominator expands to nothing."""
    if nval is not None:
        expr = expr.xreplace({n: nval})
    num = sp.fraction(sp.together(expr))[0]
    num = sp.expand(sp.powsimp(sp.expand(num, power_exp=False), deep=True), power_exp=False)
    num = sp.expand(sp.powsimp(num, deep=True))
    report(label, num == 0, "" if num == 0 else f"({len(sp.Add.make_args(num))} terms left)")


def paper_sources():
    """S_G, S_b, S_R, S_f, S_psi of arXiv:2404.15105 eqs. (SG)-(Spsi) at R = x = r (so D = d_x, R_y = 0, G = e^gam)."""
    G = E_G
    Gx, Gy = G * J("gam", "r"), G * J("gam", "y")
    Gyy = G * (J("gam", "yy") + J("gam", "y") ** 2)
    Gxy = G * (J("gam", "ry") + J("gam", "r") * J("gam", "y"))
    R, Rx, Ry = r, 1, 0
    ff, fx, fy, fyy, fxy = J("f"), J("f", "r"), J("f", "y"), J("f", "yy"), J("f", "ry")
    bb, bx, by, bxy = J("b"), J("b", "r"), J("b", "y"), J("b", "ry")
    px, py, pyy = J("psi", "r"), J("psi", "y"), J("psi", "yy")
    e2m = E_F**-2  # e^{-2 f S}
    e2p = E_F**2
    pi = sp.pi
    out = {}
    out["SG"] = R / Rx * (S**2 * fx**2 + 4 * pi * px**2)
    out["Sb"] = (2 * R**2 * S * fxy - R**2 * Gxy / G + fx * (-4 * R**2 * S**2 * fy + 8 * R**2 * y * (ff * S - 1))
                 + R**2 * Gx * Gy / G**2 + 2 * R * Gy * Rx / G - 16 * pi * R**2 * px * py)
    out["SR"] = (R**2 * S * bxy / 4 - G * S**2 * e2m * fyy / 2 + S * e2m * Gyy / 4 + R**4 * S * bx**2 * e2p / (8 * G)
                 + bx * (-R**2 * y / 2) + R * S * by * Rx - 2 * bb * R * y * Rx
                 + e2m * (fy * (-4 * G * S * y * (ff * S - 1)) + G * S**3 * fy**2 - S * Gy**2 / (8 * G)
                          + Gy * (-S**2 * fy / 2 + ff * S * y - y / 2)
                          + G * (2 * ff * (S * (5 - 4 * ff * (S - 1)) - 4) - 1) / 2 + 2 * pi * G * S * py**2))
    out["Sf"] = (R * bxy / 4 + e2m * Gyy / (4 * R) - 3 * bb * R * y * fx + R**3 * bx**2 * e2p / (8 * G)
                 + bx * (-R * S * fy / 2 - ff * R * y) + by * (R * S * fx / 2 + Rx / 2) - 2 * bb * ff * y * Rx
                 + e2m * (-Gy**2 / (8 * G * R) + 2 * pi * G * py**2 / R))
    out["Spsi"] = (G * S * e2m * pyy / (2 * R) + R * S * by * px / 2 - R * S * bx * py / 2 - bb * R * y * px
                   + e2m * (-G * S**2 * fy / R + G * y * (2 * ff * S - 1) / R + S * Gy / (2 * R)) * py)
    return out


def check():
    E = jets()
    try:
        sol = derive(E)
    except AssertionError as err:
        report("each equation has one radial derivative left to integrate", False, str(err))
        print("FAIL: " + "; ".join(FAILED))
        return 1
    if MUTATE == "ricci":
        sol["B_r"] = sol["B_r"] + J("b", "y") / 7
    src = integrands(sol)
    two = {n: 2}
    print("1. n = 2 against the source terms printed in arXiv:2404.15105")
    P = paper_sources()
    if MUTATE == "source":
        P["Sf"] = P["Sf"] - E_F**-2 * 2 * sp.pi * E_G * J("psi", "y") ** 2 / r
    if MUTATE == "shear":
        P["SG"] = P["SG"] - r * S**2 * J("f", "r") ** 2 / 3
    zero("gam: (ln G)_x = S_G", sol["gam_r"].xreplace(two) - P["SG"])
    # (R^4 e^{2Sf} b_x / G)_x = S_b
    lhs = (r**4 * E_F**2 / E_G) * (sol["b_rr"] + (4 / r + 2 * f_of_F("r") - sol["gam_r"]) * J("b", "r")).xreplace(two)
    Sb = P["Sb"].xreplace({J("gam", "ry"): dword(sol["gam_r"], "y").xreplace(two), J("gam", "r"): sol["gam_r"].xreplace(two)})
    zero("b: (R^4 e^{2Sf} b_x / G)_x = S_b", lhs - Sb, nval=2)
    # (R XiR)_x = S_R with XiR = -B
    XR = -(J("B") + r * sol["B_r"].xreplace(two))
    lower = {J("gam", "r"): sol["gam_r"].xreplace(two), J("gam", "ry"): dword(sol["gam_r"], "y").xreplace(two),
             J("b", "rr"): sol["b_rr"].xreplace(two), J("b", "rry"): dword(sol["b_rr"], "y").xreplace(two)}
    zero("R: (R Xi R)_x = S_R", XR - P["SR"].xreplace(lower), nval=2)
    # (R Xi f)_x = S_f - (Xi R) f_x
    lhs = J("Xf") + r * sol["Xf_r"].xreplace(two)
    zero("f: (R Xi f)_x = S_f - (Xi R) f_x", lhs - (P["Sf"].xreplace(lower) + J("B") * J("f", "r")), nval=2)
    lhs = J("Xpsi") + r * sol["Xpsi_r"].xreplace(two)
    zero("psi: (R Xi psi)_x = S_psi - (Xi R) psi_x", lhs - (P["Spsi"].xreplace(lower) + J("B") * J("psi", "r")), nval=2)

    print("2. l = 0 for every n against the round program (w = B, delta = -gam, phi = sqrt(8 pi / (2 n)) psi)")
    flat = {s: 0 for s in set().union(*[v.free_symbols for v in sol.values()])
            if s.name.split("_")[0] in ("f", "b", "Xf") or (s.name.split("_")[0] in ("gam", "B", "psi", "Xpsi")
                                                            and "_" in s.name and "y" in s.name.split("_")[1])}
    flat[E_F] = 1
    round_ = {k: sp.simplify(v.xreplace(flat)) for k, v in sol.items()}
    c2 = 4 * sp.pi / n
    if MUTATE == "round":
        c2 = 8 * sp.pi / n
    pr, gm, Bs = J("psi", "r"), J("gam"), J("B")
    w = Bs
    g_round = 2 * w * sp.exp(-gm)
    zero("delta_r = -2 r phi_r^2", (-round_["gam_r"] + 2 * r * c2 * pr**2))
    g_r = (n - 1) * (1 - g_round) / r - 2 * r * g_round * c2 * pr**2
    w_r = sp.exp(gm) / 2 * (g_r + g_round * round_["gam_r"])
    zero("g_r = (n-1)(1-g)/r - 2 r g phi_r^2", (w_r - round_["B_r"]).replace(sp.exp(gm), E_G).replace(sp.exp(-gm), 1 / E_G))
    zero("2 Xphi_r + n Xphi / r = n w phi_r / r",
         sp.expand(2 * round_["Xpsi_r"] + n / r * J("Xpsi") - n * w * pr / r))

    print("3. the warped product against the Ricci tensor with explicit sphere angles")
    brute_force()
    print("4. regular form of the sources")
    for k, v in src.items():
        bad = [s for s in v.free_symbols if s.name.endswith("_rr") or "_u" in s.name or s.name.startswith("X") and s.name.endswith("_r")]
        report(f"{k}: no u or second radial derivative", not bad, str(bad or ""))
    print("FAIL: " + "; ".join(FAILED) if FAILED else "all checks passed")
    return 1 if FAILED else 0


def brute_force():
    """Ricci tensor of the full metric on (u, r, y, angles of S^{n-1}) at n = 3, against covariant() at n = 3."""
    a, c = sp.symbols("a c")
    E = covariant_fields()
    for nv in (3,):
        m = nv - 1
        coords = [u, r, y, a, c][: 3 + m]
        g = sp.zeros(3 + m, 3 + m)
        g3, gi3, Phi, fields = E
        sub = {n: nv}
        for i in range(3):
            for j in range(3):
                g[i, j] = g3[i, j].xreplace(sub)
        P2 = Phi.xreplace(sub) ** 2
        sphere = [1, sp.sin(a) ** 2]
        for k in range(m):
            g[3 + k, 3 + k] = P2 * sphere[k]
        gi = sp.zeros(3 + m, 3 + m)
        for i in range(3):
            for j in range(3):
                gi[i, j] = gi3[i, j].xreplace(sub)
        for k in range(m):
            gi[3 + k, 3 + k] = 1 / (P2 * sphere[k])
        D = 3 + m
        dg = [[[sp.diff(g[i, j], x) for x in coords] for j in range(D)] for i in range(D)]
        Gam = [[[sum(gi[a_, d] * (dg[d][i][j] + dg[d][j][i] - dg[i][j][d]) / 2 for d in range(D))
                 for j in range(D)] for i in range(D)] for a_ in range(D)]

        def ric(i, j):
            out = 0
            for k in range(D):
                out += sp.diff(Gam[k][i][j], coords[k]) - sp.diff(Gam[k][i][k], coords[j])
                for d in range(D):
                    out += Gam[k][k][d] * Gam[d][i][j] - Gam[k][j][d] * Gam[d][i][k]
            return out

        W = covariant()
        psi_ = psi
        rng_fn = test_functions()
        pairs = {"rr": (1, 1), "ry": (1, 2), "yy": (2, 2), "fib": (3, 3)}
        point = {u: sp.Rational(3, 7), r: sp.Rational(9, 8), y: sp.Rational(1, 3), a: sp.Rational(5, 7), c: sp.Rational(2, 9)}
        for key, (i, j) in pairs.items():
            full = ric(i, j)
            if key == "fib":
                full = full / g[3, 3]
                warped = W[key]
            else:
                warped = W[key] + 8 * sp.pi * sp.diff(psi_, X3[i]) * sp.diff(psi_, X3[j])
            diff = full - warped.xreplace(sub)
            val = diff.subs(rng_fn).doit()
            v = sp.N(val.subs(point), 40)
            report(f"n = {nv}: R_{key}", abs(v) < 1e-25, f"(difference {float(abs(v)):.1e})")


def covariant_fields():
    G = sp.exp(gam)
    H = 2 * G * B
    F2 = sp.exp(2 * (n - 1) * F)
    g = sp.Matrix([[-H + r**2 * F2 * S * b**2, -G, r**2 * F2 * b], [-G, 0, 0], [r**2 * F2 * b, 0, r**2 * F2 / S]])
    gi = sp.Matrix([[0, -1 / G, 0], [-1 / G, H / G**2, S * b / G], [0, S * b / G, S / (r**2 * F2)]])
    return g, gi, r * sp.sqrt(S) * sp.exp(-F), None


def test_functions():
    q = sp.Rational
    return {
        gam: (u * r**2 + r * y) / 11,
        B: q(1, 2) + (u + r**2 * y) / 13,
        b: (r + u * y * r**2) / 7,
        F: (1 - y**2) * (r**2 * (1 + u) + r * y**2) / 17,
        psi: (u * r + r**2 * y**2 + y) / 5,
    }


JETS = ("f", "f_r", "f_y", "f_ry", "f_yy", "psi_r", "psi_y", "psi_ry", "psi_yy", "gam", "gam_y", "gam_yy",
        "b", "b_r", "b_y", "b_ry", "B")


def rust(binary, seed=1, count=12):
    """The five sources of the Rust program at random points against the derived ones, to 1e-10."""
    src = integrands(derive())
    names = ["gam", "b", "B", "f", "psi"]
    args = [n, r, y] + [sp.Symbol(name) for name in JETS] + [E_F, E_G]
    free = set().union(*[src[k].free_symbols for k in names])
    assert free <= set(args), free - set(args)
    exact = sp.lambdify(args, [src[k] for k in names], "mpmath")
    mpmath.mp.dps = 40
    rng = random.Random(seed)
    lines, points = [], []
    for i in range(count):
        nv = (2.0, 1.8, 1.9, 3.0)[i % 4]
        rv, yv = rng.uniform(0.3, 2.0), rng.uniform(-0.9, 0.9)
        jets_ = [rng.uniform(-0.6, 0.6) for _ in JETS]
        if i >= count - 4:
            jets_[0] *= 1e-3  # the series branch of the f source
        points.append([nv, rv, yv] + jets_)
        lines.append(" ".join(repr(v) for v in points[-1]))
    drop = ["--drop", MUTATE] if MUTATE else []
    out = subprocess.run([binary, "sources"] + drop, input="\n".join(lines) + "\n", capture_output=True, text=True,
                         check=True).stdout.split("\n")
    worst = [0.0] * 5
    for point, line in zip(points, out):
        v = [mpmath.mpf(x) for x in point]
        ef, eg = mpmath.exp((1 - v[2] ** 2) * v[3]), mpmath.exp(v[3 + JETS.index("gam")])
        want = exact(*v, ef, eg)
        for k, got in enumerate(map(float, line.split())):
            worst[k] = max(worst[k], float(abs(got - want[k]) / max(1, abs(want[k]))))
    for k, name in enumerate(names):
        report(f"source {name} of the Rust program", worst[k] < 1e-10, f"(worst relative difference {worst[k]:.1e})")
    print("FAIL: " + "; ".join(FAILED) if FAILED else "all checks passed")
    return 1 if FAILED else 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        sys.exit(check())
    elif cmd == "rust" and len(sys.argv) > 2:
        sys.exit(rust(sys.argv[2]))
    else:
        sys.exit(__doc__)
