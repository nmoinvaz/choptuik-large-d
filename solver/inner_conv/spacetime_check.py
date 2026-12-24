#!/usr/bin/env python3
"""spacetime_check.py: sympy checks for proof/A_all_spacetime.md (#361): what a solution (Y, Z, E, c, omega) of the equations of
proof/A_all.md section 1 says about the D = n + 2 Einstein-scalar equations.

Metric ds^2 = -alpha^2 dt^2 + a^2 dr^2 + r^2 dOmega_n^2, alpha = c a, a^2 = b = 1 + e1 u E, u = e r^2 / t^2, e = 1/n, e1 = 1/(n-1),
theta = -omega ln(-t), kappa = 2n (G_ab = kappa (d_a phi d_b phi - g_ab (d phi)^2 / 2)), p - m = xi Y, p + m = u Z / sqrt(n), xi = sqrt(u).

  1  covariant: G^t_t, G^r_r, G_tr, G^th_th minus kappa T, each in terms of the reduced equations (brute force n = 2, 3, 4,
     generic alpha, a, phi), the Bianchi identities t and r (every n), the closed formula of G^th_th (n = 2, 3, 4)
  2  the four equations of A_all.md section 1 are the Hamiltonian, slicing, phi_tr and wave equations (every n)
  3  the momentum constraint: d_xi (c xi^(n-1) M) = 0 by the four equations, M its residual (every n)
  4  the formal series of the four equations (any Y_0, omega), put into the metric: every component, in n = 2, 3, 4, 9
  5  cone ODE, the sign of E, the Cartesian form of the metric at the center (n = 2)

    spacetime_check.py [--only=1,2,...] [--mutate=kappa|signM|gth|dict|exponent|series|cone]     exit 1 when a check fails
Uses mpmath at 50 digits in part 4 (no 80-bit longdouble)."""
import sys
import time

import sympy as sp

sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "matter"))
from struct_common import t, r, polar_areal, einstein_diag, einstein_formulas  # noqa: E402

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
mutate, only = kw.get("mutate"), kw.get("only")
assert mutate in (None, "kappa", "signM", "gth", "dict", "exponent", "series", "cone")
parts = set(only.split(",")) if only else {"1", "2", "3", "4", "5"}
ALL = []


def check(label, expr, simp=sp.simplify):
    z = simp(expr)
    ok = z == 0
    ALL.append(ok)
    print(f"  [{'ok' if ok else 'FAIL'}] {label}" + ("" if ok else f": residual {z}"))


K2 = 3 if mutate == "kappa" else 2                     # kappa / n


def rhoof(Phi, Pi, b):
    return (Phi ** 2 + Pi ** 2) / (2 * b)


# ------------------------------------------------------------------------------------------------ 1. covariant
def thth_formula(n, al, a):
    """G^th_th for general n (checked against brute force below, and by the r-Bianchi identity for symbolic n)."""
    k = sp.Rational(1, 3) if mutate == "gth" else sp.Rational(1, 2)
    return (-sp.diff(a, t, 2) / (a * al ** 2) + sp.diff(a, t) * sp.diff(al, t) / (a * al ** 3) + sp.diff(al, r, 2) / (a ** 2 * al)
            - sp.diff(a, r) * sp.diff(al, r) / (a ** 3 * al) + (n - 1) * (sp.diff(al, r) / al - sp.diff(a, r) / a) / (r * a ** 2)
            + (n - 1) * (n - 2) * k / r ** 2 * (1 / a ** 2 - 1))


def part1():
    print("1. covariant components, generic alpha(t,r), a(t,r), phi(t,r)")
    ph = sp.Function("phi")(t, r)
    for n in (2, 3, 4):
        kap = 2 * n
        X, g, al, a, th, nv = polar_areal(n)
        b = a ** 2
        G = einstein_diag(X, g)
        Phi, Pi = sp.diff(ph, r), a * sp.diff(ph, t) / al
        rho = rhoof(Phi, Pi, b)
        H = sp.diff(a, r) / a - K2 * r * b * rho - (n - 1) * (1 - b) / (2 * r)
        S = sp.diff(al, r) / al - K2 * r * b * rho - (n - 1) * (b - 1) / (2 * r)
        M = sp.diff(a, t) / a - 2 * r * sp.diff(ph, t) * sp.diff(ph, r) * (-1 if mutate == "signM" else 1)
        Ett = G[0, 0] / g[0] + kap * rho
        Err = G[1, 1] / g[1] - kap * rho
        Etr = G[0, 1] - kap * sp.diff(ph, t) * sp.diff(ph, r)
        Eth = G[2, 2] / g[2] - kap * (Pi ** 2 - Phi ** 2) / (2 * b)
        sq = al * a * r ** n
        box = (sp.diff(al * r ** n * sp.diff(ph, r) / a, r) - sp.diff(a * r ** n * sp.diff(ph, t) / al, t)) / sq
        check(f"n={n}: E^t_t = -(n/(r b)) H", Ett + n / (r * b) * H)
        check(f"n={n}: E^r_r = (n/(r b)) S", Err - n / (r * b) * S)
        check(f"n={n}: E_tr = (n/r) M", Etr - n / r * M)
        check(f"n={n}: G^th_th = closed formula", G[2, 2] / g[2] - thth_formula(n, al, a))
        Etu = -Etr / al ** 2
        br = (sp.diff(Etu, t) + sp.diff(sq * Err, r) / sq + (sp.diff(al, t) / al + sp.diff(a, t) / a) * Etu
              - sp.diff(al, r) / al * Ett - sp.diff(a, r) / a * Err - n / r * Eth + kap * box * sp.diff(ph, r))
        Ert = Etr / a ** 2
        bt = sp.diff(Ett, t) + sp.diff(a, t) / a * (Ett - Err) + sp.diff(sq * Ert, r) / sq + kap * box * sp.diff(ph, t)
        check(f"n={n}: Bianchi r:  d_t E^t_r + ... - (n/r) E^th_th = -kappa (box phi) phi_r", br)
        check(f"n={n}: Bianchi t:  d_t E^t_t + (a_t/a)(E^t_t - E^r_r) + (alpha a r^n)^-1 d_r(alpha a r^n E^r_t) = -kappa (box phi) phi_t", bt)
    # every n: the same two identities from the closed formulas
    n = sp.Symbol("n", positive=True)
    kap = 2 * n
    al, a = sp.Function("alpha")(t, r), sp.Function("a")(t, r)
    b = a ** 2
    Gtt, Grr, Gtr = einstein_formulas(n, al, a)
    Gthth = thth_formula(n, al, a)
    ph = sp.Function("phi")(t, r)
    Phi, Pi = sp.diff(ph, r), a * sp.diff(ph, t) / al
    rho = rhoof(Phi, Pi, b)
    Ett, Err = Gtt + kap * rho, Grr - kap * rho
    Etr = Gtr - kap * sp.diff(ph, t) * sp.diff(ph, r)
    Eth = Gthth - kap * (Pi ** 2 - Phi ** 2) / (2 * b)
    sq = al * a * r ** n
    box = (sp.diff(al * r ** n * sp.diff(ph, r) / a, r) - sp.diff(a * r ** n * sp.diff(ph, t) / al, t)) / sq
    Etu = -Etr / al ** 2
    br = (sp.diff(Etu, t) + sp.diff(sq * Err, r) / sq + (sp.diff(al, t) / al + sp.diff(a, t) / a) * Etu
          - sp.diff(al, r) / al * Ett - sp.diff(a, r) / a * Err - n / r * Eth + kap * box * sp.diff(ph, r))
    bt = sp.diff(Ett, t) + sp.diff(a, t) / a * (Ett - Err) + sp.diff(sq * Etr / a ** 2, r) / sq + kap * box * sp.diff(ph, t)
    check("symbolic n: Bianchi r (closed formulas of G^t_t, G^r_r, G_tr, G^th_th)", br)
    check("symbolic n: Bianchi t", bt)


# ------------------------------------------------------------------------------------------------ 2, 3. reduced equations
n_ = sp.Symbol("n", positive=True)
w_ = sp.Symbol("omega", positive=True)
xi_ = sp.Symbol("xi", positive=True)
th_ = sp.Symbol("theta", real=True)
e_, e1_ = 1 / n_, 1 / (n_ - 1)
u_ = xi_ ** 2
sn = sp.sqrt(n_)
Yf, Zf, Ef, cf = (sp.Function(k)(xi_, th_) for k in "YZEc")
FIELDS = (Yf, Zf, Ef, cf)


def first_derivatives():
    """d_xi of Y, Z, E, c from the four equations of A_all.md section 1 (xi d_xi = 2T), linear in the derivatives."""
    Y, Z, E, c = FIELDS
    Yx, Zx, Ex = sp.symbols("Yx Zx Ex")
    cx = c * u_ * E / xi_
    cZ_x = cx * Z + c * Zx
    cY_x = cx * Y + c * Yx
    e1_eq = xi_ * Yx + Y + w_ * sp.diff(Y, th_) - ((1 + e_) * c * Z + e_ * xi_ * cZ_x)
    e2_eq = u_ * (xi_ * Zx + 2 * Z + w_ * sp.diff(Z, th_)) - xi_ * cY_x
    P = (Y ** 2 + e_ * u_ * Z ** 2) / 2
    e3_eq = (1 + e1_ * 2) * E + e1_ * xi_ * Ex - P - e1_ * u_ * E * (P - E)
    sol = sp.solve([e1_eq, e2_eq, e3_eq], [Yx, Zx, Ex], dict=True)[0]
    return {Y: sp.simplify(sol[Yx]), Z: sp.simplify(sol[Zx]), E: sp.simplify(sol[Ex]), c: cx}


RULES = None


def reduce_x(expr):
    """Replace every xi-derivative by the right-hand sides (the theta-derivatives stay free)."""
    global RULES
    if RULES is None:
        RULES = first_derivatives()
    for _ in range(8):
        reps = {}
        for d in expr.atoms(sp.Derivative):
            f = d.expr
            if f not in RULES:
                continue
            vc = dict(d.variable_count)
            if xi_ not in vc:
                continue
            kx = vc[xi_]
            kt = vc.get(th_, 0)
            val = RULES[f]
            for _k in range(kx - 1):
                val = sp.diff(val, xi_)
            if kt:
                val = sp.diff(val, th_, kt)
            reps[d] = val
        if not reps:
            return expr
        expr = expr.xreplace(reps)
    raise RuntimeError("xi-derivatives remain")


def hats():
    """p, m, b, A-related quantities as expressions of the fields."""
    Y, Z, E, c = FIELDS
    y, sg = xi_ * Y, u_ * Z
    pm = sg / sn * (1 if mutate != "dict" else sn)               # p + m
    p, m = (y + pm) / 2, (pm - y) / 2
    b = 1 + e1_ * u_ * E
    return p, m, b


def part2():
    print("2. the four equations of A_all.md are Hamiltonian, slicing, phi_tr and wave equations (x = sqrt(n) xi, d_x = d_xi/sqrt(n))")
    Y, Z, E, c = FIELDS
    p, m, b = hats()
    x = sn * xi_
    dx = lambda f: sp.diff(f, xi_) / sn
    Phi, Pi = (p + m) / (2 * x), (p - m) / (2 * x)
    rho = rhoof(Phi, Pi, b)
    # A = sqrt(b): d_x A / A = d_x b / (2 b)
    ham = dx(b) / (2 * b) - (K2 * x * b * rho + (n_ - 1) * (1 - b) / (2 * x))
    slc = dx(c) / c + dx(b) / (2 * b) - (K2 * x * b * rho + (n_ - 1) * (b - 1) / (2 * x))   # alpha = c A: d_x alpha / alpha
    compat = w_ * sp.diff(Phi, th_) + x * dx(Phi) + Phi - dx(c * Pi)
    wave = dx(x ** n_ * c * Phi) / x ** n_ - (w_ * sp.diff(Pi, th_) + x * dx(Pi) + (1 - n_) * Pi + n_ * Pi)  # (omega d_th + x d_x + 1 - n)(x^n Pi)/x^n
    wave = sp.simplify(wave)
    # phi = f_0(theta) + (1/(4 sqrt n)) int_0^u Z du, omega f_0' = Y(0, theta)/(2 sqrt n): f_u = Z/(4 sqrt n), and f_t = c Pi needs
    # omega f_theta = (c Y - u Z)/(2 sqrt n), i.e. (u-derivative) omega Z_theta = 2 d_u (c Y - u Z): the Z equation
    d_u = lambda f: sp.diff(f, xi_) / (2 * xi_)
    fphi = d_u((c * Y - u_ * Z) / (2 * sn)) - w_ * sp.diff(Z, th_) / (4 * sn) * (1 if mutate != "dict" else 2)
    check("scalar field: omega f_theta = (c Y - u Z)/(2 sqrt n) is the Z equation", reduce_x(fphi), lambda z: sp.simplify(sp.together(z)))
    for name, ex in (("Hamiltonian", ham), ("slicing", slc), ("phi_t,r compatibility", compat), ("wave equation", wave)):
        check(name, reduce_x(ex), lambda z: sp.simplify(sp.together(z)))


def part3():
    print("3. the momentum constraint is implied: d_xi (c xi^(n-1) M) = 0 with M = (omega A_th + x A_x)/A - c (p^2 - m^2)/(2 x)")
    Y, Z, E, c = FIELDS
    p, m, b = hats()
    x = sn * xi_
    dx = lambda f: sp.diff(f, xi_) / sn
    sgn = -1 if mutate == "signM" else 1
    M = (w_ * sp.diff(b, th_) + x * dx(b)) / (2 * b) - sgn * c * (p ** 2 - m ** 2) / (2 * x)
    ex = n_ - 1 - (1 if mutate == "exponent" else 0)
    br = sp.diff(c, xi_) * M + c * ex * M / xi_ + c * sp.diff(M, xi_)
    check("(xi c_xi + (n-1) c) M + xi c M_xi = 0", reduce_x(br), lambda z: sp.simplify(sp.together(z)))
    return M


# ------------------------------------------------------------------------------------------------ 4. formal series
def part4():
    import mpmath as mp
    mp.mp.dps = 50
    print("4. formal series of the four equations (Y_0 = a1 cos + a3 cos 3, omega) put into the metric: every component")
    for nn in (2, 3, 4, 9):
        res = series_check(mp, nn)
        for name, (low, size) in res.items():
            ok = low is None
            ALL.append(ok)
            print(f"  [{'ok' if ok else 'FAIL'}] n={nn}: {name}: lowest xi-power with a residual above 1e-35: {low}, largest {float(size):.1e}")


class Ser:
    """sum c_(k,mu) xi^k e^(i mu theta), k <= KMAX."""
    KMAX = 14

    def __init__(s, d=None):
        s.d = d or {}

    @staticmethod
    def const(v):
        return Ser({(0, 0): v})

    def __add__(s, o):
        o = o if isinstance(o, Ser) else Ser.const(o)
        d = dict(s.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return Ser(d)

    __radd__ = __add__

    def __neg__(s):
        return Ser({k: -v for k, v in s.d.items()})

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Ser) else Ser.const(o)))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, Ser):
            return Ser({k: v * o for k, v in s.d.items()})
        d = {}
        for (k1, m1), v1 in s.d.items():
            for (k2, m2), v2 in o.d.items():
                if k1 + k2 <= Ser.KMAX:
                    key = (k1 + k2, m1 + m2)
                    d[key] = d.get(key, 0) + v1 * v2
        return Ser(d)

    __rmul__ = __mul__

    def dxi(s):
        return Ser({(k - 1, m): k * v for (k, m), v in s.d.items() if k})

    def xidxi(s):
        return Ser({(k, m): k * v for (k, m), v in s.d.items() if k})

    def dth(s):
        return Ser({(k, m): 1j * m * v for (k, m), v in s.d.items() if m})

    def shift(s, j):
        return Ser({(k + j, m): v for (k, m), v in s.d.items() if k + j <= Ser.KMAX})

    def part(s, k):
        return Ser({(kk, m): v for (kk, m), v in s.d.items() if kk == k})

    def power(s, f):
        """f(s) for s with no constant term, as a power series given by its coefficient list f."""
        out, pw = Ser.const(f[0]), Ser.const(1)
        for i in range(1, len(f)):
            pw = pw * s
            if not pw.d:
                break
            out = out + pw * f[i]
        return out


def series_check(mp, nn):
    n = mp.mpf(nn)
    e = 1 / n
    e1 = 1 / (n - 1)
    w = mp.mpf("1.37")
    sn = mp.sqrt(n)
    N = 5
    a1, a3 = mp.mpf("0.9"), mp.mpf("-0.3")
    ce = 1 if mutate != "series" else 2                     # e1 doubled in the E equation under the mutation
    # coefficients in u^j: dict j -> Ser-free dict mu -> value ; build as polynomials in theta-harmonics
    Yj, Zj, Ej, cj = {}, {}, {}, {0: {0: mp.mpf(1)}}

    def mulh(A, B):
        d = {}
        for m1, v1 in A.items():
            for m2, v2 in B.items():
                d[m1 + m2] = d.get(m1 + m2, 0) + v1 * v2
        return d

    def addh(*As):
        d = {}
        for A in As:
            for m, v in A.items():
                d[m] = d.get(m, 0) + v
        return d

    def sch(A, s):
        return {m: v * s for m, v in A.items()}

    Yj[0] = {1: a1 / 2, -1: a1 / 2, 3: a3 / 2, -3: a3 / 2}

    def conv(F, G, j):
        """coefficient u^j of F G."""
        out = {}
        for k in range(j + 1):
            if k in F and j - k in G:
                out = addh(out, mulh(F[k], G[j - k]))
        return out

    for j in range(N + 1):
        # Z_j from (2j+1+i mu w) Y_j = (1+e(2j+1)) (cZ)_j
        rhs = {m: v * (2 * j + 1 + 1j * m * w) / (1 + e * (2 * j + 1)) for m, v in Yj[j].items()}
        low = {}
        for k in range(1, j + 1):
            low = addh(low, mulh(cj[k], Zj[j - k]))
        Zj[j] = addh(rhs, sch(low, -1))
        # E_j: (1+e1(2j+2)) E_j = P_j + e1 [E(P-E)]_(j-1)
        Pj = lambda jj: sch(addh(conv(Yj, Yj, jj), sch(conv(Zj, Zj, jj - 1), e) if jj >= 1 else {}), mp.mpf(1) / 2)
        EP = {}
        if j >= 1:
            Pall = {k: Pj(k) for k in range(j)}
            EPm = {k: addh(*[mulh(Ej[i], addh(Pall[k - i], sch(Ej[k - i], -1))) for i in range(k + 1)]) for k in range(j)}
            EP = EPm[j - 1]
        Ej[j] = sch(addh(Pj(j), sch(EP, e1 * ce)), 1 / (1 + e1 * ce * (2 * j + 2)))
        # c_{j+1}: 2 (j+1) c_{j+1} = (cE)_j
        cj[j + 1] = sch(conv(cj, Ej, j), mp.mpf(1) / (2 * (j + 1)))
        # Y_{j+1}: (2j+2+i mu w) Z_j = 2 (j+1) (cY)_{j+1}
        if j < N:
            cy = {m: v * (2 * j + 2 + 1j * m * w) / (2 * (j + 1)) for m, v in Zj[j].items()}
            low = {}
            for k in range(1, j + 2):
                low = addh(low, mulh(cj[k], Yj[j + 1 - k]))
            Yj[j + 1] = addh(cy, sch(low, -1))
    # to Ser in xi
    def toser(F, shift, upto):
        d = {}
        for j, A in F.items():
            if j > upto:
                continue
            for m, v in A.items():
                if 2 * j + shift <= Ser.KMAX:
                    d[(2 * j + shift, m)] = v
        return Ser(d)
    Y, Z, E, c = toser(Yj, 0, N), toser(Zj, 0, N), toser(Ej, 0, N), toser(cj, 0, N)
    xs = Ser({(1, 0): mp.mpf(1)})
    u = xs * xs
    y, sg = xs * Y, u * Z
    pm = sg * (1 / sn)
    p, m = (y + pm) * mp.mpf("0.5"), (pm - y) * mp.mpf("0.5")
    wb = u * E * e1                                          # b - 1
    f_sqrt = [mp.binomial(mp.mpf(1) / 2, i) for i in range(8)]
    A = wb.power(f_sqrt)                                     # sqrt(1 + w)
    def inv(S):                                              # 1/S for S with S(0) = 1
        return (S - 1).power([(-1) ** i for i in range(12)])
    Ainv = inv(A)
    b = A * A
    binv = inv(b)
    alpha = c * A
    alinv = inv(alpha)
    kap2 = 2 * nn
    def divx(S):                                             # S / x, x = sqrt(n) xi
        assert all(k >= 1 for (k, mm) in S.d if abs(S.d[(k, mm)]) > 1e-40), "not divisible"
        return Ser({(k - 1, mm): v / sn for (k, mm), v in S.d.items() if k >= 1})
    x = xs * sn
    Phi, Pi = divx(p + m) * mp.mpf("0.5"), divx(p - m) * mp.mpf("0.5")
    rho = (Phi * Phi + Pi * Pi) * binv * mp.mpf("0.5")
    D = lambda S: S.dth() * w + S.xidxi()                    # omega d_theta + x d_x (x d_x = xi d_xi)
    dxs = lambda S: S.dxi() * (1 / sn)
    # e^tau stripped; Phi, Pi carry e^tau; r = x e^-tau
    ham = dxs(A) * Ainv - (x * b * rho * 2 + divx((1 - b) * ((n - 1) / 2) * 1) )
    slc = dxs(alpha) * alinv - (x * b * rho * 2 + divx((b - 1) * ((n - 1) / 2)))
    mom = (A.dth() * w + A.xidxi()) * Ainv - divx(c * (p * p - m * m)) * mp.mpf("0.5")
    # theta-theta: G^th_th - kappa T^th_th, all terms e^(2 tau)
    a_tt = (D(D(A)) + D(A))                                  # d_t d_t A = e^(2 tau) (D + 1) D A
    al_t, a_t = D(alpha), D(A)
    al_rr, a_r, al_r = dxs(dxs(alpha)), dxs(A), dxs(alpha)
    Gth = (-(a_tt * Ainv * alinv * alinv) + a_t * al_t * Ainv * alinv * alinv * alinv + al_rr * binv * alinv - a_r * al_r * Ainv * binv * alinv
           + divx((al_r * alinv - a_r * Ainv) * binv) * (n - 1) + divx(divx((binv - 1) * ((n - 1) * (n - 2) / 2))))
    Tth = (Pi * Pi - Phi * Phi) * binv * mp.mpf("0.5")
    angular = Gth - Tth * kap2
    # wave: d_x(x^n c Phi) / x^n - (omega d_th + x d_x + 1 - n + n) Pi... done with the n-th power by hand: d_x(c Phi) + n c Phi / x
    wave = dxs(c * Phi) + divx(c * Phi) * n - (Pi.dth() * w + Pi.xidxi() + Pi)
    compat = Phi.dth() * w + Phi.xidxi() + Phi - dxs(c * Pi)
    out = {}
    for name, S in (("Hamiltonian", ham), ("slicing", slc), ("phi_tr compatibility", compat), ("wave", wave), ("momentum constraint", mom),
                    ("angular G^th_th - kappa T^th_th", angular)):
        low, big = None, 0
        for (k, mm), v in sorted(S.d.items()):
            big = max(big, abs(v))
            if abs(v) > 1e-35 and low is None and k <= 2 * N - 2:
                low = k
        out[name] = (low, big)
    return out


# ------------------------------------------------------------------------------------------------ 5. cone, sign, center
def part5():
    print("5. cone ODE, the sign of E, the Cartesian form of the metric at the center")
    tt, rr_ = sp.symbols("tau_ r_", real=True)
    om, cc, xx = sp.symbols("omega c x", positive=True)
    # ingoing null ray dr/dt = -c; t = -exp(-tau), x = r/(-t) = r exp(tau)
    R = sp.Function("R")(tt)
    xt = R * sp.exp(tt)
    dRdt = (sp.diff(R, tt)) / sp.diff(-sp.exp(-tt), tt)            # dr/dt = (dR/dtau) / (dt/dtau)
    sub = sp.solve(sp.Eq(dRdt, -cc * (2 if mutate == "cone" else 1)), sp.diff(R, tt))[0]
    check("past null ray: dx/dtau = x - c", sp.diff(xt, tt).subs(sp.diff(R, tt), sub) - (xt - cc))
    # E equation as a linear ODE: 2 e1 u E_u = P (1 + e1 u E) - E (1 + 2 e1 + e1 u E)
    n = sp.Symbol("n", positive=True)
    e1 = 1 / (n - 1)
    uu, P = sp.symbols("u P", positive=True)
    Ef = sp.Function("E")(uu)
    T = lambda f: uu * sp.diff(f, uu)
    lhs = Ef + e1 * (2 * T(Ef) + 2 * Ef) - (P + e1 * uu * Ef * (P - Ef))
    rhs = 2 * e1 * uu * sp.diff(Ef, uu) - (P * (1 + e1 * uu * Ef) - Ef * (1 + 2 * e1 + e1 * uu * Ef))
    check("E equation = 2 e1 u E_u = P (1 + e1 u E) - E (1 + 2 e1 + e1 u E)", lhs - rhs)
    # Cartesian form, n = 2: g_space = dX^2 + (b - 1) (X.dX)^2 / r^2 is diag(b, r^2, r^2 sin^2) in polar coordinates
    bb = sp.Symbol("b", positive=True)
    rq, a1, a2 = sp.symbols("rq a1 a2", positive=True)
    Xc = sp.Matrix([rq * sp.sin(a1) * sp.cos(a2), rq * sp.sin(a1) * sp.sin(a2), rq * sp.cos(a1)])
    J = Xc.jacobian([rq, a1, a2])
    gs = sp.eye(3) + (bb - 1) * Xc * Xc.T / rq ** 2
    gp = (J.T * gs * J).applyfunc(sp.simplify)
    check("n = 2: pullback of dX^2 + (b-1)(X.dX)^2/r^2 = b dr^2 + r^2 dOmega^2",
          sum(sp.Abs(sp.simplify(gp[i, j] - sp.diag(bb, rq ** 2, rq ** 2 * sp.sin(a1) ** 2)[i, j])) for i in range(3) for j in range(3)))


if "1" in parts:
    part1()
if "2" in parts:
    part2()
if "3" in parts:
    part3()
if "4" in parts:
    part4()
if "5" in parts:
    part5()
print("\nall ok" if all(ALL) else "\nSOME CHECKS FAILED")
sys.exit(0 if all(ALL) else 1)
