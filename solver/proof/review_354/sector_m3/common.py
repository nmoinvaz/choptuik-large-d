"""Shared definitions of the M = 3 review of lemma S and lemma 6b0 (issue #354, notes/P2_remaining.md 9).

The truncated M = 3 system in the variables of proof/A_certify.md 4.4 (z = xi^2, D = xi P, S = z Q,
V = Q - (1 + s) P, s_mu = i mu w), derived here from solver/inner_stokes/inner_np.py's Inner.rhs:

    P' = (V + [C1 Q]) / (2z)
    V' = V / (2z^2) + ([C1 Q] + [C1 W]) / (2z^2) + (-(2 + s) Q - (1 + s) W + [[C E] P]) / (2z)
    C' = [C E] / 2

with C1 = C - 1 (1 subtracted from the harmonic 0 only), W = V + [C1 Q], E = [P^2 / 2], and [.] the product projected
onto its result's harmonics: odd |mu| <= 3 for P, V, Q, W, even |nu| <= 4 for C, E, [C E]. [[C E] P] is projected
twice, as inner_np does (its cE = mul(C, E) before mul(cE, D)).

Elements are handled by three algebras with the same operations, so that one definition of each form serves the
interval polynomials of the residual (PolyIV), the majorants (Maj: every scalar replaced by its modulus, subtraction by
addition) and the double-precision values of the audit (Num).
"""

from mpmath import iv, mp, mpf
import numpy as np

PREC = 1024       # hi() and lo() read interval endpoints exactly (iv.prec is at most 256 here); set by use_precision()


def use_precision():
    mp.prec = PREC


def hi(x):
    """the upper endpoint of an iv.mpf, exactly, as an mpf"""
    return mpf(iv.mpf(x)._mpi_[1])


def lo(x):
    return mpf(iv.mpf(x)._mpi_[0])

M = 3
ODD = (-3, -1, 1, 3)
EVEN = (-4, -2, 0, 2, 4)
COMPS = [("p", h) for h in ODD] + [("v", h) for h in ODD] + [("c", h) for h in EVEN]
NC = len(COMPS)
IDX = {c: i for i, c in enumerate(COMPS)}
SIGMA = [IDX[(kind, -h)] for kind, h in COMPS]      # the reflection mu -> -mu
X_HAT = ("2.726475886000", "1.015603095000", "0.144419478488", "0.011087425887")   # lemmas_M_runs/zero_M3.json
W_INF_DEN = "1.64389375"                            # omega_inf = 2 pi / 1.64389375

MUT = set()          # active mutations (review.py --mutate=...)


def c2_factor():
    """the factor of (2 + s) in -(2 + s) Q; 1.1 under --mutate=coef"""
    return 1.1 if "coef" in MUT else 1


# ---------------------------------------------------------------- algebras
class Num:
    """numpy complex arrays (or scalars): values at points t"""
    name = "num"

    def __init__(self, w):
        self.w = w

    def s(self, h):
        return 1j * h * self.w

    def const(self, x):
        return complex(x)

    @staticmethod
    def add(a, b):
        return a + b

    @staticmethod
    def sub(a, b):
        return a - b

    @staticmethod
    def mul(a, b):
        return a * b

    @staticmethod
    def scal(c, a):
        return c * a


class Poly:
    """polynomials in one variable as (lo, [coefficients of x^lo, x^lo+1, ...]); the coefficient type is given"""

    @staticmethod
    def add(a, b):
        if a is None:
            return b
        if b is None:
            return a
        lo = min(a[0], b[0])
        hi = max(a[0] + len(a[1]), b[0] + len(b[1]))
        out = [None] * (hi - lo)
        for p in (a, b):
            for i, x in enumerate(p[1]):
                if x is None:
                    continue
                j = p[0] + i - lo
                out[j] = x if out[j] is None else out[j] + x
        return (lo, out)

    @staticmethod
    def mul(a, b):
        if a is None or b is None:
            return None
        la, lb = len(a[1]), len(b[1])
        out = [None] * (la + lb - 1)
        for i, x in enumerate(a[1]):
            if x is None:
                continue
            for j, y in enumerate(b[1]):
                if y is None:
                    continue
                t = x * y
                out[i + j] = t if out[i + j] is None else out[i + j] + t
        return (a[0] + b[0], out)

    @staticmethod
    def shift(a, n):
        return None if a is None else (a[0] + n, a[1])


class PolyIV(Poly):
    """interval polynomials in z with iv.mpc coefficients"""
    name = "polyiv"

    def __init__(self, w):
        self.w = w          # iv.mpf

    def s(self, h):
        return iv.mpc(0, h * self.w)

    def const(self, x):
        return iv.mpc(x)

    def sub(self, a, b):
        return self.add(a, self.scal(iv.mpc(-1), b))

    @staticmethod
    def scal(c, a):
        if a is None:
            return None
        return (a[0], [None if x is None else c * x for x in a[1]])


class Maj(Poly):
    """majorant polynomials in r = |t|, nonnegative iv.mpf coefficients (their upper ends are the bounds)"""
    name = "maj"

    def __init__(self, w):
        self.w = w          # iv.mpf, real (the parameter box is real)

    def s(self, h):
        return iv.mpc(0, h * self.w)

    def const(self, x):
        return iv.mpc(x)

    def sub(self, a, b):
        return self.add(a, b)

    @staticmethod
    def scal(c, a):
        if a is None:
            return None
        m = abs(c)
        m = iv.mpf(m.b) if hasattr(m, "b") else iv.mpf(m)
        return (a[0], [None if x is None else m * x for x in a[1]])


def vadd(alg, *vs):
    out = {}
    for v in vs:
        for h, x in v.items():
            if x is None:
                continue
            out[h] = x if h not in out else alg.add(out[h], x)
    return out


def vsub(alg, a, b):
    out = dict(a)
    for h, x in b.items():
        if x is None:
            continue
        out[h] = alg.scal(alg.const(-1), x) if h not in out else alg.sub(out[h], x)
    return out


def vscal(alg, coef, v):
    """coef(h) times each harmonic h of v (the scalar of the vector's own harmonic)"""
    return {h: alg.scal(coef(h), x) for h, x in v.items() if x is not None}


def conv(alg, a, b, space):
    """[a b] projected onto space"""
    out = {}
    for h1, x in a.items():
        if x is None:
            continue
        for h2, y in b.items():
            if y is None:
                continue
            h = h1 + h2
            if h not in space:
                continue
            t = alg.mul(x, y)
            if t is None:
                continue
            out[h] = t if h not in out else alg.add(out[h], t)
    return out


def derived(alg, st):
    """Q, E, CE, C1Q, W from P, V, C, C1 (st is a dict with those four vectors)"""
    P, V, C, C1 = st["P"], st["V"], st["C"], st["C1"]
    one_s = lambda h: 1 + alg.s(h)                                              # noqa: E731
    Q = vadd(alg, V, vscal(alg, one_s, P))
    E = vscal(alg, lambda h: alg.const(0.5), conv(alg, P, P, EVEN))
    CE = conv(alg, C, E, EVEN)
    C1Q = conv(alg, C1, Q, ODD)
    W = vadd(alg, V, C1Q)
    st.update(Q=Q, E=E, CE=CE, C1Q=C1Q, W=W)
    return st


def forms(alg, st):
    """the numerator forms: 2z G_p = Np, 2z^2 G_v = Nv2 + z Nv1 (plain: everything but V / (2z^2)), 2 G_c = Nc"""
    derived(alg, st)
    c2 = lambda h: c2_factor() * (2 + alg.s(h))                                 # noqa: E731
    one_s = lambda h: 1 + alg.s(h)                                              # noqa: E731
    Np = vadd(alg, st["V"], st["C1Q"])
    Nv2 = vadd(alg, st["C1Q"], conv(alg, st["C1"], st["W"], ODD))
    Nv1 = vsub(alg, conv(alg, st["CE"], st["P"], ODD),
               vadd(alg, vscal(alg, c2, st["Q"]), vscal(alg, one_s, st["W"])))
    Nc = st["CE"]
    return Np, Nv2, Nv1, Nc


# ---------------------------------------------------------------- the Lipschitz groups
# Each group is a linear map of d = (dp, dv, dc), the derivative of one piece of G at Y_N + eta, written as a
# numerator: the group's integrand is its value divided by 2 t^a. Rows: p and c are slow (integrated from 0 along
# [0, z]), v is fast. 'v_lab' exists in the plain splitting only.

def _dQ(alg, d):
    one_s = lambda h: 1 + alg.s(h)                                              # noqa: E731
    return vadd(alg, d["v"], vscal(alg, one_s, d["p"]))


def _dC1Q(alg, st, d):
    """the derivative of [C1 Q]: [dc Q] + [C1 dQ]"""
    return vadd(alg, conv(alg, d["c"], st["Q"], ODD), conv(alg, st["C1"], _dQ(alg, d), ODD))


def g_p_v(alg, st, d):
    return d["v"]


def g_p_cq(alg, st, d):
    return _dC1Q(alg, st, d)


def g_c_lin(alg, st, d):
    return vadd(alg, conv(alg, d["c"], st["E"], EVEN), conv(alg, st["C"], conv(alg, st["P"], d["p"], EVEN), EVEN))


def g_v_A(alg, st, d):
    return _dC1Q(alg, st, d)


def g_v_B(alg, st, d):
    dW = vadd(alg, d["v"], _dC1Q(alg, st, d))
    return vadd(alg, conv(alg, d["c"], st["W"], ODD), conv(alg, st["C1"], dW, ODD))


def g_v_lab(alg, st, d):
    lab = lambda h: -(c2_factor() * (2 + alg.s(h)) + (1 + alg.s(h)))           # noqa: E731
    return vscal(alg, lab, d["v"])


def g_v_lp(alg, st, d):
    lp = lambda h: -(c2_factor() * (2 + alg.s(h)) * (1 + alg.s(h)))            # noqa: E731
    return vscal(alg, lp, d["p"])


def g_v_wq(alg, st, d):
    m1s = lambda h: -(1 + alg.s(h))                                             # noqa: E731
    return vscal(alg, m1s, _dC1Q(alg, st, d))


def g_v_cep(alg, st, d):
    t1 = conv(alg, conv(alg, d["c"], st["E"], EVEN), st["P"], ODD)
    t2 = conv(alg, conv(alg, st["C"], conv(alg, st["P"], d["p"], EVEN), EVEN), st["P"], ODD)
    t3 = conv(alg, st["CE"], d["p"], ODD)
    return vadd(alg, t1, t2, t3)


GROUPS = [            # (name, row, a, function)
    ("p_v", "p", 1, g_p_v),
    ("p_cq", "p", 1, g_p_cq),
    ("c_lin", "c", 0, g_c_lin),
    ("v_A", "v", 2, g_v_A),
    ("v_B", "v", 2, g_v_B),
    ("v_lab", "v", 1, g_v_lab),
    ("v_lp", "v", 1, g_v_lp),
    ("v_wq", "v", 1, g_v_wq),
    ("v_cep", "v", 1, g_v_cep),
]


def groups_for(splitting):
    gs = [g for g in GROUPS if not (splitting == "diag" and g[0] == "v_lab")]
    return gs


def unit_d(alg, comp, elem):
    """d with one nonzero component comp = (kind, h), equal to elem"""
    d = {"p": {}, "v": {}, "c": {}}
    d[comp[0]][comp[1]] = elem
    return d


def iv_params(h=None, centre=X_HAT):
    """the parameter box x^ +- h (h a decimal string or None for the point), as iv.mpf, and omega"""
    xs = []
    for c in centre:
        x = iv.mpf(c)
        if h is not None:
            x = x + iv.mpf([-iv.mpf(h).b, iv.mpf(h).b])
        xs.append(x)
    w = xs[1] * 2 * iv.pi / iv.mpf(W_INF_DEN)
    return xs, w


def two_F(alg_const, xs):
    """P_0 = 2F: F_{+-1} = -+ i A / 2, F_{+-3} = -+ i B3 / 2 + C3 / 2 (holomorphic in x)"""
    A, B3, C3 = xs[0], xs[2], xs[3]
    I = alg_const(1j)
    return {1: -I * A, -1: I * A, 3: C3 - I * B3, -3: C3 + I * B3}
