"""Phi', an independent majorant system for Lemma B3.7 (proof/B3_borel.md 2.7), M = 1.

Derived term by term in notes/P2_remaining.md 8.1 from the four equations of the outer recursion. Each row of Phi'
is a list of named terms, polynomials in t and the majorants with nonnegative coefficients; the row's value is
their sum. The same code runs on exact Fractions (the certificate check) and on truncated power series in t (the
term audit of review.py), so a dropped or wrong term shows in both.

Variables, in the order of the acyclic dependence at one order:
    b   ~ ||B_{k+1}|| / k!      mu  ~ ||[c(b-1)]_{k+1}|| / k!     g   ~ ||G_k|| / k!     kap ~ ||[cb]_k|| / k!
    s   ~ ||S_k|| / k!          m   ~ ||D_k|| / k!                 q   ~ ||[S Sbar + D Dbar]_k|| / k!
Norm: sum_j |f_j| rho^j of the harmonic +1 coefficient (D, S) or the harmonic 0 one (the others).

Inputs are rounded outward: A, rho and gamma are exact decimals, omega = 2 pi / 1.64389375 is taken from PI_HI,
an upper bound of pi. Every coefficient is nonnegative, so this gives an upper bound of Phi'.
"""

from fractions import Fraction

VARS = ("b", "mu", "g", "kap", "s", "m", "q")

# pi = 3.14159265358979323846264338327950288419716939937510..., rounded up and down at 40 decimals
PI_HI = Fraction("3.1415926535897932384626433832795028841972")
PI_LO = Fraction("3.1415926535897932384626433832795028841971")
DELTA_INF = Fraction("1.64389375")
A_DEFAULT = Fraction("2.72")

MUTATIONS = ("m0", "drop_mu_m")


def params(gauge, rho, A=A_DEFAULT, w=Fraction(1), mutate=""):
    """Exact parameters of Phi' (upper bounds where irrational)."""
    rho = Fraction(rho)
    A = Fraction(A)
    if gauge not in ("centre", "lc"):
        raise ValueError(gauge)
    if gauge == "lc" and rho < 1:
        raise ValueError("the light-cone gauge bound |h(1)| <= ||h|| needs rho >= 1")
    omega_hi = Fraction(w) * 2 * PI_HI / DELTA_INF
    m0 = A * rho
    if mutate == "m0":
        m0 = m0 / 10
    return {
        "rho": rho,
        "omega": omega_hi,
        "gamma": Fraction(1, 2) if gauge == "centre" else Fraction(1),
        "m0": m0,
        "half": Fraction(1, 2),
        "mutate": mutate,
    }


def terms(t, V, P):
    """Named terms of each row of Phi'(t, V). V maps VARS to values of one ring (Fractions or series)."""
    b, mu, g, kap, s, m, q = (V[v] for v in VARS)
    rho, om, gam, half = P["rho"], P["omega"], P["gamma"], P["half"]
    T = {
        "m": [
            ("m.D0", P["m0"] + 0 * t),  # the datum D_0 = -iAx
            ("m.xS", rho * s),  # x S_k, from (x d - 1)^-1 x^2 S' = x S
            ("m.iwxS", half * om * rho * s),  # (x d - 1)^-1 (i w x S_k)
            ("m.UD1", half * mu * m),  # (x d - 1)^-1 [U Delta]_{k+1}
            ("m.UD0", half * t * mu * m),  # (x d - 1)^-1 [U Delta]_k
            ("m.GD", g * m),  # (x d - 1)^-1 sum G_i (x d - 1) D_{k-i}
        ],
        "s": [
            ("s.x2D", 2 * rho * t * m),  # x^2 D'_{k-1}
            ("s.iwxD", om * rho * t * m),  # i w x D_{k-1}
            ("s.xS", 2 * t * s),  # x S'_{k-1}
            ("s.xGS", 2 * t * g * s),  # sum x G_i S'_{k-1-i}
            ("s.CB1", (g + t * b + t * g * b) * s),  # sum_{i>=1} CB_i S_{k-i}
            ("s.CB0", t * kap * s),  # sum_{i>=0} CB_i S_{k-1-i}
        ],
        "b": [
            ("b.Q", t * q),  # Q_{k-1}
            ("b.BQ", t * t * b * q),  # sum B_i Q_{k-1-i}
            ("b.xB", 2 * t * b),  # (1 - x d) B_k
            ("b.BB1", t * b * b),  # [(b-1)^2]_{k+1}
            ("b.BB0", t * t * b * b),  # [(b-1)^2]_k
        ],
        "mu": [
            ("mu.B", b),  # B_{k+1}
            ("mu.GB", g * b),  # sum G_i B_{k+1-i}
        ],
        "g": [
            ("g.U1", gam * mu),  # int U_{k+1}/x with its gauge constant
            ("g.U0", gam * t * mu),  # int U_k/x with its gauge constant
        ],
        "kap": [
            ("kap.1", 1 + 0 * t),
            ("kap.G", g),
            ("kap.B", t * b),
            ("kap.GB", t * g * b),
        ],
        "q": [
            ("q.SS", s * s),
            ("q.DD", m * m),
        ],
    }
    if P["mutate"] == "drop_mu_m":
        T["m"] = [(n, x) for n, x in T["m"] if n not in ("m.UD1", "m.UD0")]
    return T


def phi(t, V, P):
    """Phi'(t, V) as a dict over VARS."""
    out = {}
    for row, lst in terms(t, V, P).items():
        acc = 0
        for _, x in lst:
            acc = acc + x
        out[row] = acc
    return out


def certifies(t, V, P):
    """Exact check Phi'(t, V) <= V componentwise; t and V Fractions. Returns (ok, Phi'(t, V))."""
    t = Fraction(t)
    V = {v: Fraction(V[v]) for v in VARS}
    if t <= 0 or any(V[v] < 0 for v in VARS):
        return False, None
    F = phi(t, V, P)
    return all(F[v] <= V[v] for v in VARS), F


# ---- float side: fixed point, Jacobian, own t1 (the result is always re-checked exactly by certifies) ----

def _mp():
    import mpmath

    return mpmath


def to_mp(P, dps=60):
    mp = _mp()
    mp.mp.dps = dps
    Q = dict(P)
    for k in ("rho", "omega", "gamma", "m0", "half"):
        Q[k] = mp.mpf(P[k].numerator) / P[k].denominator
    return Q


def fixed_point(t, Pm, iters=4000, cap=1e8):
    """Minimal fixed point of V = Phi'(t, V) by iteration from 0, polished by Newton. None if it diverges."""
    mp = _mp()
    t = _tm(t)
    V = {v: mp.mpf(0) for v in VARS}
    for _ in range(iters):
        W = phi(t, V, Pm)
        if any(W[v] > cap for v in VARS):
            return None
        done = all(abs(W[v] - V[v]) <= mp.mpf(10) ** (-mp.mp.dps + 5) * (1 + abs(W[v])) for v in VARS)
        V = W
        if done:
            return V
    # slow near t0: Newton from the iterate, which lies below the minimal fixed point
    for _ in range(80):
        F = phi(t, V, Pm)
        J = jacobian(t, V, Pm)
        n = len(VARS)
        Mx = mp.matrix(n, n)
        rhs = mp.matrix(n, 1)
        for i, vi in enumerate(VARS):
            rhs[i] = F[vi] - V[vi]
            for j in range(n):
                Mx[i, j] = (1 if i == j else 0) - J[i][j]
        try:
            d = mp.lu_solve(Mx, rhs)
        except ZeroDivisionError:
            return None
        V = {vi: V[vi] + d[i] for i, vi in enumerate(VARS)}
        if any(V[v] < 0 or V[v] > cap for v in VARS):
            return None
        if max(abs(d[i]) for i in range(n)) <= mp.mpf(10) ** (-mp.mp.dps + 8) * (1 + max(abs(V[v]) for v in VARS)):
            return V if spectral_radius(jacobian(t, V, Pm)) < 1 else None
    return None


def jacobian(t, V, Pm):
    """d Phi' / d V by central differences (only used to build candidates, never to certify)."""
    mp = _mp()
    h = mp.mpf(10) ** (-(mp.mp.dps // 3))
    J = [[mp.mpf(0)] * len(VARS) for _ in VARS]
    for j, vj in enumerate(VARS):
        Vp = dict(V)
        Vm = dict(V)
        Vp[vj] = V[vj] + h
        Vm[vj] = V[vj] - h
        Fp = phi(t, Vp, Pm)
        Fm = phi(t, Vm, Pm)
        for i, vi in enumerate(VARS):
            J[i][j] = (Fp[vi] - Fm[vi]) / (2 * h)
    return J


def perron(J, iters=4000):
    """Spectral radius and Perron vector of a nonnegative matrix by power iteration on J + I."""
    mp = _mp()
    n = len(J)
    x = [mp.mpf(1)] * n
    lam = mp.mpf(0)
    for _ in range(iters):
        y = [x[i] + sum(J[i][j] * x[j] for j in range(n)) for i in range(n)]
        nrm = max(y)
        y = [yi / nrm for yi in y]
        if max(abs(y[i] - x[i]) for i in range(n)) < mp.mpf(10) ** (-mp.mp.dps + 10):
            x = y
            lam = nrm - 1
            break
        x = y
        lam = nrm - 1
    return lam, x


def spectral_radius(J):
    return perron(J)[0]


def candidate(t, Pexact, dps=60):
    """Try to certify at t: V = V* + delta w for a range of delta. Returns (V as Fractions, Phi') or None."""
    mp = _mp()
    Pm = to_mp(Pexact, dps)
    Vs = fixed_point(t, Pm)
    if Vs is None:
        return None
    J = jacobian(_tm(t), Vs, Pm)
    lam, w = perron(J)
    scale = max(Vs[v] for v in VARS)
    for e in range(14, 0, -1):
        delta = mp.mpf(10) ** (-e) * scale
        Vc = {}
        for i, v in enumerate(VARS):
            x = Vs[v] + delta * (w[i] + mp.mpf(10) ** -6)
            Vc[v] = Fraction(mp.nstr(x, 40, strip_zeros=False, min_fixed=-1, max_fixed=1))
        ok, F = certifies(Fraction(t), Vc, Pexact)
        if ok:
            return Vc, F, lam, Vs
    return None


def float_t0(Pexact, lo=1e-6, hi=0.5, rel=1e-7, dps=40):
    """Largest t with a finite minimal fixed point, by bisection (floating point, no claim)."""
    Pm = to_mp(Pexact, dps)
    if fixed_point(lo, Pm) is None:
        raise RuntimeError("no fixed point at the lower end")
    while fixed_point(hi, Pm) is not None:
        hi *= 2
    while (hi - lo) > rel * hi:
        mid = (lo + hi) / 2
        if fixed_point(mid, Pm) is not None:
            lo = mid
        else:
            hi = mid
    return lo, hi


def largest_certified(Pexact, t0, rel=1e-6):
    """Largest t (to rel) at which candidate() certifies exactly, bisecting below t0. Returns (t, V, Phi')."""
    lo = Fraction(t0) * Fraction(9, 10)
    got = candidate(lo, Pexact)
    while got is None:
        lo = lo * Fraction(9, 10)
        got = candidate(lo, Pexact)
    best = (lo, got)
    hi = Fraction(t0) * (1 + Fraction(rel))
    while (hi - lo) > rel * hi:
        mid = (lo + hi) / 2
        # keep t at 8 significant digits so it prints exactly
        mid = Fraction(f"{float(mid):.8g}")
        if mid <= lo or mid >= hi:
            break
        got = candidate(mid, Pexact)
        if got is not None:
            lo, best = mid, (mid, got)
        else:
            hi = mid
    return best


def _tm(t):
    """mpf from a float, an mpf or a Fraction."""
    mp = _mp()
    if isinstance(t, Fraction):
        return mp.mpf(t.numerator) / t.denominator
    return mp.mpf(t)
