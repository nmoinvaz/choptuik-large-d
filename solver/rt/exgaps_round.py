"""Proved margin for the float64 arithmetic of cone_tail.py (every value there is an upper bound, and no operation rounds upward).

    python3 exgaps_round.py [--mutate=NAME]      NAME in up, cumsum, exact32, const, lowprec; exits 1 on a miss

The claim of cone_tail.py is that each stored float is at least the exact value of the formula that makes it, from the stored
operands. It holds when the relative error of the unscaled result is below the factor UP - 1 = 1e-9, because every formula is
a chain of nonnegative operations and monotone in its operands. This program shows the margin in four parts.

A. One evaluation of B-bar (`Bbar.__call__`, the real code, on the real grid of cells) is run on a class `Tr` that carries, beside
   each value, a bound e of its relative error, |computed - exact| <= e exact, from the operations' rules for nonnegative operands
   (u = 2^-53): product e1 + e2 + e1 e2 + u, quotient (1 + e1)(1 + u)/(1 - e2) - 1, sum max(e1, e2) + u, prefix sum of i terms
   max e + gamma_i, prefix product of i factors, 1 - ab with ab < 1/2. It refuses subtraction of two tracked values. Required:
   the largest e of the outputs + 2u < 0.99 (UP - 1). The inputs' e (cell weights, powers of the cell ends) are taken from B.
B. The same code in exact rational arithmetic (Fractions) on a small grid, against float64 and against float32: the float64 error is
   below its tracked bound, and the float32 error is not below the float64 bound (the comparison can fail).
C. The scalars of `run` (h, sbar, g1, eps, fac, em) against mpmath at 60 digits: each is on the side that makes the bound larger.
D. The cell weights and powers of the grid `Bbar.grid` builds, against exact values, on the grids of the first steps of `run`.

E. The library functions of `run` and `edge` (exp, expm1, log1p, cosh, log, sqrt) on 3000 arguments of their ranges, against mpmath: the
   largest relative error is below 1e-14, the smallest margin the code puts on one of them; and the T_n that
   cone_defect.Shells rounds to floats (the recurrence of its midpoints at precision 200) against the closed form in balls.

Mutations (each must exit 1): up (UP = 1 + 1e-12), cumsum (the prefix sums of 10**8 terms), exact32 (part B run in float32 against the
float64 bound), const (h without its factor 1 + 1e-14). Needs python-flint (the schedule's ball check runs once, about 1 min).
"""
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cone_tail as ct  # noqa: E402
from cone_defect import ETA, H, PROFILE, SC  # noqa: E402

MUT = None
for a in sys.argv[1:]:
    if a.startswith("--mutate="):
        MUT = a.split("=", 1)[1]

U = 2.0 ** -53
PAD = 1 + 1e-6
if MUT == "up":
    ct.UP = 1 + 1e-12
bad = []
W_ERR = [2 * U, 5 * U, 12 * U]
P_ERR = [2 * U, 4 * U, 6 * U]


def gamma(i):
    i = np.asarray(i, float)
    return i * U / (1 - i * U)


class Tr:
    """Nonnegative float64 array v with a relative error bound e of the same shape. Constants are exact."""
    __array_ufunc__ = None

    def __init__(self, v, e):
        self.v = np.asarray(v, float)
        self.e = np.broadcast_to(np.asarray(e, float), self.v.shape).copy()

    @staticmethod
    def of(o):
        return o if isinstance(o, Tr) else Tr(o, 0.0)

    def __mul__(a, b):
        b = Tr.of(b)
        return Tr(a.v * b.v, (a.e + b.e + a.e * b.e + U) * PAD)

    __rmul__ = __mul__

    def __add__(a, b):
        b = Tr.of(b)
        assert (a.v >= 0).all() and (b.v >= 0).all()
        return Tr(a.v + b.v, (np.maximum(a.e, b.e) + U) * PAD)

    __radd__ = __add__

    def __truediv__(a, b):
        b = Tr.of(b)
        assert (b.e < 0.5).all()
        return Tr(a.v / b.v, ((1 + a.e) * (1 + U) / (1 - b.e) - 1) * PAD)

    def __rtruediv__(a, b):
        return Tr.of(b) / a

    def __rsub__(a, b):
        assert b == 1 and (a.v < 0.5).all(), "1 - ab needs ab < 1/2"
        return Tr(1 - a.v, (a.e * 0.5 / 0.5 + U) * PAD)

    def __sub__(a, b):
        raise AssertionError("a difference of tracked values")

    def __lt__(a, b):
        return a.v < b

    def cumsum(a, axis=None, **kw):
        n = np.arange(1, a.v.shape[axis] + 1) * (10 ** 5 if MUT == "cumsum" else 1)
        sh = [1] * a.v.ndim
        sh[axis] = -1
        return Tr(np.cumsum(a.v, axis=axis), (np.maximum.accumulate(a.e, axis=axis) + gamma(n - 1).reshape(sh) + U) * PAD)

    def cumprod(a, axis=None, **kw):
        n = np.arange(1, a.v.shape[axis] + 1)
        sh = [1] * a.v.ndim
        sh[axis] = -1
        lg = np.cumsum(np.log1p(a.e), axis=axis) + (n - 1).reshape(sh) * np.log1p(U)
        return Tr(np.cumprod(a.v, axis=axis), np.expm1(lg) * PAD)

    def all(a):
        return True


def stack(ts):
    return Tr(np.array([t.v for t in ts]), np.array([t.e for t in ts]))


def maxacc(t, axis):
    return Tr(np.maximum.accumulate(t.v, axis=axis), np.maximum.accumulate(t.e, axis=axis))


def part_A():
    """The real Bbar.__call__ with its operators replaced by their tracked versions (the methods are the code's own)."""
    dl = real_grids(1)[0]
    assert len(dl) > 1000
    cells = len(dl)
    rng = np.random.default_rng(3)
    ms = 4
    prof = rng.uniform(0.01, 0.2, size=(1, len(PROFILE), 40))
    xi = np.arange(1, 41) * 0.025
    B = ct.Bbar(prof, xi, 1.05)
    B.grid(dl)
    B.at(0)
    Bt = ct.Bbar(prof, xi, 1.05)
    Bt.c = B.c
    X = B.x
    Bt.w = [Tr(w, e) for w, e in zip(B.w, W_ERR)]
    Bt.pw = [Tr(p, e) for p, e in zip(B.pw, P_ERR)]
    Bt.x = X
    P = rng.uniform(1e-3, 1.0, size=(2, cells, ms))
    P = np.maximum.accumulate(P, axis=1)

    nq, nw = ct.terms(Bt.c, P[0], P[1], Bt.A, Bt.volterra, lambda f: 1.05 * np.cumsum(Bt.w[0] * f, axis=0), 1)
    out = maxacc(stack([nq, nw]), 1)
    e = float(out.e.max())
    print(f"A. {cells} cells, {ms} columns: relative error bound of one B-bar evaluation {e:.2e}; UP - 1 = {ct.UP - 1:.1e}")
    if not e + 2 * U < 0.99 * (ct.UP - 1):
        bad.append(f"A: the rounding of one evaluation, {e:.2e}, is not below the factor UP - 1 = {ct.UP - 1:.1e}")
    return e


class Stop(Exception):
    pass


_sched = {}


def schedule(T, **kw):
    if T not in _sched:
        _sched[T] = ORIG_SCHEDULE(T, **kw)
    return _sched[T]


ORIG_SCHEDULE = ct.schedule
ct.schedule = schedule
T_CERT, STEPS = 1.3044723718250892, 11200


def real_grids(n):
    """The cell grids (1 - x at the right ends) of the first n steps of `ct.run` on zero profiles of the certified size."""
    got, grid = [], ct.Bbar.grid

    def rec(self, dl):
        got.append(dl.copy())
        if len(got) > n:
            raise Stop
        grid(self, dl)

    ct.Bbar.grid = rec
    try:
        ct.run(np.zeros((STEPS // 10, len(PROFILE), 40)), np.arange(1, 41) * 0.025, T_CERT, [400], log=False)
    except Stop:
        pass
    finally:
        ct.Bbar.grid = grid
    return got[:n]


def exact_call(dl, prof, xi, P, dt):
    """Bbar.__call__ (its own grid method) on Fractions (object arrays), or in the float type dt."""
    conv = (lambda a: np.vectorize(Fraction, otypes=[object])(a)) if dt is Fraction else (lambda a: np.asarray(a, dt))
    B = ct.Bbar(conv(prof), xi, Fraction(105, 100) if dt is Fraction else dt(1.05))
    B.grid(conv(dl))
    B.at(0)
    return B(conv(P))


def part_B(eA):
    rng = np.random.default_rng(5)
    dl = np.r_[1 - np.linspace(0.02, 0.98, 47), 0.0]
    xi = np.arange(1, 41) * 0.025
    prof = rng.uniform(0.01, 0.2, size=(1, len(PROFILE), 40))
    P = np.maximum.accumulate(rng.uniform(1e-3, 1.0, size=(2, len(dl), 3)), axis=1)
    up_, ct.UP = ct.UP, 1
    try:
        ex = exact_call(dl, prof, xi, P, Fraction)
        f64 = exact_call(dl, prof, xi, P, np.float64)
        f32 = exact_call(dl, prof, xi, P, np.float32)
    finally:
        ct.UP = up_
    rel = lambda a: max(float(abs(Fraction(float(v)) - q) / q) for v, q in zip(np.ravel(a), np.ravel(ex)) if q != 0)
    r64, r32 = rel(f64), rel(f32)
    print(f"B. {len(dl)} cells, exact against float64: {r64:.2e}; against float32: {r32:.2e}; tracked float64 bound {eA:.2e}")
    if MUT == "exact32":
        r64 = r32
    if not r64 <= eA:
        bad.append(f"B: the float64 error {r64:.2e} exceeds the tracked bound {eA:.2e}")
    if not r32 > eA:
        bad.append(f"B: float32 is not seen: error {r32:.2e}, bound {eA:.2e}")


def part_C():
    import mpmath as mp
    mp.mp.dps = 60
    T, steps = 1.3044723718250892, 11200
    eta0 = ct.schedule(T)
    mpT = mp.mpf(T)
    h_true = mpT / steps
    hf = T / steps * (1 + (1e-14 if MUT != "const" else 0))
    cosh = mp.cosh
    s_true = mp.mpf(SC.numerator) / SC.denominator + mp.mpf(H.numerator) / H.denominator * cosh(mp.mpf(ETA.numerator) / ETA.denominator)
    sb = float(ct.up(ct.arb(SC.numerator) / SC.denominator + ct.arb(H.numerator) / H.denominator * (ct.arb(ETA.numerator) / ETA.denominator).cosh())) * (1 + 1e-14)
    g1_true = 1 / (mp.mpf(SC.numerator) / SC.denominator + mp.mpf(H.numerator) / H.denominator * cosh(mp.mpf(eta0)))
    g1 = 1 / (float(SC) + float(H) * np.cosh(eta0)) * (1 + 1e-14)
    e_true = (1 - mp.exp(-h_true)) * g1_true
    eps = -np.expm1(-hf) * g1 * (1 + 1e-14)
    fac = (1 + 1e-14) / (1 - eps)
    em = np.exp(-hf) * (1 + 1e-14)
    rows = [("h (step length, at least T/steps)", mp.mpf(hf), h_true, +1), ("sbar", mp.mpf(sb), s_true, +1),
            ("g1", mp.mpf(g1), g1_true, +1), ("eps", mp.mpf(eps), e_true, +1), ("fac", mp.mpf(fac), 1 / (1 - e_true), +1),
            ("em (at least exp(-tau))", mp.mpf(em), mp.exp(-h_true), +1)]
    print("C. scalars of run (float against 60 digits; margin is relative, positive on the safe side)")
    for name, f, t, sgn in rows:
        m = float((f - t) / t * sgn)
        print(f"   {name:36s} margin {m:+.2e}")
        if not m > 5e-15:
            bad.append(f"C: {name} is not above its exact value by the margin 5e-15 (the code's own is 1e-14)")


def part_D():
    worst_w, worst_p = [0.0] * 3, [0.0] * 3
    for dl in real_grids(61)[::20]:
        Bx = ct.Bbar(np.zeros((1, 23, 40)), np.arange(1, 41) * 0.025, 1.0)
        Bx.grid(dl)
        dF = np.vectorize(Fraction, otypes=[object])(dl)
        x = 1 - dF
        d = np.empty_like(dF)
        d[1:] = dF[:-1] - dF[1:]
        d[0] = x[0]
        assert all(Fraction(float(a)) == b for a, b in zip(dl[:-1] - dl[1:], dF[:-1] - dF[1:])), "a difference of dl is not exact"
        x0 = np.r_[Fraction(0), x[:-1]]
        ex = [d, d * (x + x0) / 2, d * (x * x + x * x0 + x0 * x0) / 3]
        for k in range(3):
            worst_w[k] = max(worst_w[k], max(float(abs(Fraction(float(a)) - b) / b) for a, b in zip(Bx.w[k][:, 0], ex[k]) if b != 0))
            worst_p[k] = max(worst_p[k], max(float(abs(Fraction(float(a)) - b ** (k + 1)) / b ** (k + 1))
                                             for a, b in zip(Bx.pw[k][:, 0], x) if b != 0))
    f = lambda v: " ".join(f"{a / U:.1f}u" for a in v)
    print(f"D. cell weights (k = 0, 1, 2) {f(worst_w)} and powers of the ends {f(worst_p)} against the exact values of the same float dl; "
          f"assumed in A: {f(W_ERR)} and {f(P_ERR)}")
    for k in range(3):
        if not worst_w[k] <= W_ERR[k] or not worst_p[k] <= P_ERR[k]:
            bad.append(f"D: a weight or power of order {k} has an error above what part A assumes")


def part_E():
    import mpmath as mp
    from flint import acb, arb as farb
    mp.mp.dps = 40
    rng = np.random.default_rng(11)
    worst, at = 0.0, None
    eps_h = -np.expm1(-1.1648e-4)
    cases = [("exp", np.exp, mp.exp, rng.uniform(-100, 0, 3000)), ("expm1", np.expm1, mp.expm1, -rng.uniform(1e-5, 2e-4, 3000)),
             ("log1p", np.log1p, mp.log1p, -rng.uniform(1e-5, 2e-3, 3000)), ("cosh", np.cosh, mp.cosh, rng.uniform(0.08, 0.23, 3000)),
             ("log", np.log, mp.log, rng.uniform(1.0001, 3.0, 3000)), ("sqrt", np.sqrt, mp.sqrt, rng.uniform(1e-4, 9.0, 3000))]
    for name, f, g, xs in cases:
        w = max(float(abs((mp.mpf(float(f(x))) - g(mp.mpf(float(x)))) / g(mp.mpf(float(x))))) for x in xs)
        if w > worst:
            worst, at = w, name
    print(f"E. library functions: largest relative error {worst:.2e} ({at}); the code's smallest margin on one is 1e-14")
    if not worst < 1e-14:
        bad.append(f"E: {at} has relative error {worst:.2e}")
    ctx_prec, ct.ctx.prec = ct.ctx.prec, (60 if MUT == "lowprec" else 200)
    N = 560
    sc, h = farb(SC.numerator) / SC.denominator, farb(H.numerator) / H.denominator
    eta = farb(ETA.numerator) / ETA.denominator
    dev = 0.0
    for x in (0.025, 0.5, 0.75, 1.0):
        for j in range(0, 1200, 50):
            th = farb.pi() * (2 * j + 1) / 2400
            s = acb((sc + h * eta.cosh() * th.cos()) * x, h * eta.sinh() * th.sin() * x)
            t = (s - sc) / h
            T0, T1 = acb(1), t
            ac = t.acosh()
            for n in range(2, N + 1):
                T0, T1 = T1, 2 * t * T1 - T0
                if n % 7 == 0 or n == N:
                    ex = (n * ac).cosh()
                    d = abs(acb(T1.real.mid(), T1.imag.mid()) - ex) / abs(ex)
                    dev = max(dev, float(d.upper()))
    ct.ctx.prec = ctx_prec
    print(f"   T_n by the recurrence at precision 200 (midpoints, as Shells rounds them) against cosh(n acosh t) in balls, "
          f"n <= {N}: relative difference {dev:.1e}")
    if not dev < 1e-20:
        bad.append(f"E: the recurrence's T_n differ from the closed form by {dev:.1e}")


e = part_A()
part_B(e)
part_D()
part_C()
part_E()
for b in bad:
    print("  ", b)
print("FAIL" if bad else "PASS")
sys.exit(1 if bad else 0)
