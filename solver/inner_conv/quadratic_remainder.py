#!/usr/bin/env python3
"""quadratic_remainder.py: the level-k remainder of the exact difference system, k = 0 to 4 (#361, notes/L6_REMAINDER.md).

Variables (Pi, Psi) = (Y, e x Z), d = d/dx, d* = -(d/dx + n/x), P_k the alternating product of k factors (first applied: d on type S, d* on type V).
    Pi_t + (x d_x + 1) Pi = -d*(c Psi),   Psi_t + (x d_x + 1) Psi = d(c Pi),   c = c_b exp(gamma),   gamma = I(dE),  dE = E - E_b,
    I f = e int_0^x y f dy (so gamma' = e x dE),   dE = H G,  G = P + e1 u E (P - E) - (the same for the background),  P = (Pi^2 + Psi^2)/2.
The perturbation (h, q) = (Pi - Pi_b, Psi - Psi_b) and the nonlocal pieces dE and gamma enter as formal Taylor jets at a point x0 != 0, with exact
rational (sympy ring QQ) arithmetic. The nonlocal pieces are opaque symbols with the two rules of A_all_modes_energy.md 4, so that no derivative is
assumed away: gamma(x0) = g0 is free and gamma' = e x dE (I gains a derivative), and dE has its own free jets e_0, e_1, ... (H keeps the level: it
is not given the gain that it has away from 0). The linear equation is the degree-1 part in (h, q, e_j, g0); the remainder is the degree 2 and 3 parts.
    F^Pi_k = P^S_k (-d*(c Psi) + d*(c_b Psi_b))(x0),   F^Psi_k = P^V_k (d(c Pi) - d(c_b Pi_b))(x0).
Checks (each k, both equations), each able to fail (exit 1):
  1 jets     F^Pi_k contains no jet of dE of order above k, no jet of q above k + 1 and none of h; F^Psi_k the same with h and q exchanged
  1b top     the terms of F_k with k + 1 derivatives of the perturbation are g0^m times the jet, one each in degrees 1, 2, 3: they exist in the quadratic
             and cubic remainder (the perturbation of c times the principal operator), and nothing else carries that jet
  2 symmetry F^Pi_k + c P^V_(k+1) q - (-1)^k (k+1) c_x P^V_k q  has no jet of q of order k or k + 1 (and the same for F^Psi_k with + c P^S_(k+1) h and
             the same c_x term): the top two orders are those of the system with the full c = c_b exp(gamma) in both equations, to degree 3
  3 E level  P^S_j G has no jet of (h, q, dE) of order above j, and the coefficient of the top jet of dE is the multiplier R1 = e1 u (P - 2E) of the
             full solution and that of h is (1 + e1 u E) Pi (j = 0 to 5)
  4 identities  P_l (I f) = P_(l-1) (e x f) (f of type S, as E is) and P_k (H f) = (n - 1) int_0^1 t^(n+k) (P_k f)(t x) dt on polynomials, exactly (l, k <= 5)
  5 rough    with the background Psi_b given a free jet of order k + 1 (the base of the linearization not in F_(k+1)), the degree-1 part of F^Pi_k contains
             that jet times c_b g0 and the degree-2 part times more: reported, and not an error. `--base=rough`
    quadratic_remainder.py [--kmax=4] [--mutate=asym|igain|Ilevel|Rone] [--base=rough]
asym: the Psi equation uses c_b exp(2 gamma) (a non-symmetric top-order term); igain: gamma' = e x dE' (I without its gain); Ilevel: P_l (I f) = P_l (e x f)
in check 4; Rone: R1 = e1 u (P - E) in check 3. Exact rationals; no np.longdouble."""
import itertools
import sys
from fractions import Fraction as Fr

from sympy import QQ
from sympy.polys.rings import ring

KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = KW.get("mutate", "")
KMAX = int(KW.get("kmax", 4))
ROUGH = KW.get("base") == "rough"
assert MUT in ("", "asym", "igain", "Ilevel", "Rone")
BAD = []
DEG = 3


def say(*a): print(*a, flush=True)


def check(name, ok, detail=""):
    if not ok: BAD.append(name)
    say(f"  [{'ok' if ok else 'FAIL'}] {name} {detail}")


NN = QQ(23, 3)                       # n, a rational that is not special
EE = 1 / NN
E1 = 1 / (NN - 1)                    # e/(1 - e)
X0 = QQ(11, 10)
LCG = [3, 7, 5, 11, 2, 13, 9, 4, 8, 6, 12, 10, 14, 15, 16]


def rnd(seed, j):
    """a deterministic rational in (-2, 2), not zero"""
    v = (LCG[(seed * 3 + j * 7) % len(LCG)] * (seed + 3) + j * 5) % 17 + 1
    return QQ(v - 9, 9) + QQ(1, 11 + seed + j)


def build(k):
    L = k + 2                         # orders 0 .. k + 1
    names = [f"h{j}" for j in range(L)] + [f"q{j}" for j in range(L)] + [f"e{j}" for j in range(L)] + ["g0"]
    npert = len(names)
    names += ["Bq", "Bh"]             # free jets of the base (degree 0)
    R, *gens = ring(names, QQ)
    g = dict(zip(names, gens))
    return R, g, npert, L


class Ser:
    pass


def trunc(R, npert, p):
    return R.from_dict({m: c for m, c in p.terms() if sum(m[:npert]) <= DEG}) if p else p


def smul(R, npert, a, b):
    L = min(len(a), len(b))
    out = []
    for m in range(L):
        s = R.zero
        for i in range(m + 1):
            s = s + a[i] * b[m - i]
        out.append(trunc(R, npert, s))
    return out


def sadd(a, b): return [x + y for x, y in zip(a, b)]
def ssub(a, b): return [x - y for x, y in zip(a, b)]
def sscale(a, s): return [x * s for x in a]
def sd(a): return [a[j + 1] * (j + 1) for j in range(len(a) - 1)]


def run_k(k, R, g, npert, L):
    zero = R.zero
    one = R.one
    n, e, e1, x0 = NN, EE, E1, X0
    xs = [R(x0), one] + [zero] * (L - 2)                              # x = x0 + t
    xs = xs[:L]
    invx = [R(QQ((-1) ** j) / x0 ** (j + 1)) for j in range(L)]       # 1/x
    mulr = lambda a, b: smul(R, npert, a, b)

    def dstar(a):
        m = len(a) - 1
        da = sd(a)
        nx = sscale(mulr(a, invx)[:m], n)
        return [-(u + v) for u, v in zip(da, nx)]

    def P(a, typ, kk):
        cur = typ
        for _ in range(kk):
            a = sd(a) if cur == "S" else dstar(a)
            cur = "V" if cur == "S" else "S"
        return a

    def ser(sym, base=None):
        return [g[f"{sym}{j}"] for j in range(L)]

    h, q, de = ser("h"), ser("q"), ser("e")
    # background jets, exact rationals; Pi_b even-type S, Psi_b type V, E_b, c_b from c_b' = e x E_b c_b
    Pib = [R(rnd(1, j)) for j in range(L)]
    Psib = [R(rnd(2, j)) for j in range(L)]
    if ROUGH:
        Psib[k + 1] = g["Bq"]
        Pib[k + 1] = g["Bh"]
    Eb = [R(rnd(3, j)) for j in range(L)]
    cb = [R(QQ(13, 10))] + [zero] * (L - 1)
    for j in range(L - 1):
        rhs = mulr(mulr([R(e)] + [zero] * (L - 1), xs), mulr(Eb, cb))
        cb[j + 1] = rhs[j] * QQ(1, j + 1)

    def integrate(a, c0):
        return [c0] + [a[j] * QQ(1, j + 1) for j in range(len(a))][: L - 1]
    if MUT == "igain":
        dE_use = sd(de) + [zero]                                      # gamma' = e x dE': I without its gain
    else:
        dE_use = de
    gam = integrate(mulr(mulr([R(e)] + [zero] * (L - 1), xs), dE_use), g["g0"])

    def expser(a):
        a2 = mulr(a, a)
        a3 = mulr(a2, a)
        o = [one] + [zero] * (L - 1)
        return sadd(sadd(o, a), sadd(sscale(a2, QQ(1, 2)), sscale(a3, QQ(1, 6))))
    ctot = mulr(cb, expser(gam))
    ctot_psi = mulr(cb, expser(sscale(gam, 2))) if MUT == "asym" else ctot
    Pi, Psi = sadd(Pib, h), sadd(Psib, q)

    UPi = sadd([-v for v in dstar(mulr(ctot, Psi))], dstar(mulr(cb, Psib)))
    UPs = ssub(sd(mulr(ctot_psi, Pi)), sd(mulr(cb, Pib)))
    FPi = P(UPi, "S", k)[0]
    FPs = P(UPs, "V", k)[0]

    names = R.symbols
    idx = {str(s): i for i, s in enumerate(names)}

    def has_order_above(p, sym, order):
        return any(m[idx[f"{sym}{j}"]] for m, _ in p.terms() for j in range(order + 1, L))

    # 1 jets
    ok1 = (not has_order_above(FPi, "e", k)) and (not has_order_above(FPi, "q", k + 1)) and (not any(m[idx[f"h{j}"]] for m, _ in FPi.terms() for j in range(L)))
    ok1 &= (not has_order_above(FPs, "e", k)) and (not has_order_above(FPs, "h", k + 1)) and (not any(m[idx[f"q{j}"]] for m, _ in FPs.terms() for j in range(L)))
    check(f"k = {k}: jets: F^Pi_k and F^Psi_k contain no jet of dE above order {k}, none of h or q above {k + 1} (and none of the other field)", ok1)

    # 2 symmetry
    cx = sd(ctot)
    sgn = (-1) ** k
    tr = lambda p: trunc(R, npert, p)
    predPi = tr(-(ctot[0] * P(q, "V", k + 1)[0]) + sgn * (k + 1) * cx[0] * P(q, "V", k)[0])
    predPs = tr(ctot[0] * P(h, "S", k + 1)[0] + sgn * (k + 1) * cx[0] * P(h, "S", k)[0])
    dPi, dPs = FPi - predPi, FPs - predPs
    for tag, d_, sym in (("Pi", dPi, "q"), ("Psi", dPs, "h")):
        bad = [j for j in (k, k + 1) if j < L and any(m[idx[f"{sym}{j}"]] for m, _ in d_.terms())]
        check(f"k = {k}: symmetry: F^{tag}_k minus the full-c principal and (k+1) c_x terms has no jet of {sym} of order k or k + 1", not bad, f"orders left: {bad}")
    if not ROUGH:
        for tag, p, sym in (("Pi", FPi, "q"), ("Psi", FPs, "h")):
            top = [m for m, _ in p.terms() if m[idx[f"{sym}{k + 1}"]]]
            only = all(sum(m[:npert]) - m[idx[f"{sym}{k + 1}"]] - m[idx["g0"]] == 0 for m in top)
            bydeg = sorted({d_: sum(1 for m in top if sum(m[:npert]) == d_) for d_ in (1, 2, 3)}.items())
            check(f"k = {k}: terms of F^{tag}_k with {sym}_{k + 1} (k + 1 derivatives of the perturbation): only g0^m {sym}_{k + 1}, one in each degree 1, 2, 3", only and bydeg == [(1, 1), (2, 1), (3, 1)], f"{bydeg}")
    nq = sum(1 for _ in FPi.terms()) + sum(1 for _ in FPs.terms())
    deg2 = sum(1 for p in (FPi, FPs) for m, _ in p.terms() if sum(m[:npert]) >= 2)
    say(f"     terms in F^Pi_k and F^Psi_k: {nq}, of degree 2 or 3 in the perturbation: {deg2}")

    # 5 rough base
    if ROUGH:
        for tag, p, sym in (("Pi", FPi, "Bq"), ("Psi", FPs, "Bh")):
            by = {1: 0, 2: 0, 3: 0}
            for m, c in p.terms():
                if m[idx[sym]]:
                    dg = sum(m[:npert])
                    if dg in by: by[dg] += 1
            say(f"     rough base, F^{tag}_k: monomials with the free jet {sym} (order k + 1 of the base), by degree in the perturbation: {by}")
        lin = {m: c for m, c in FPi.terms() if m[idx["Bq"]] and sum(m[:npert]) == 1}
        check(f"k = {k}: rough base: the linearization about a base with P_(k+1) Psi_0 not in L2 contains it (degree 1 coefficient of Bq)", len(lin) > 0)
    return FPi, FPs


def e_level(jmax=5):
    """check 3: P^S_j G in jets; G = P + e1 u E (P - E) - background, P = (Pi^2 + Psi^2)/2, u = e x^2"""
    L = jmax + 2
    names = [f"h{j}" for j in range(L)] + [f"q{j}" for j in range(L)] + [f"e{j}" for j in range(L)]
    R, *gens = ring(names, QQ)
    g = dict(zip(names, gens))
    one, zero = R.one, R.zero
    npert = len(names)
    mulr = lambda a, b: smul(R, npert, a, b)
    n, e, e1, x0 = NN, EE, E1, X0
    xs = ([R(x0), one] + [zero] * L)[:L]
    ser = lambda s: [g[f"{s}{j}"] for j in range(L)]
    h, q, de = ser("h"), ser("q"), ser("e")
    Pib = [R(rnd(1, j)) for j in range(L)]
    Psib = [R(rnd(2, j)) for j in range(L)]
    Eb = [R(rnd(3, j)) for j in range(L)]
    u = sscale(mulr(xs, xs), e)
    Pi, Psi, Et = sadd(Pib, h), sadd(Psib, q), sadd(Eb, de)
    half = QQ(1, 2)
    Pt = sscale(sadd(mulr(Pi, Pi), mulr(Psi, Psi)), half)
    Pb = sscale(sadd(mulr(Pib, Pib), mulr(Psib, Psib)), half)
    Gt = sadd(Pt, sscale(mulr(mulr(u, Et), ssub(Pt, Et)), e1))
    Gb = sadd(Pb, sscale(mulr(mulr(u, Eb), ssub(Pb, Eb)), e1))
    G = ssub(Gt, Gb)

    def dstar(a):
        m = len(a) - 1
        invx = [R(QQ((-1) ** j) / x0 ** (j + 1)) for j in range(len(a))]
        nx = sscale(mulr(a, invx)[:m], n)
        return [-(s + t) for s, t in zip(sd(a), nx)]

    def PS(a, kk):
        cur = "S"
        for _ in range(kk):
            a = sd(a) if cur == "S" else dstar(a)
            cur = "V" if cur == "S" else "S"
        return a
    idx = {str(s): i for i, s in enumerate(R.symbols)}
    for j in range(jmax + 1):
        pj = PS(G, j)[0]
        above = any(m[idx[f"{s}{i}"]] for m, _ in pj.terms() for s in "hqe" for i in range(j + 1, L))
        unit = lambda sym: PS([g[f"{sym}{j}"] if i == j else zero for i in range(L)], j)[0].diff(g[f"{sym}{j}"])
        r1 = e1 * u[0] * (Pt[0] - (Et[0] if MUT == "Rone" else 2 * Et[0]))
        okE = pj.diff(g[f"e{j}"]) - unit("e") * r1 == 0
        okP = pj.diff(g[f"h{j}"]) - unit("h") * (1 + e1 * u[0] * Et[0]) * Pi[0] == 0
        check(f"j = {j}: E level: P^S_j G has no jet of (h, q, dE) above order {j}; the coefficients of e_{j} and h_{j} are R1 = e1 u (P - 2E) and (1 + e1 u E) Pi of the full solution", (not above) and okE and okP)


def identities():
    """check 4, exact, on random polynomials"""
    from sympy import Rational, symbols, integrate, expand, Poly, simplify
    x, t = symbols("x t", positive=True)
    n = Rational(23, 3)
    e = 1 / n

    def d(f): return f.diff(x)
    def ds(f): return -(f.diff(x) + n * f / x)

    def Pk(f, typ, k):
        cur = typ
        for _ in range(k):
            f = d(f) if cur == "S" else ds(f)
            cur = "V" if cur == "S" else "S"
        return expand(f)
    Iop = lambda f: expand(e * integrate(expand(t * f.subs(x, t)), (t, 0, x)))
    Hop = lambda f: expand((n - 1) * integrate(expand(t ** n * f.subs(x, t * x)), (t, 0, 1)))
    ok_i = ok_h = True
    for typ, f in (("S", 3 * x ** 4 - 2 * x ** 2 + 5 + x ** 8 / 7), ("V", x ** 3 - 4 * x + 2 * x ** 7 / 3 + x ** 5)):
        for l in range(1, 6 if typ == "S" else 1):
            lhs = Pk(Iop(f), typ, l)
            if MUT == "Ilevel":
                rhs = Pk(expand(e * x * f), typ, l)                   # wrong: the level does not drop
            else:
                other = "V" if typ == "S" else "S"
                rhs = Pk(expand(e * x * f), other, l - 1)
            ok_i &= expand(lhs - rhs) == 0
        for kk in range(0, 6):
            lhs = Pk(Hop(f), typ, kk)
            rhs = expand((n - 1) * integrate(expand(t ** (n + kk) * Pk(f, typ, kk).subs(x, t * x)), (t, 0, 1)))
            ok_h &= expand(lhs - rhs) == 0
    check("identity: P_l (I f) = P_(l-1) (e x f), l = 1 to 5, f of type S as E is (exact)", ok_i)
    check("identity: P_k (H f) = (n - 1) int_0^1 t^(n+k) (P_k f)(t x) dt, k = 0 to 5, both types (exact)", ok_h)


if __name__ == "__main__":
    say(f"quadratic_remainder.py kmax={KMAX} mutate={MUT or '-'} base={'rough' if ROUGH else 'smooth'}")
    if not ROUGH:
        identities()
        e_level()
    for k in range(KMAX + 1):
        R, g, npert, L = build(k)
        run_k(k, R, g, npert, L)
    say("FAIL " + ", ".join(BAD) if BAD else "ok")
    sys.exit(1 if BAD else 0)
