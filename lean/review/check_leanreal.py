#!/usr/bin/env python3
"""#1329 (leanreal, rows 64 to 66): a check of the statements of lean/DSS/NKReal, NKFieldWF, NKCenterData, NKCenters and
NKNodes that shares only the statements with the Lean. Pure Python (complex floats, exact fractions), no numpy, no Lean.

  reflect   F(conj-reflected x) = conj-reflected F(x) for the map F of the note on a truncated algebra, e = 0 and e = 1/198
            (`Fmap_reflP`); the series of a real point is real at real (u, θ) (`conj_evT`, `evT_real`);
  lip       ‖Φ(E) − Φ(E′)‖ ≤ qb ‖E − E′‖ with qb of `NKFieldWF.qb`, from the sup of the norms of W, Z, P, E (`lip_Phi`);
  bop       sup |2(j+1)/(2j+2+iμω)| ≤ 1/(1 − s) for |ω − ω₀| ≤ s ω₀ (`norm_Bop_near`);
  centers   from the stored json files (`w`, exact fractions): the ω gaps of two boxes at the shared end are at most 4e-20,
            3.1e-18, 3.5e-18 and `Σ w_k − Σ|w_k|, k ≥ 1` is at least 1 (`omega_gap12/23/34`, `floor1..4`); the end values of
            `Σ c_k T_k(s)` are `Σ c_k` and `Σ (−1)^k c_k` (`chebPoly_right`, `chebPoly_left`);
  nodes     Ehlich–Zeller `‖p(x)‖ cos(πd/2N) ≤ max_j ‖p(x_j)‖` for polynomials with values in R³ with the ℓ¹ norm
            (`ez_banach`, the hypothesis `EhlichZeller` tested, not proved), and the tail `‖f − p_d‖ ≤ 2Bϱ^{-d}/(ϱ−1)`
            (`tail_bound`) for f = 1/(x − c).

    python3 review/check_leanreal.py                exit 0
    python3 review/check_leanreal.py --mutate=NAME  exit 1, for each NAME in
                                                    refl_omega refl_conj lip_scale bop gap sign ez tail gain riesz bern ezweak szego
"""
import cmath
import json
import math
import random
import sys
from fractions import Fraction
from decimal import Decimal
from pathlib import Path

MUT = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
random.seed(1329)
ROOT = Path(__file__).resolve().parents[2]
fails = []


def check(name, ok, detail=""):
    print(("ok   " if ok else "FAIL ") + name + (" " + detail if detail else ""))
    if not ok:
        fails.append(name)


# ---------------------------------------------------------------- the algebra: a[j][m + M], j <= J, |m| <= M
J, M = 7, 6


def zero():
    return [[0j] * (2 * M + 1) for _ in range(J + 1)]


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def sub(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scal(c, a):
    return [[c * x for x in r] for r in a]


def mul(a, b):
    out = zero()
    for i in range(J + 1):
        for k in range(J + 1 - i):
            for p in range(2 * M + 1):
                x = a[i][p]
                if x == 0:
                    continue
                for q in range(2 * M + 1):
                    m = p + q - M
                    if 0 <= m <= 2 * M and b[k][q] != 0:
                        out[i + k][m] += x * b[k][q]
    return out


def U(a):
    out = zero()
    for j in range(J):
        out[j + 1] = list(a[j])
    return out


def integ(a):
    out = zero()
    for j in range(J):
        out[j + 1] = [x / (j + 1) for x in a[j]]
    return out


def mu(m):
    return m - M


def Bop(w, a):
    out = zero()
    for j in range(J):
        for m in range(2 * M + 1):
            out[j][m] = 2 * (j + 1) / (2 * j + 2 + 1j * mu(m) * w) * a[j + 1][m]
    return out


def Aop(e, w, a):
    out = zero()
    for j in range(J + 1):
        for m in range(2 * M + 1):
            out[j][m] = (1 + e * (2 * j + 1)) / (2 * j + 1 + 1j * mu(m) * w) * a[j][m]
    return out


def Hop(e, a):
    e1 = e / (1 - e)
    return [[x / (1 + e1 * (2 * j + 2)) for x in r] for j, r in enumerate(a)]


def expo(a):
    out, term = zero(), zero()
    out[0][M] = term[0][M] = 1
    for n in range(1, 24):
        term = scal(1 / n, mul(term, a))
        out = add(out, term)
    return out


def fields(e, w, Y, E):
    c = expo(scal(0.5, integ(E)))
    W = mul(c, Y)
    Z = Bop(w, W)
    P = scal(0.5, add(mul(Y, Y), scal(e, U(mul(Z, Z)))))
    return c, W, Z, P


def Phi(e, w, Y, E):
    c, W, Z, P = fields(e, w, Y, E)
    e1 = e / (1 - e)
    return Hop(e, add(P, scal(e1, U(mul(E, sub(P, E))))))


def Efix(e, w, Y):
    E = zero()
    for _ in range(J + 3):
        E = Phi(e, w, Y, E)
    return E


def Fmap(e, w, Y):
    E = Efix(e, w, Y)
    c, W, Z, P = fields(e, w, Y, E)
    return sub(Y, Aop(e, w, mul(c, Z))), Y[0][M + 1] + Y[0][M - 1]


def refl(a, conj=True):
    out = zero()
    for j in range(J + 1):
        for m in range(2 * M + 1):
            x = a[j][2 * M - m]
            out[j][m] = x.conjugate() if (conj and MUT != "refl_conj") else x
    return out


def rand_odd(scale, real=False):
    a = zero()
    for j in range(3):
        for m in range(2 * M + 1):
            if mu(m) % 2 and abs(mu(m)) <= 3:
                a[j][m] = scale * complex(random.uniform(-1, 1), 0 if real else random.uniform(-1, 1))
    return a


def maxdiff(a, b):
    return max(abs(x - y) for r, s in zip(a, b) for x, y in zip(r, s))


def nrm(a, rho=0.9):
    return sum(abs(x) * rho ** j for j, r in enumerate(a) for x in r)


# ---------------------------------------------------------------- reflect
def reflect():
    for e in (0.0, 1 / 198):
        w = complex(random.uniform(1, 3), random.uniform(-0.4, 0.4))
        Y = rand_odd(0.3)
        w2 = w.conjugate() if MUT != "refl_omega" else w
        left = Fmap(e, w2, refl(Y))
        right = Fmap(e, w, Y)
        d1 = maxdiff(left[0], refl(right[0]))
        d2 = abs(left[1] - right[1].conjugate())
        check(f"reflect e={e:.4f}", max(d1, d2) < 1e-9, f"({max(d1, d2):.1e})")
    # a real point: tau Y = Y and w real; its series at real (u, theta) is real
    Y = rand_odd(0.3, real=True)
    Y = add(Y, refl(Y))                      # tau-fixed
    u, th = 0.37, 0.81
    val = sum(Y[j][m] * u ** j * cmath.exp(1j * mu(m) * th) for j in range(J + 1) for m in range(2 * M + 1))
    check("real series is real", abs(val.imag) < 1e-12, f"(im {val.imag:.1e})")
    E = Efix(1 / 198, 2.3, Y)
    check("field of a real point is tau-fixed", maxdiff(E, refl(E)) < 1e-12)


# ---------------------------------------------------------------- lip
def lip():
    rho, e = 0.9, 0.6
    e1 = e / (1 - e)
    worst = 0.0
    for _ in range(40):
        w = random.uniform(1, 3)
        Y = rand_odd(0.5, real=True)
        E1 = scal(0.0, zero())
        eps = 0.05
        def rnd():
            a = zero()
            for j in range(J + 1):
                for m in range(2 * M + 1):
                    a[j][m] = complex(random.uniform(-1, 1), 0)
            s = nrm(a, rho)
            return scal(eps / s * random.uniform(0.2, 1), a)
        E, Ep = rnd(), rnd()
        pts = [E, Ep, E1]
        Wb = max(nrm(fields(e, w, Y, x)[1], rho) for x in pts)
        Zb = max(nrm(fields(e, w, Y, x)[2], rho) for x in pts)
        Pb = max(nrm(fields(e, w, Y, x)[3], rho) for x in pts)
        Eb = max(nrm(x, rho) for x in pts)
        K = max(abs(2 * (j + 1) / (2 * j + 2 + 1j * mu(m) * w)) for j in range(J) for m in range(2 * M + 1)) * rho
        nu = math.exp(rho * eps)
        qb = (1 + e1 * rho * Eb) * (0.5 * e * rho * K * nu * Zb * Wb) + e1 * rho * (Pb + 2 * Eb)
        if MUT == "lip_scale":
            qb *= 1e-3
        d = nrm(sub(E, Ep), rho)
        lhs = nrm(sub(Phi(e, w, Y, E), Phi(e, w, Y, Ep)), rho)
        worst = max(worst, lhs / (qb * d))
    check("lip: Phi is qb-Lipschitz", worst <= 1.0 + 1e-9, f"(largest ratio {worst:.3f})")


# ---------------------------------------------------------------- bop
def bop():
    w0, s = 2.0, 0.3
    top = 0.0
    for _ in range(4000):
        ph = random.uniform(0, 2 * math.pi)
        w = w0 + s * w0 * random.uniform(0.9, 1.0) * cmath.exp(1j * ph)
        for j in (0, 1, 3, 9, 40):
            for m in (1, 3, 7, 15, 31, 63):
                top = max(top, abs(2 * (j + 1) / (2 * j + 2 + 1j * m * w)))
    bound = 1 / (1 - s) if MUT != "bop" else 1 / (1 + s)
    check("bop: |B multiplier| <= 1/(1-s)", top <= bound, f"(sup {top:.4f}, bound {bound:.4f})")


# ---------------------------------------------------------------- centers
def centers():
    data = ROOT / "solver" / "inner_conv" / "data"
    w = [[Fraction(Decimal(s)) for s in json.load(open(data / f"nk_box{i}.json"), parse_float=str, parse_int=str)["w"]]
         for i in (1, 2, 3, 4)]
    at_right = lambda l: sum(l)
    at_left = lambda l: sum((-1) ** k * x for k, x in enumerate(l))
    gaps = [Fraction(4, 10**20), Fraction(31, 10**19), Fraction(35, 10**19)]
    if MUT == "gap":
        gaps = [g / 10 for g in gaps]
    for i, g in enumerate(gaps):
        l2 = at_left(w[i + 1]) if MUT != "sign" else at_right(w[i + 1])
        d = at_right(w[i]) - l2
        check(f"omega gap of boxes {i + 1},{i + 2}", abs(d) <= g, f"({float(d):.3e} vs {float(g):.1e})")
    for i, l in enumerate(w):
        fl = l[0] - sum(abs(x) for x in l[1:])
        check(f"floor of box {i + 1} >= 1", fl >= 1, f"({float(fl):.3f})")

    def T(k, s):
        a, b = 1.0, s
        if k == 0:
            return a
        for _ in range(k - 1):
            a, b = b, 2 * s * b - a
        return b
    ok = all(abs(T(k, 1.0) - 1) < 1e-12 and abs(T(k, -1.0) - (-1) ** k) < 1e-12 for k in range(15))
    check("T_k(+-1) = 1, (-1)^k", ok)
    a, b, e = 0.0, 0.0005, 0.0
    s = (e - (a + b) / 2) / ((b - a) / 2)
    check("s(left end) = -1", abs(s + 1) < 1e-12)


# ---------------------------------------------------------------- nodes
def nodes():
    N, d = 25, 11
    node = lambda j: math.cos((2 * j + 1) / (2 * N) * math.pi)
    fac = math.cos(math.pi * d / (2 * N)) if MUT != "ez" else 1.0

    def T(k, x):
        return math.cos(k * math.acos(max(-1, min(1, x))))
    worst = 0.0
    for trial in range(60):
        a = [[random.gauss(0, 1) for _ in range(3)] for _ in range(d + 1)]
        if trial == 0:
            a = [[1.0 if k == d else 0.0] * 3 for k in range(d + 1)]
        vp = lambda x: [sum(T(k, x) * a[k][i] for k in range(d + 1)) for i in range(3)]
        nr = lambda v: sum(abs(t) for t in v)
        m = max(nr(vp(node(j))) for j in range(N))
        sup = max(nr(vp(-1 + 2 * i / 4000)) for i in range(4001))
        worst = max(worst, sup * fac / m)
    check("ez: ||p(x)|| cos(pi d/2N) <= max_j ||p(x_j)||", worst <= 1.0 + 1e-9, f"(largest ratio {worst:.4f})")
    # the tail of f = 1/(x - c)
    c = 1.8
    rc = c + math.sqrt(c * c - 1)             # the pole's ellipse parameter
    rho = 1.3 * (rc / 1.3) ** 0.25 if False else 2.0
    B = max(1 / abs(0.5 * (rho * cmath.exp(1j * t) + cmath.exp(-1j * t) / rho) - c) for t in [2 * math.pi * i / 4000 for i in range(4000)])
    ak = lambda k: (2 if k else 1) * (-1 / math.sqrt(c * c - 1)) * rc ** (-k)
    worst = 0.0
    for dd in (3, 5, 8):
        eps = 2 * B * rho ** (-dd) / (rho - 1)
        if MUT == "tail":
            eps = 2 * B * rho ** (-dd) / (rho - 1) * 0.01
        sup = max(abs(sum(ak(k) * T(k, x) for k in range(dd + 1, 60))) for x in [-1 + 2 * i / 800 for i in range(801)])
        worst = max(worst, sup / eps)
    check("tail: ||f - p_d|| <= 2 B rho^-d/(rho-1)", worst <= 1.0, f"(largest ratio {worst:.3f})")


def gain():
    top = 0.0
    for w in (0.3, 1.0, 3.8, 17.0, -2.5):
        for j in (0, 1, 2, 5, 30):
            for m in (-200, -31, -7, -1, 0, 1, 2, 9, 64, 500):
                top = max(top, (1 + abs(m)) / abs(2 * j + 1 + 1j * m * w))
        bound = 1 + 1 / abs(w) if MUT != "gain" else 1 / abs(w)
        check(f"gain: (1+|mu|)/|2j+1+i mu w| <= 1 + 1/|w|, w = {w}",
              max((1 + abs(m)) / abs(2 * j + 1 + 1j * m * w) for j in (0, 1, 2, 5, 30) for m in (-200, -31, -7, -1, 0, 1, 2, 9, 64, 500)) <= bound)


def riesz():
    for d in (1, 2, 5, 11):
        a = [random.gauss(0, 1) for _ in range(d + 1)]
        t = lambda th: sum(a[k] * math.cos(k * th) for k in range(d + 1))
        dt = lambda th: -sum(k * a[k] * math.sin(k * th) for k in range(d + 1))
        psi = [(2 * k + 1) * math.pi / (2 * d) for k in range(2 * d)]
        w = [1 / math.sin(p / 2) ** 2 for p in psi]
        sgn = (lambda k: (-1) ** k) if MUT != "riesz" else (lambda k: (-1) ** (k + 1))
        err = max(abs(sum(sgn(k) * w[k] * t(th + psi[k]) for k in range(2 * d)) - 4 * d * dt(th)) for th in (0.0, 0.37, 1.9, 4.4))
        check(f"riesz d={d}", err < 1e-8 * (1 + 4 * d * d), f"({err:.1e}); sum w = {sum(w):.6f} vs {4 * d * d}")
        sup = max(abs(t(2 * math.pi * i / 4000)) for i in range(4000))
        supd = max(abs(dt(2 * math.pi * i / 4000)) for i in range(4000))
        bound = d * sup if MUT != "bern" else d * sup / 2
        check(f"bernstein d={d}", supd <= bound * (1 + 1e-9), f"(sup t' {supd:.3f}, d sup t {bound:.3f})")
    N = 25
    for d in (2, 6, 11):
        worst = 0.0
        for trial in range(30):
            cf = [random.gauss(0, 1) for _ in range(d + 1)]
            if trial == 0:
                cf = [0.0] * d + [1.0]
            p = lambda x: sum(cf[k] * math.cos(k * math.acos(max(-1, min(1, x)))) for k in range(d + 1))
            m = max(abs(p(math.cos((2 * j + 1) * math.pi / (2 * N)))) for j in range(N))
            sup = max(abs(p(-1 + 2 * i / 4000)) for i in range(4001))
            c = 1 - math.pi * d / (2 * N) if MUT != "ezweak" else 1.0
            worst = max(worst, sup * c / m)
        check(f"ez weak d={d}", worst <= 1.0 + 1e-9, f"(largest ratio {worst:.4f})")


def szego():
    for d in (1, 2, 4, 7):
        a = [random.gauss(0, 1) for _ in range(d + 1)]
        t = lambda th: sum(a[k] * math.cos(k * th) for k in range(d + 1))
        dt = lambda th: -sum(k * a[k] * math.sin(k * th) for k in range(d + 1))
        for c in (0.2, 1.0, math.pi / 2, 2.7):
            psi = [(c + k * math.pi) / d for k in range(2 * d)]
            if MUT == "szego":
                g = [math.sin(c) / (4 * d * d * math.sin((c + k * math.pi) / (2 * d)) ** 2) for k in range(2 * d)]
            else:
                g = [math.sin(c) ** 2 / (4 * d * d * math.sin((c + k * math.pi) / (2 * d)) ** 2) for k in range(2 * d)]
            err = max(abs(sum((-1) ** k * g[k] * t(th + psi[k]) for k in range(2 * d)) - (math.cos(c) * t(th) + math.sin(c) / d * dt(th)))
                      for th in (0.0, 0.7, 2.1, 5.0))
            check(f"szego d={d} c={c:.2f}", err < 1e-9 and abs(sum(g) - 1) < 1e-9, f"(err {err:.1e}, sum g {sum(g):.9f})")
        sup = max(abs(t(2 * math.pi * i / 4000)) for i in range(4000))
        worst = max(t(th) ** 2 + (dt(th) / d) ** 2 for th in [2 * math.pi * i / 997 for i in range(997)])
        check(f"van der Corput-Schaake d={d}", worst <= sup ** 2 * (1 + 1e-9), f"({worst:.4f} <= {sup ** 2:.4f})")


reflect()
lip()
gain()
riesz()
szego()
bop()
centers()
nodes()
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("all checks passed")
