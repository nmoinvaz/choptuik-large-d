#!/usr/bin/env python3
"""The 1/n expansion of expand.py, computed in a sparse Laurent-polynomial representation instead of sympy expressions.

Same scheme, equations and normalization as expand.py (read its docstring first): at order k, U_k from E2, Y_k from
(B) by one integration in z, C_k from E1 by one integration, S_{k+1} from (A). Only the arithmetic differs. Every
coefficient of every order is a polynomial in Lz = ln z whose coefficients are Laurent polynomials in z, beta and f
with polynomial dependence on beta', beta'', ... and f', f'', ... (notes/SUPERCRITICAL.md 2.1). Such an expression is
stored as a dict {packed exponent vector: rational coefficient} (python-flint fmpq), so products, d/dz, d/dtau and the
term-by-term antiderivatives are exact and need no rational-function simplification. The integrands z R_B/(2f(z+1)) and
R_1/(2(z+1)) are split as P/(z+1) = L + P(-1)/(z+1) with L a Laurent polynomial; a nonzero P(-1) would give
ln(1+z) (no Lz) or a dilogarithm (with Lz^a, a >= 1), and the script stops and names it, since neither occurred in
expand.py's runs.

Checks inside the run (AssertionError on failure): every antiderivative differentiates back to its integrand, (B) and
E1 hold exactly at every order, S_1 = -(beta + beta')/(f z^2), and no beta or f derivative beyond the truncation
order NDER = 2K + 4 is ever differentiated (expand.py drops those silently; here it would stop).
The series are converted to sympy at the end and printed, analysed and pickled exactly as expand.py does (the printing
code below is expand.py's), to logs/expand_K{K}_zero[_css][_fconst].pkl relative to the working directory, so the
pickles feed formal_check.py, match_check.py and cmp_series.py unchanged.

    python3 expand_fast.py 2 --css          # CSS: its log must equal logs/expand_K2_zero_css.log line for line
    python3 expand_fast.py 1                # general beta(tau), f(tau) at NLO: equals expand_K1_free.pkl at A_1 = B_1 = 0
    python3 expand_fast.py 2 --fconst       # general beta(tau), gauge f = const: the run expand.py did not finish
    python3 expand_fast.py 2                # general beta(tau) and f(tau)
    python3 expand_fast.py 2 --css --mutate=bcoef   # (B)'s x^2 sigma_x term doubled: the CSS comparison must FAIL
Only --norm=zero (A_k = B_k = 0) is implemented. --timing prints the time per order to stderr.
"""
import pickle
import sys
import time
import sympy as sp
from flint import fmpq

args = [a for a in sys.argv[1:] if not a.startswith("--")]
K = int(args[0]) if args else 2
norm = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--norm=")), "zero")
assert norm == "zero", "expand_fast.py implements only --norm=zero"
css = "--css" in sys.argv
fconst = "--fconst" in sys.argv or css
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
timing = "--timing" in sys.argv
NDER = 2 * K + 4
T0 = time.time()


def tlog(msg):
    if timing:
        print(f"[{time.time() - T0:8.1f} s] {msg}", file=sys.stderr, flush=True)


# ---- packed monomials: slot 0 z, 1 Lz, 2 beta, 3 f, 4.. beta^(j) (j = 1..NDER), then f^(j) (j = 1..NDER)
W = 12
BIAS = 1 << (W - 1)
MASK = (1 << W) - 1
NSLOT = 4 + 2 * NDER
SZ, SL, SB, SF = 0, 1, 2, 3
SBD = lambda j: 3 + j                 # beta^(j), j >= 1
SFD = lambda j: 3 + NDER + j          # f^(j), j >= 1
ZERO_KEY = sum(BIAS << (W * i) for i in range(NSLOT))
UNIT = [1 << (W * i) for i in range(NSLOT)]


def key(**e):
    k = ZERO_KEY
    for s, v in e.items():
        k += v * UNIT[int(s[1:])]
    return k


def ex(k, s):
    return ((k >> (W * s)) & MASK) - BIAS


def poly(*terms):
    """poly((coef, {slot: exponent}), ...)"""
    out = {}
    for c, e in terms:
        k = ZERO_KEY + sum(v * UNIT[s] for s, v in e.items())
        out[k] = out.get(k, fmpq(0)) + fmpq(c)
    return {k: v for k, v in out.items() if v != 0}


def add(*ps):
    out = {}
    for p in ps:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v != 0}


def scal(c, p):
    c = fmpq(c)
    return {k: v * c for k, v in p.items()} if c != 0 else {}


def neg(p):
    return {k: -v for k, v in p.items()}


def mul(p, q):
    if len(p) < len(q):
        p, q = q, p
    out = {}
    for k2, v2 in q.items():
        d = k2 - ZERO_KEY
        for k1, v1 in p.items():
            k = k1 + d
            out[k] = out.get(k, 0) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def shift(p, slot, by):
    d = by * UNIT[slot]
    return {k + d: v for k, v in p.items()}


def dz(p):
    """d/dz, with d Lz/dz = 1/z"""
    out = {}
    for k, v in p.items():
        pz, a = ex(k, SZ), ex(k, SL)
        if pz:
            kk = k - UNIT[SZ]
            out[kk] = out.get(kk, 0) + v * pz
        if a:
            kk = k - UNIT[SZ] - UNIT[SL]
            out[kk] = out.get(kk, 0) + v * a
    return {k: v for k, v in out.items() if v != 0}


def Dt(p):
    """d/dtau at fixed z: beta^(j) -> beta^(j+1), and f^(j) -> f^(j+1) unless f is constant"""
    if css:
        return {}
    out = {}
    chains = [(SB, [SBD(j) for j in range(1, NDER + 1)])]
    if not fconst:
        chains.append((SF, [SFD(j) for j in range(1, NDER + 1)]))
    for k, v in p.items():
        for s0, ds in chains:
            e0 = ex(k, s0)
            if e0:
                kk = k - UNIT[s0] + UNIT[ds[0]]
                out[kk] = out.get(kk, 0) + v * e0
            for j, s in enumerate(ds):
                e = ex(k, s)
                if not e:
                    continue
                assert j + 1 < len(ds), "a derivative of order NDER would be differentiated (raise NDER)"
                kk = k - UNIT[s] + UNIT[ds[j + 1]]
                out[kk] = out.get(kk, 0) + v * e
    return {k: v for k, v in out.items() if v != 0}


_Izc = {}


def Iz(kz, a):
    """int z^kz Lz^a dz, as {(z power, Lz power): coefficient}"""
    if (kz, a) in _Izc:
        return _Izc[(kz, a)]
    if kz == -1:
        r = {(0, a + 1): fmpq(1, a + 1)}
    elif a == 0:
        r = {(kz + 1, 0): fmpq(1, kz + 1)}
    else:
        r = {(kz + 1, a): fmpq(1, kz + 1)}
        for kk, v in Iz(kz, a - 1).items():
            r[kk] = r.get(kk, 0) - fmpq(a, kz + 1) * v
    _Izc[(kz, a)] = r
    return r


def integrate(p):
    """antiderivative in z of a Laurent polynomial in z times powers of Lz (no additive constant)"""
    out = {}
    for k, v in p.items():
        pz, a = ex(k, SZ), ex(k, SL)
        base = k - pz * UNIT[SZ] - a * UNIT[SL]
        for (qz, b), c in Iz(pz, a).items():
            kk = base + qz * UNIT[SZ] + b * UNIT[SL]
            out[kk] = out.get(kk, 0) + v * c
    return {k: v for k, v in out.items() if v != 0}


def div_zp1(p):
    """p/(z+1) = L + R/(z+1) with L a Laurent polynomial in z; returns L and asserts R = 0 (R != 0 would give ln(1+z)
    or a dilogarithm after integration)"""
    groups = {}
    for k, v in p.items():
        pz = ex(k, SZ)
        groups.setdefault(k - pz * UNIT[SZ], {})[pz] = v
    out = {}
    for base, cz in groups.items():
        R = sum(((-1) ** (pz % 2)) * v for pz, v in cz.items())
        if R != 0:
            a = ex(base, SL)
            raise NotImplementedError(("dilogarithm" if a else "ln(1+z)") + f": residue at z = -1 of a Lz^{a} term")
        top, bot = max(max(cz), 0), min(min(cz), 0)
        # P = (z+1) L with L = sum_{q=bot}^{top-1} l_q z^q: l_{top-1} = c_top, l_{q-1} = c_q - l_q
        lq = {}
        prev = fmpq(0)
        for q in range(top, bot, -1):
            prev = cz.get(q, 0) - prev
            lq[q - 1] = prev
        assert cz.get(bot, 0) == lq.get(bot, 0), "division by z + 1 left a remainder"
        for q, v in lq.items():
            if v != 0:
                out[base + q * UNIT[SZ]] = v
    return out


def integrate_over_zp1(p):
    """int p/(z+1) dz, checked by differentiation"""
    r = integrate(div_zp1(p))
    assert add(mul(dz(r), ZP1), neg(p)) == {}, "antiderivative check"
    return r


def is_zero(p):
    return len(p) == 0


# ---- the scheme (expand.py's loop, line for line)
ONE = poly((1, {}))
Z = poly((1, {SZ: 1}))
ZP1 = poly((1, {SZ: 1}), (1, {}))
b = poly((1, {SB: 1}))
f = poly((1, {SF: 1}))
inv_z = poly((1, {SZ: -1}))
inv_f = poly((1, {SF: -1}))
bp = {} if css else poly((1, {SBD(1): 1}))
bp_b = mul(bp, poly((1, {SB: -1})))                            # beta'/beta
x2 = poly((1, {SZ: 1, SB: -2}), (1, {SB: -2}))                  # (z+1)/beta^2
N = K + 2
Y = [b] + [{} for _ in range(N - 1)]
C = [f] + [{} for _ in range(N - 1)]
U = [poly((1, {}), (1, {SZ: -1}))] + [{} for _ in range(N - 1)]  # (z+1)/z
S = [{} for _ in range(N + 1)]
P_YY = poly((1, {SZ: 0, SB: -2}), (1, {SZ: -1, SB: -2}))         # (z+1)/(beta^2 z)
P_SS = poly((1, {SZ: 2, SB: -4}), (2, {SZ: 1, SB: -4}), (1, {SB: -4}))   # (z+1)^2/beta^4
ZP1_2 = scal(2, ZP1)
bcoef = 2 if mut == "bcoef" else 1


def mul_ser(a, c, k):
    return add(*[mul(a[i], c[k - i]) for i in range(k + 1) if i < len(a) and k - i < len(c)])


def LA(k):
    Yk = Y[k]
    t = add(neg(mul(Yk, inv_z)), mul(ZP1_2, dz(Yk)), neg(mul(mul(bp_b, ZP1), mul(Yk, inv_z))), Dt(Yk),
            mul(mul(scal(2, bp_b), ZP1), dz(Yk)))
    Sq = [add(scal(2, S[i]), mul(ZP1_2, dz(S[i]))) for i in range(N)]
    return add(t, neg(mul(Z, mul_ser(C, Sq, k))))


def P_ser(k):
    return add(mul(P_YY, mul_ser(Y, Y, k)), mul(P_SS, mul_ser(S, S, k)))


S[1] = mul(LA(0), mul(inv_z, inv_f))
assert is_zero(add(S[1], mul(add(b, bp), poly((1, {SF: -1, SZ: -2}))))), "S_1"
for k in range(1, K + 1):
    tlog(f"order {k}: U_{k}")
    q = [ONE, add(poly((-1, {})), U[0])] + [U[i - 1] for i in range(2, k + 1)]
    PmU = [add(P_ser(j), neg(U[j])) for j in range(k)]
    rhs = add(mul(ZP1_2, dz(U[k - 1])), neg(add(*[mul(q[i], PmU[k - i]) for i in range(1, k + 1)])))
    U[k] = add(P_ser(k), neg(rhs))                               # Y_k = 0 so far; its part is added below
    tlog(f"order {k}: (B)")
    Sq = [add(scal(2, S[i]), mul(ZP1_2, dz(S[i])), Dt(S[i]), mul(mul(scal(2, bp_b), ZP1), dz(S[i]))) for i in range(N)]
    Yq = [add(neg(mul(Y[i], inv_z)), mul(ZP1_2, dz(Y[i]))) for i in range(N)]
    Um1 = [add(U[0], poly((-1, {})))] + U[1:]

    def RB_of():
        return add(scal(bcoef, mul(x2, Sq[k])), neg(mul_ser(C, Yq, k)),
                   neg(add(*[mul(C[i], mul_ser(Um1, Y, k - i)) for i in range(k + 1)])))

    RB = RB_of()
    tlog(f"order {k}: integrate (B), {len(RB)} terms")
    Ik = integrate_over_zp1(mul(mul(Z, RB), scal(fmpq(1, 2), inv_f)))
    Y[k] = mul(Ik, inv_z)
    U[k] = add(U[k], mul(poly((2, {SB: -1}), (2, {SB: -1, SZ: -1})), Y[k]))   # 2(z+1)/(beta z) Y_k
    Yq = [add(neg(mul(Y[i], inv_z)), mul(ZP1_2, dz(Y[i]))) for i in range(N)]
    Um1 = [add(U[0], poly((-1, {})))] + U[1:]
    assert is_zero(RB_of()), f"(B) at order {k}"
    tlog(f"order {k}: E1")
    R1 = add(mul_ser(C, U, k), neg(mul(add(ONE, inv_z), C[k])), neg(mul(ZP1_2, dz(C[k]))))
    C[k] = integrate_over_zp1(scal(fmpq(1, 2), R1))
    assert is_zero(add(mul_ser(C, U, k), neg(mul(add(ONE, inv_z), C[k])), neg(mul(ZP1_2, dz(C[k]))))), f"E1 at order {k}"
    tlog(f"order {k}: (A)")
    qq = [ONE, add(poly((-1, {})), U[0])] + [U[i - 1] for i in range(2, k + 2)]
    CqS = add(*[mul(mul_ser(C, qq, i), S[k + 1 - i]) for i in range(1, k + 1)])
    S[k + 1] = mul(add(LA(k), neg(mul(Z, CqS))), mul(inv_z, inv_f))
    tlog(f"order {k} done: terms Y {len(Y[k])}, C {len(C[k])}, U {len(U[k])}, S_{k + 1} {len(S[k + 1])}")

# ---- to sympy, with expand.py's symbols
z, eps = sp.symbols("z epsilon", positive=True)
Bd = sp.symbols(f"b0:{NDER + 1}")
Fd = sp.symbols(f"f0:{NDER + 1}")
Ad = {k: sp.symbols(f"A{k}_0:{NDER + 1}") for k in range(1, K + 1)}
Cd = {k: sp.symbols(f"B{k}_0:{NDER + 1}") for k in range(1, K + 1)}
Lz, L1 = sp.symbols("Lz L1")
SYM = [z, Lz, Bd[0], Fd[0]] + [Bd[j] for j in range(1, NDER + 1)] + [Fd[j] for j in range(1, NDER + 1)]


def to_sympy(p):
    terms = []
    for k, v in p.items():
        t = sp.Rational(int(v.p), int(v.q))
        for s in range(NSLOT):
            e = ex(k, s)
            if e:
                t *= SYM[s] ** e
        terms.append(t)
    return sp.expand(sp.Add(*terms))


tlog("converting to sympy")
Y = [to_sympy(p) for p in Y]
C = [to_sympy(p) for p in C]
U = [to_sympy(p) for p in U]
S = [to_sympy(p) if p else 0 for p in S]
Y = [e if e != 0 else 0 for e in Y]
C = [e if e != 0 else 0 for e in C]
U = [e if e != 0 else 0 for e in U]
S = [e if e != 0 else 0 for e in S]
tlog("printing")
# ---- printing, analysis and pickle: expand.py's code
for k in range(1, K + 1):
    for name, e in (("Y", Y[k]), ("C", C[k]), ("U", U[k]), ("S", S[k + 1])):
        print(f"order {k}: {name}_{k if name != 'S' else k + 1} = {sp.factor(sp.together(e)) if not e.has(Lz, L1) else sp.collect(e, [Lz, L1])}",
              flush=True)
print("\nlarge z (x -> oo), leading terms:")
w_ = sp.Symbol("v", positive=True)       # v = 1/z
for name, ser in (("Y", Y), ("C", C), ("U", U), ("S", S)):
    for k in range(1, K + 1 + (name == "S")):
        e = ser[k]
        if e == 0:
            continue
        ee = e.subs({Lz: -sp.log(w_), L1: sp.log(1 + w_) - sp.log(w_)}).subs(z, 1 / w_)
        lead = sp.series(sp.expand(ee), w_, 0, 2).removeO()
        print(f"   {name}_{k}: {sp.collect(sp.expand(lead), [sp.log(w_), w_])}")
print("\nsmall z (beta^2 x^2 -> 1), most singular power:")
for name, ser in (("Y", Y), ("C", C), ("U", U), ("S", S)):
    for k in range(0, K + 1 + (name == "S")):
        e = ser[k]
        if e == 0:
            continue
        ee = sp.expand(e.subs({L1: sp.log(1 + z), Lz: sp.log(z)}))
        num, den = sp.fraction(sp.together(ee.subs(sp.log(z), 0).subs(sp.log(1 + z), 0)))
        pw = sp.Poly(den, z).monoms()[-1][0] if den.has(z) else 0
        lowest = sp.Poly(num, z).monoms()[-1][0] if num.has(z) else 0
        print(f"   {name}_{k} ~ z^{lowest - pw}  (+ log z terms: {ee.has(sp.log(z))})")
tag = f"K{K}_{norm}" + ("_css" if css else "") + ("_fconst" if fconst and not css else "") + (f"_mut_{mut}" if mut else "")
with open(f"logs/expand_{tag}.pkl", "wb") as fh:
    pickle.dump({"K": K, "Y": Y, "C": C, "U": U, "S": S, "syms": (z, eps, Bd, Fd, Ad, Cd, Lz, L1)}, fh)
print("saved", f"logs/expand_{tag}.pkl")
tlog("done")
