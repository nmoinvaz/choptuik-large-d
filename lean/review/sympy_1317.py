#!/usr/bin/env python3
"""#1317: the recursion of `DSS/SuperCrit.lean` (Proposition S at every order; proof/FORMAL.md row 26(a)) in exact
sympy, against the series of `solver/supercrit/expand.py`.

(A) The Lean definitions `resE2`, `resB`, `resE1`, `resA'` (the four residuals, left side minus right side, S = X Σ),
    `gv`, `yv`, `uv`, `hv`, `cv`, `sv` (the scalar solve of `solveLin`), `Sig0` and `lev` (the stages) are transcribed
    into sympy. The ring R is the expressions in z, Lz = ln z and the jets b_j = β^(j), f_j, A_k_j, B_k_j with
    ∂ = ∂_z (Lz' = 1/z) and D the chain b_j -> b_(j+1); I is the term-by-term antiderivative with no constant
    (`sp.integrate` of each z^k Lz^a, checked by ∂ (I g) = g). The recursion forms each order from the lower orders
    only: the order-k part of the four residuals at stage k - 1 gives Y_k, U_k, C_k, Σ_k.
(B) The orders are compared with the pickled series of expand.py (data only: Y_k, C_k, U_k, S_(k+1) = Σ_k; the pickle's
    Lz, b_j, f_j, A_k_j, B_k_j are the same symbols). The Lean file shares with expand.py only the text of (A), (B), E1,
    E2 (`resA` etc. are written from its docstring).
(C) The public equations (with S, ε-multiplied where n appears, written as in the Lean `IsSol`) are evaluated on the
    built series: every order up to the truncation vanishes (existence, `exists_sol`).
(D) Order 0: Σ_0 = S_1 = -(b + b')/(f z^2) (`sig1`), and that the order-0 residuals vanish.
Runs (from lean/, ~/venv/bin/python):
    review/sympy_1317.py css       K = 2, A_k = B_k = 0, β and f constant, against logs/expand_K2_zero_css.pkl
    review/sympy_1317.py free      K = 1, general β(τ), f(τ), A_1, B_1 free, against logs/expand_K1_free.pkl
    review/sympy_1317.py general   K = 2, general β(τ), f(τ), A_k = B_k = 0, against logs/expand_K2_zero.pkl
Each prints ok/FAIL lines and exits 0 only when all are ok. Mutations, each of which must exit 1:
    --mutate=no_fbr2   gv without f β r_2          --mutate=usign    U_k = 2 p1 β Y_k + r_2
    --mutate=no_half   gv, hv without the 1/2      --mutate=no_c     Σ_k without the z C_k Σ_0 term
    --mutate=no_q1     (A)'s Y-part without the (β'/β)(z+1)/z term
    --mutate=bx2       x2 = (z+1)/β instead of (z+1)/β²
"""
import os
import pickle
import sys
import time

import sympy as sp

args = [a for a in sys.argv[1:] if not a.startswith("--")]
mode = args[0] if args else "css"
mut = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), None)
K, css, free = {"css": (2, True, False), "free": (1, False, True), "general": (2, False, False)}[mode]
PICKLE = {"css": "expand_K2_zero_css.pkl", "free": "expand_K1_free.pkl", "general": "expand_K2_zero.pkl"}[mode]
SUPERCRIT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "solver", "supercrit")

z, Lz = sp.symbols("z Lz")
NDER = 2 * K + 4
bj = sp.symbols(f"b0:{NDER + 1}")
fj = sp.symbols(f"f0:{NDER + 1}")
Aj = {k: sp.symbols(f"A{k}_0:{NDER + 1}") for k in range(1, K + 1)}
Bj = {k: sp.symbols(f"B{k}_0:{NDER + 1}") for k in range(1, K + 1)}
chains = ([] if css else [bj, fj]) + (list(Aj.values()) + list(Bj.values()) if free else [])
b, f = bj[0], fj[0]
ok = True
t0 = time.time()


def check(name, cond):
    global ok
    print(("ok   " if cond else "FAIL ") + name, flush=True)
    ok &= bool(cond)


# ---------------------------------------------------------------- the ring R
def dz(e):
    """the derivation ∂ = ∂_z; Lz = ln z"""
    return sp.diff(e, z) + sp.diff(e, Lz) / z


def Dt(e):
    """D = ∂_τ at fixed z, on the jets"""
    out = 0
    for ch in chains:
        for j in range(NDER):
            out += sp.diff(e, ch[j]) * ch[j + 1]
    return out


def canon(e):
    """normal form: collect by powers of Lz and cancel each coefficient"""
    e = sp.expand(e)
    if e == 0:
        return sp.Integer(0)
    P = sp.collect(e, Lz, evaluate=False)
    return sum(sp.cancel(sp.together(c)) * Lz ** sp.degree(m, Lz) if m != 1 else sp.cancel(sp.together(c))
               for m, c in P.items())


def zero(e):
    return canon(e) == 0


def I(g):
    """antiderivative with no constant, term by term in z^k Lz^a"""
    g = canon(g)
    if g == 0:
        return sp.Integer(0)
    out = 0
    for m, c in sp.collect(sp.expand(g), Lz, evaluate=False).items():
        a = int(sp.degree(m, Lz)) if m != 1 else 0
        for t in sp.Add.make_args(sp.expand(sp.apart(sp.cancel(sp.together(c)), z))):
            cst, zp = t.as_independent(z, as_Add=False)
            if sp.expand(zp).has(z + 1) or (zp != 1 and zp.as_base_exp()[0] == z + 1):
                if not (a == 0 and zp.as_base_exp()[1] < -1):
                    raise NotImplementedError("ln(1+z) or a dilogarithm")
            F = sp.integrate(zp * sp.log(z) ** a, z)
            out += cst * F.subs(sp.log(z), Lz)
    out = sp.expand(out)
    assert zero(dz(out) - g), "antiderivative check"
    return out


zi, z1i, bi, fi = 1 / z, 1 / (z + 1), 1 / b, 1 / f
half = sp.Rational(1, 2) if mut != "no_half" else sp.Integer(1)
U0 = (z + 1) * zi
bp = Dt(b)
q1 = bp * bi * (z + 1) * zi if mut != "no_q1" else sp.Integer(0)
q2 = 2 * bp * bi * (z + 1)
p1 = (z + 1) * bi * bi * zi
p2 = (z + 1) ** 2 * bi ** 4
x2 = (z + 1) * bi * bi if mut != "bx2" else (z + 1) * bi

# ---------------------------------------------------------------- series: lists of ring elements, orders 0..M-1
M = K + 3


def ser(c=()):
    c = list(c)
    return [sp.expand(x) for x in c] + [sp.Integer(0)] * (M - len(c))


def S_add(F, G):
    return [sp.expand(x + y) for x, y in zip(F, G)]


def S_sub(F, G):
    return [sp.expand(x - y) for x, y in zip(F, G)]


def S_mul(F, G):
    return [sp.expand(sum(F[i] * G[t - i] for i in range(t + 1))) for t in range(M)]


def S_c(r, F):
    return [sp.expand(r * x) for x in F]


def S_X(F):
    return [sp.Integer(0)] + F[:-1]


def S_d(F):
    return [sp.expand(dz(x)) for x in F]


def S_D(F):
    return [sp.expand(Dt(x)) for x in F]


ONE = ser([1])
Xs = ser([0, 1])


def LA(Y):
    return S_add(S_add(S_sub(S_add(S_c(-zi, Y), S_c(2 * (z + 1), S_d(Y))), S_c(q1, Y)), S_D(Y)), S_c(q2, S_d(Y)))


def Mop(S):
    return S_add(S_c(2, S), S_c(2 * (z + 1), S_d(S)))


def Phi(U):
    return S_add(S_sub(ONE, Xs), S_X(U))


def resA_(Y, C, U, Sg):
    return S_sub(S_sub(LA(Y), S_X(S_c(z, S_mul(C, Mop(Sg))))), S_c(z, S_mul(S_mul(C, Phi(U)), Sg)))


def resB(Y, C, U, S):
    t1 = S_c(x2, S_add(S_add(Mop(S), S_D(S)), S_c(q2, S_d(S))))
    t2 = S_mul(C, S_add(S_c(-zi, Y), S_c(2 * (z + 1), S_d(Y))))
    t3 = S_mul(S_mul(C, S_sub(U, ONE)), Y)
    return S_sub(S_sub(t1, t2), t3)


def resE1(C, U):
    return S_sub(S_add(S_c(U0, C), S_c(2 * (z + 1), S_d(C))), S_mul(C, U))


def resE2(Y, U, S):
    P = S_add(S_c(p1, S_mul(Y, Y)), S_c(p2, S_mul(S, S)))
    return S_sub(S_X(S_c(2 * (z + 1), S_d(U))), S_mul(Phi(U), S_sub(P, U)))


# the public equations, as `IsSol` has them
def pubA(Y, C, U, S):
    return S_sub(S_X(S_sub(LA(Y), S_c(z, S_mul(C, Mop(S))))), S_c(z, S_mul(S_mul(C, Phi(U)), S)))


# ---------------------------------------------------------------- the scalar solve (solveLin)
def gv(r2, rb):
    return z * fi * z1i * half * (rb + (f * b * r2 if mut != "no_fbr2" else 0))


def LAv(y):
    return -zi * y + 2 * (z + 1) * dz(y) - q1 * y + Dt(y) + q2 * dz(y)


Ak = {k: (Aj[k][0] if free else sp.Integer(0)) for k in range(1, K + 1)}
Bk = {k: (Bj[k][0] if free else sp.Integer(0)) for k in range(1, K + 1)}

Sig0 = zi * fi * (-zi * b - q1 * b + bp)


def stage(k, T):
    Y, C, U, Sg = T
    SS = S_X(Sg)
    r2 = canon(resE2(Y, U, SS)[k])
    rb = canon(resB(Y, C, U, SS)[k])
    r1 = canon(resE1(C, U)[k])
    ra = canon(resA_(Y, C, U, Sg)[k])
    y = sp.expand(zi * (Ak[k] + I(gv(r2, rb))))
    u = sp.expand(2 * p1 * b * y * (1 if mut != "usign" else 1) + (-r2 if mut != "usign" else r2))
    c = sp.expand(Bk[k] + I(z1i * half * (f * u - r1)))
    g = canon(zi * fi * (ra + LAv(y) - (z * c * Sg[0] if mut != "no_c" else 0)))
    return canon(y), canon(c), canon(u), g


def with_term(T, k, vals):
    out = []
    for F, v in zip(T, vals):
        G = list(F)
        G[k] = G[k] + v
        out.append(G)
    return out


T = [ser([b]), ser([f]), ser([U0]), ser([Sig0])]
levels = [T]
for k in range(1, K + 1):
    vals = stage(k, T)
    T = with_term(T, k, vals)
    levels.append(T)
    print(f"stage {k} done  {time.time() - t0:.0f}s", flush=True)
Y, C, U, Sg = T

# ---------------------------------------------------------------- (D) order 0
check("D: Sigma_0 = -(b + b')/(f z^2)", zero(Sig0 + (b + bp) / (f * z ** 2)))
r0 = [resE2(T[0], T[2], S_X(T[3]))[0], resB(T[0], T[1], T[2], S_X(T[3]))[0], resE1(T[1], T[2])[0],
      resA_(T[0], T[1], T[2], T[3])[0]]
check("D: the four residuals vanish at order 0", all(zero(e) for e in r0))

# ---------------------------------------------------------------- (C) the public equations on the built series
SS = S_X(Sg)
for name, res, top in (("E2", resE2(Y, U, SS), K), ("B", resB(Y, C, U, SS), K), ("E1", resE1(C, U), K),
                       ("A", pubA(Y, C, U, SS), K + 1)):
    check(f"C: public {name} vanishes through order {top}", all(zero(res[j]) for j in range(top + 1)))

# ---------------------------------------------------------------- (B) against expand.py's series
pk = pickle.load(open(os.path.join(SUPERCRIT, "logs", PICKLE), "rb"))
psyms = pk["syms"]
zp, Lzp = psyms[0], psyms[6]
sub = {zp: z, Lzp: Lz}
sub.update({s_: s_ for s_ in ()})
for k in range(1, K + 1):
    for nm, ours, theirs in (("Y", Y[k], pk["Y"][k]), ("C", C[k], pk["C"][k]), ("U", U[k], pk["U"][k]),
                             ("S", Sg[k - 1], pk["S"][k])):
        label = f"B: {nm}_{k}" if nm != "S" else f"B: S_{k} = Sigma_{k - 1}"
        check(label + f" equals expand.py's ({PICKLE})", zero(ours - sp.sympify(theirs).subs(sub)))
nm_, ours, theirs = "S", Sg[K], pk["S"][K + 1]
check(f"B: S_{K + 1} = Sigma_{K} equals expand.py's", zero(ours - sp.sympify(theirs).subs(sub)))

print(f"{'ok' if ok else 'FAIL'}: {mode}, {time.time() - t0:.0f}s")
sys.exit(0 if ok else 1)
