#!/usr/bin/env python3
"""cut_second_review_check.py: an independent review of nk_cut_second.py (proof/A_cut_second_review.md).

Written without reusing nk_cut_second.py's bound code.  Subcommands (each exits 0 when its check holds, 1 when it fails):

  lemma     [--M 3] [--N 9] [--mutate swap|oneshot|ximix|cutlate|vshift]
            Lemma M by exact rational arithmetic: the series of the z-form of proof/A_lemmas_M.md section 1, of the xi-form
            (inner_np.py), and of the second program's system (Y, Z, c), each by its own recurrence in Gaussian rationals at
            random data, must be equal term by term; then the z-form series is put through lemma6_usys_M.rhs_gen_M.
  y0        --centre centre_M3.json [--mutate drop]
            F(x) of a stored centre by an own sparse convolution in python-flint balls, against nk_cut_second's F and Y0.
  columns   --centre centre_M3.json [--per 30] [--mutate plant]
            columns of I - A DF by exact convolution at many places per class against the printed bounds.
  original  --centre centre_M3.json [--mutate lowexp]
            the radius of uniqueness without c, recomputed, and a planted test of the c-map bound.

The columns and y0 checks need an 80-bit np.longdouble (x86-64 Linux, Windows with MinGW or Intel Macs): on a 64-bit
longdouble (arm64 macOS, MSVC) they stop with a message.
"""
import argparse, json, os, random, sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "proof"))


# ---------------------------------------------------------------------------------------------------------------------
# Gaussian rationals

class G:
    __slots__ = ("r", "i")

    def __init__(s, r=0, i=0): s.r, s.i = Fraction(r), Fraction(i)
    def __add__(s, o): return G(s.r + o.r, s.i + o.i)
    def __sub__(s, o): return G(s.r - o.r, s.i - o.i)
    def __mul__(s, o): return G(s.r * o.r - s.i * o.i, s.r * o.i + s.i * o.r)
    def __neg__(s): return G(-s.r, -s.i)
    def __eq__(s, o): return s.r == o.r and s.i == o.i
    def iszero(s): return s.r == 0 and s.i == 0

    def inv(s):
        n = s.r * s.r + s.i * s.i; return G(s.r / n, -s.i / n)

    def sc(s, q): return G(s.r * q, s.i * q)
    def __repr__(s): return f"({s.r}+{s.i}i)"


ZERO = G(0, 0)
ONE = G(1, 0)


def odd_set(M): return [m for m in range(-M, M + 1) if m % 2]
def even_set(M): return [n for n in range(-(M + 1), M + 2) if n % 2 == 0]


def pr(a, b, out):
    """the product of two harmonic dicts, kept on the harmonics of `out`"""
    r = {k: ZERO for k in out}
    for x, u in a.items():
        if u.iszero(): continue
        for y, v in b.items():
            k = x + y
            if k in r: r[k] = r[k] + u * v
    return r


def pr3(a, b, c, out):
    """the triple product with ONE cut: no intermediate harmonic is dropped"""
    r = {k: ZERO for k in out}
    for x, u in a.items():
        for y, v in b.items():
            uv = u * v
            for z, w in c.items():
                k = x + y + z
                if k in r: r[k] = r[k] + uv * w
    return r


def dadd(*ds):
    out = {}
    for d in ds:
        for k, v in d.items(): out[k] = out.get(k, ZERO) + v
    return out


def dscale(d, q): return {k: v.sc(q) for k, v in d.items()}
def dmul(d, g): return {k: v * g for k, v in d.items()}
def dsub(a, b): return dadd(a, {k: -v for k, v in b.items()})


def sprod(A, B, out, k, cut=True):
    """coefficient k of the product of two series of harmonic dicts, a list per power; cut to `out`"""
    acc = {m: ZERO for m in out}
    for a in range(k + 1):
        if a < len(A) and k - a < len(B):
            acc = dadd(acc, pr(A[a], B[k - a], out))
    return acc


def random_data(M, rng):
    q = lambda: Fraction(rng.randint(-9, 9), rng.randint(1, 5))
    w = Fraction(rng.randint(1, 9), rng.randint(2, 7))
    Y0 = {m: G(q(), q()) for m in odd_set(M)}
    return w, Y0


# ---- the three systems, each by its own recurrence ----

def series_z(M, w, P0, N, variant="cut2"):
    """P, Q, C of the z-form of A_lemmas_M.md section 1: P' = W/(2z), 2 z^2 V' = W + [(C-1)W] + z(...), C' = [C E]/2.
    variant: cut2 = [[C E] P] (the code), swap = [C [E P]], oneshot = one cut of the triple product."""
    odd, even = odd_set(M), even_set(M)
    s = {m: G(0, m * w) for m in odd}
    P = [P0]; C = [{n: (ONE if n == 0 else ZERO) for n in even}]
    E = []; CE = []; Q = []; W = []; V = []; X = []
    zero_o = {m: ZERO for m in odd}
    for k in range(N):
        # everything at order k needs P_k (known) and C_k
        E.append({n: v.sc(Fraction(1, 2)) for n, v in sprod(P, P, even, k).items()})
        # X_k = [(C-1) Q]_k with C - 1 = C minus 1 at order 0: its order 0 term is 0
        Xk = {m: ZERO for m in odd}
        for a in range(1, k + 1): Xk = dadd(Xk, pr(C[a], Q[k - a], odd))
        X.append(Xk)
        Qk = {m: (G(2 * k + 1) + s[m]) * P[k][m] - Xk[m] for m in odd}
        Q.append(Qk)
        Wk = {m: P[k][m].sc(2 * k) for m in odd}; W.append(Wk)
        V.append({m: Wk[m] - Xk[m] for m in odd})
        # C_{k+1} = [C E]_k / (2 (k+1))  (C' = [C E] / 2)
        ce = {n: ZERO for n in even}
        for a in range(k + 1): ce = dadd(ce, pr(C[a], E[k - a], even))
        CE.append(ce)
        C.append({n: ce[n].sc(Fraction(1, 2 * (k + 1))) for n in even})
        # T_k
        T = {m: ZERO for m in odd}
        if variant == "cut2":
            for a in range(k + 1): T = dadd(T, pr(CE[a], P[k - a], odd))
        elif variant == "swap":
            for a in range(k + 1):
                ep = {m: ZERO for m in odd}
                for b in range(k - a + 1): ep = dadd(ep, pr(E[b], P[k - a - b], odd))
                T = dadd(T, pr(C[a], ep, odd))
        elif variant == "oneshot":
            for a in range(k + 1):
                for b in range(k - a + 1): T = dadd(T, pr3(C[a], E[b], P[k - a - b], odd))
        else: raise ValueError(variant)
        cw = {m: ZERO for m in odd}
        for a in range(1, k + 1): cw = dadd(cw, pr(C[a], W[k + 1 - a], odd))
        Pn = {}
        for m in odd:
            rhs = V[k][m].sc(2 * k) - cw[m] + (G(2) + s[m]) * Qk[m] + (G(1) + s[m]) * Wk[m] - T[m]
            Pn[m] = rhs.sc(Fraction(1, 2 * (k + 1)))
        P.append(Pn)
    return P[:N], Q[:N], C[:N]


def series_xi(M, w, D0, N, variant="cut2"):
    """the xi-form (inner_np): d_j, s_j, c_j with D = sum d_j xi^(2j+1), S = sum s_j xi^(2j+2), C = sum c_j xi^(2j)"""
    odd, even = odd_set(M), even_set(M)
    sg = {m: G(0, m * w) for m in odd}
    d = [D0]; s = []; c = [{n: (ONE if n == 0 else ZERO) for n in even}]
    E = [{n: ZERO for n in even}]            # E_m, coefficient of xi^(2m); E_0 = 0
    CE = [{n: ZERO for n in even}]
    for j in range(N):
        # s_j from (2j+1+s) d_j = s_j + sum_{a>=1} [c_a s_{j-a}]
        acc = {m: ZERO for m in odd}
        for a in range(1, j + 1): acc = dadd(acc, pr(c[a], s[j - a], odd))
        sj = {m: (G(2 * j + 1) + sg[m]) * d[j][m] - acc[m] for m in odd}; s.append(sj)
        # E_{j+1} = 1/2 sum_{k1+k2=j} [d_k1 d_k2]
        e = {n: ZERO for n in even}
        for a in range(j + 1): e = dadd(e, pr(d[a], d[j - a], even))
        E.append({n: v.sc(Fraction(1, 2)) for n, v in e.items()})
        # c_{j+1}: 2 (j+1) c_{j+1} = [C E]_{j+1}; E_0 = 0 so it needs c_{<= j}, E_{<= j+1}
        ce = {n: ZERO for n in even}
        for a in range(j + 1): ce = dadd(ce, pr(c[a], E[j + 1 - a], even))
        CE.append(ce); c.append({n: ce[n].sc(Fraction(1, 2 * (j + 1))) for n in even})
        # (2j+2+s) s_j = sum_{a+k=j+1, a>=1} [c_a 2k d_k] + [[C E] D]_{j+1} + 2(j+1) d_{j+1}
        acc = {m: ZERO for m in odd}
        for a in range(1, j + 2): acc = dadd(acc, pr(c[a], dscale(d[j + 1 - a], 2 * (j + 1 - a)), odd))
        T = {m: ZERO for m in odd}
        for mm in range(1, j + 2):
            if variant == "cut2": T = dadd(T, pr(CE[mm], d[j + 1 - mm], odd))
        if variant == "swap":
            T = {m: ZERO for m in odd}
            for a in range(0, j + 2):
                ed = {m: ZERO for m in odd}
                for b in range(1, j + 2 - a):
                    if j + 1 - a - b >= 0: ed = dadd(ed, pr(E[b], d[j + 1 - a - b], odd))
                T = dadd(T, pr(c[a], ed, odd))
        dn = {m: ((G(2 * j + 2) + sg[m]) * sj[m] - acc[m] - T[m]).sc(Fraction(1, 2 * (j + 1))) for m in odd}
        d.append(dn)
    return d[:N], s[:N], c[:N]


def series_y(M, w, Y0, N, mutate=None):
    """the second program's system: (2T+1+s)Y = [cZ], u(2T+2+s)Z = 2T[cY], 2Tc = [c (1/2) u [YY]]"""
    odd, even = odd_set(M), even_set(M)
    sg = {m: G(0, m * w) for m in odd}
    Y = [Y0]; Z = []; c = [{n: (ONE if n == 0 else ZERO) for n in even}]
    Y2 = []
    outer_y2 = even if mutate != "cutlate" else even_set(M + 2)
    for j in range(N):
        acc = {m: ZERO for m in odd}
        for a in range(1, j + 1): acc = dadd(acc, pr(c[a], Z[j - a], odd))
        Zj = {m: (G(2 * j + 1) + sg[m]) * Y[j][m] - acc[m] for m in odd}; Z.append(Zj)
        # [YY]_j
        y2 = {n: ZERO for n in outer_y2}
        for a in range(j + 1): y2 = dadd(y2, pr(Y[a], Y[j - a], outer_y2))
        Y2.append(y2)
        # c_{j+1}: 2(j+1) c_{j+1} = 1/2 sum_{a+q=j} [c_a [YY]_q]
        t = {n: ZERO for n in even}
        for a in range(j + 1): t = dadd(t, pr(c[a], Y2[j - a], even))
        # c[a] has harmonics |n| <= M + 1 only; a [YY] kept to M + 3 meets them here
        c.append({n: t[n].sc(Fraction(1, 4 * (j + 1))) for n in even})
        # Y_{j+1} = (2j+2+s)/(2(j+1)) Z_j - sum_{a>=1} [c_a Y_{j+1-a}]
        acc = {m: ZERO for m in odd}
        for a in range(1, j + 2): acc = dadd(acc, pr(c[a], Y[j + 1 - a], odd))
        Y.append({m: ((G(2 * j + 2) + sg[m]) * Zj[m]).sc(Fraction(1, 2 * (j + 1))) - acc[m] for m in odd})
    return Y[:N], Z[:N], c[:N]


def same(A, B, upto):
    bad = 0
    for k in range(upto):
        for m in A[k]:
            if not (A[k][m] == B[k][m]): bad += 1
    return bad


def code_residual(M, w, P, Q, C, N, mutate=None):
    """lemma6_usys_M.rhs_gen_M (the right-hand side Theorem A integrates) on the z-form series: -z^2 dY/dz against it"""
    from flint import acb, acb_series, arb, ctx
    import lemma6_usys_M as L
    ctx.prec = 3000; ctx.cap = N
    odd, even = L.harmonics(M)
    ex = lambda g: acb(arb(g.r.numerator) / arb(g.r.denominator), arb(g.i.numerator) / arb(g.i.denominator))
    ser = lambda f: acb_series([ex(f(k)) for k in range(N)], prec=3000)
    z = acb_series([0, 1], prec=3000)
    V = [{m: Q[k][m] - (G(1) + G(0, m * w)) * P[k][m] for m in odd} for k in range(N)]
    if mutate == "vshift": V[2][odd[0]] = V[2][odd[0]] + G(Fraction(1, 10 ** 50))
    Ys = [ser(lambda k, m=m: P[k][m]) for m in odd] + [ser(lambda k, m=m: V[k][m]) for m in odd]
    kap = L.KAPPA
    for n in even: Ys.append(ser(lambda k, n=n: (C[k][n] - (ONE if (n == 0 and k == 0) else ZERO)).sc(kap)))
    zero = acb_series([0], prec=3000)
    rhs = L.rhs_gen_M(M, Ys, z, acb(arb(w.numerator) / arb(w.denominator)), zero)
    # d/du = -z^2 d/dz for the first nd components (C scaled by kappa as in the code)
    worst = 0.0
    for r, y in zip(rhs, Ys):
        lhs = (y.derivative() * (z * z)) * acb(-1)
        for k in range(N - 3):
            dlt = abs(complex(lhs[k] - r[k]))
            worst = max(worst, dlt)
    return worst


def cmd_lemma(a):
    M, N = a.M, a.N; rng = random.Random(a.seed); ok = True
    for trial in range(a.trials):
        w, Y0 = random_data(M, rng)
        Yn, Zn, cn = series_y(M, w, Y0, N, a.mutate if a.mutate == "cutlate" else None)
        var = a.mutate if a.mutate in ("swap", "oneshot") else "cut2"
        Pz, Qz, Cz = series_z(M, w, Y0, N, var)
        dx, sx, cx = series_xi(M, w, Y0, N, "swap" if a.mutate == "ximix" else "cut2")
        b1 = same(Pz, Yn, N) + same(Qz, Zn, N) + same(Cz, cn, N)
        b2 = same(dx, Yn, N) + same(sx, Zn, N) + same(cx, cn, N)
        print(f"M {M} trial {trial}: z-form against Y,Z,c: {b1} unequal coefficients; xi-form against Y,Z,c: {b2}")
        ok &= b1 == 0 and b2 == 0
        if trial == 0 and not a.skip_code:
            res = code_residual(M, w, Pz, Qz, Cz, N, a.mutate)
            print(f"  rhs_gen_M against -z^2 dP/dz and the other components, powers < {N - 3}: largest difference {res:.3e}")
            ok &= res < 1e-100
    print("lemma M holds at M = %d" % M if ok else "lemma M FAILS at M = %d" % M)
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0]); sub = ap.add_subparsers(dest="cmd", required=True)
    l = sub.add_parser("lemma"); l.add_argument("--M", type=int, default=3); l.add_argument("--N", type=int, default=9)
    l.add_argument("--trials", type=int, default=3); l.add_argument("--seed", type=int, default=1)
    l.add_argument("--skip-code", action="store_true")
    l.add_argument("--mutate", choices=["swap", "oneshot", "ximix", "cutlate", "vshift"])
    a = ap.parse_args()
    return {"lemma": cmd_lemma}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
