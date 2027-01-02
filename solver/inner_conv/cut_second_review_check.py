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

  deriv     --centre centre_M3.json     DG by a central difference of the exact residual, against the own columns.
  kcheck    --centre centre_M3.json     the block part of A (DF(x) - DF(xbar)) at points of the ball against Aop K(r) r.
  selftest: every check on the M = 3 center in DIR, then each with its --mutate (all must exit 1). It makes that center
  with nk_cut_second.py when DIR has none. From solver/inner_conv:
      python3 cut_second_review_check.py selftest --dir /tmp/nk_cut_second

columns, deriv and kcheck need an 80-bit np.longdouble (x86-64 Linux, Windows with MinGW, Intel Macs): on a 64-bit
longdouble (arm64 macOS, MSVC) they stop with a message.  CUT_SECOND_DIR=DIR makes every check import the
nk_cut_second.py of DIR (a faulty copy) instead of the one beside this file.
"""
import argparse, json, os, random, sys
from fractions import Fraction

import numpy as np
np.seterr(invalid="ignore", divide="ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "proof"))
if os.environ.get("CUT_SECOND_DIR"): sys.path.insert(0, os.environ["CUT_SECOND_DIR"])      # a faulty copy of nk_cut_second.py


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



def f_rows(M, w, Y, c, N, rho, rho_op=None):
    """the map of section 2 of the note, F_Y and F_c rows, on scaled series (Y_j rho^j, c_p rho^p) in exact arithmetic;
    Y, c are the unscaled series of `series_y`.  Rows j <= N - 2 of F_Y and p <= N - 1 of F_c depend only on the N given terms."""
    odd, even = odd_set(M), even_set(M); rho_op = rho_op or rho
    Ys = [dscale(Y[j], rho ** j) for j in range(N)]; cs = [dscale(c[p], rho ** p) for p in range(N)]
    P1 = [sprod(cs, Ys, odd, t) for t in range(N)]
    Z = []
    for t in range(1, N):
        Z.append({m: G(2 * t) * (G(2 * t) + G(0, m * w)).inv() * P1[t][m].sc(1 / rho_op) for m in odd})
    P2 = [sprod(cs, Z, odd, j) for j in range(N - 1)]
    FY = [{m: Ys[j][m] - P2[j][m] * (G(2 * j + 1) + G(0, m * w)).inv() for m in odd} for j in range(N - 1)]
    Y2 = [sprod(Ys, Ys, even, q) for q in range(N)]
    FC = []
    for p in range(N):
        row = {n: cs[p][n] - (ONE if (p == 0 and n == 0) else ZERO) for n in even}
        if p >= 1: row = dsub(row, dscale(sprod(cs, Y2, even, p - 1), rho_op / (4 * p)))
        FC.append(row)
    return FY, FC


def check_f(M, w, Y0, N, mutate):
    Y, Z, c = series_y(M, w, Y0, N)
    rho = Fraction(5, 128)
    FY, FC = f_rows(M, w, Y, c, N, rho, Fraction(5, 127) if mutate == "frho" else None)
    nz = sum(0 if v.iszero() else 1 for row in FY + FC for v in row.values())
    return nz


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
        bf = check_f(M, w, Y0, N, a.mutate)
        print(f"M {M} trial {trial}: z-form against Y,Z,c: {b1} unequal coefficients; xi-form against Y,Z,c: {b2}; F of section 2 on the (Y, c) series: {bf} nonzero coefficients")
        ok &= b1 == 0 and b2 == 0 and bf == 0
        if trial == 0 and not a.skip_code:
            res = code_residual(M, w, Pz, Qz, Cz, N, a.mutate)
            print(f"  rhs_gen_M against -z^2 dP/dz and the other components, powers < {N - 3}: largest difference {res:.3e}")
            ok &= res < 1e-100
    print("lemma M holds at M = %d" % M if ok else "lemma M FAILS at M = %d" % M)
    return 0 if ok else 1



# ---------------------------------------------------------------------------------------------------------------------
# the derivative at a stored center, in 80-bit complex floats, by an own dense convolution

RHO = np.longdouble(5) / np.longdouble(128)


def need_longdouble():
    if np.finfo(np.longdouble).nmant < 63:
        sys.exit("this check needs an 80-bit np.longdouble (x86-64); this machine has a %d-bit mantissa" % (np.finfo(np.longdouble).nmant + 1))


def ld(x, S):
    """the integer x times 2^-S as a longdouble, with one rounding"""
    neg = x < 0; x = abs(x); hi, lo = x >> 64, x & ((1 << 64) - 1)
    v = np.ldexp(np.longdouble(hi), 64 - S) + np.ldexp(np.longdouble(lo), -S)
    return -v if neg else v


def load_centre(path):
    d = json.load(open(path)); S = d["S"]; M = d["M"]
    conv = lambda k: [[int(x) for x in row] for row in d[k]]
    Yr, Yi, cr, ci = (conv(k) for k in ("Yre", "Yim", "cre", "cim"))
    mk = lambda re, im: np.array([[ld(a, S) + 1j * ld(b, S) for a, b in zip(r1, r2)] for r1, r2 in zip(re, im)], dtype=np.clongdouble)
    return dict(M=M, S=S, Y=mk(Yr, Yi), c=mk(cr, ci), w=ld(int(d["w"]), S), ints=(Yr, Yi, cr, ci, int(d["w"])), rho=d["rho"])


class RA:
    """rows r0, r0 + 1, ... of a harmonic array: a (rows, 2H + 1) clongdouble array, harmonic h at column h + H"""

    def __init__(s, r0, a): s.r0, s.a = r0, a

    @property
    def H(s): return (s.a.shape[1] - 1) // 2

    def cut(s, H):
        out = np.zeros((s.a.shape[0], 2 * H + 1), np.clongdouble); k = min(H, s.H)
        out[:, H - k:H + k + 1] = s.a[:, s.H - k:s.H + k + 1]; return RA(s.r0, out)

    def __add__(s, o):
        r0 = min(s.r0, o.r0); r1 = max(s.r0 + s.a.shape[0], o.r0 + o.a.shape[0]); H = max(s.H, o.H)
        out = np.zeros((r1 - r0, 2 * H + 1), np.clongdouble)
        for x in (s, o): out[x.r0 - r0:x.r0 - r0 + x.a.shape[0], H - x.H:H + x.H + 1] += x.a
        return RA(r0, out)

    def scale(s, q): return RA(s.r0, s.a * q)
    def absum(s, w=1.0): return float(np.abs(s.a).sum() * w)


def mul(a, b, Hout):
    """the product of two row arrays with the cut to the harmonics |h| <= Hout"""
    Ha, Hb = a.H, b.H; S = 2 * (Ha + Hb) + 1
    A = np.zeros((a.a.shape[0], S), np.clongdouble); B = np.zeros((b.a.shape[0], S), np.clongdouble)
    A[:, :2 * Ha + 1] = a.a; B[:, :2 * Hb + 1] = b.a
    flat = np.convolve(A.ravel(), B.ravel()); R = a.a.shape[0] + b.a.shape[0]
    full = np.zeros(R * S, np.clongdouble); full[:flat.size] = flat; full = full.reshape(R, S)
    out = np.zeros((R, 2 * Hout + 1), np.clongdouble); lo = Ha + Hb - Hout; k = min(Hout, Ha + Hb)
    out[:, Hout - k:Hout + k + 1] = full[:, Ha + Hb - k:Ha + Hb + k + 1]
    return RA(a.r0 + b.r0, out)


def harm(H): return np.arange(-H, H + 1)[None, :]


def opA(x, w):
    j = np.arange(x.r0, x.r0 + x.a.shape[0])[:, None]
    return RA(x.r0, x.a / (2 * j + 1 + 1j * harm(x.H) * w))


def opB(x, w):
    """row t to row t - 1, times 2t / (2t + i mu w) / rho; row 0 is dropped"""
    t = np.arange(x.r0, x.r0 + x.a.shape[0])[:, None]
    f = x.a * (2 * t / (2 * t + 1j * harm(x.H) * w) / RHO)
    if x.r0 == 0: return RA(0, f[1:])
    return RA(x.r0 - 1, f)


def opC(x):
    """row p - 1 to row p, times rho / p"""
    p = np.arange(x.r0 + 1, x.r0 + 1 + x.a.shape[0])[:, None]
    return RA(x.r0 + 1, x.a * (RHO / p))


class Own:
    """the derivative DG of the map at a stored center, column by column"""

    def __init__(s, ctr, cscale=1.0, Y=None, c=None, w=None):
        s.M = M = ctr["M"]; s.w = ctr["w"] if w is None else w; s.J = ctr["Y"].shape[0] - 1
        s.Y = RA(0, ctr["Y"] if Y is None else Y); s.c = RA(0, (ctr["c"] if c is None else c) * cscale)
        s.Z = opB(mul(s.c, s.Y, M), s.w); s.Y2 = mul(s.Y, s.Y, M + 1)

    def column(s, kind, j0, m0):
        M, w = s.M, s.w
        if kind == "Y":
            e = np.zeros((1, 2 * M + 1), np.clongdouble); e[0, M + m0] = 1; e = RA(j0, e)
            dY = opA(mul(s.c, opB(mul(s.c, e, M), w), M), w)
            dc = opC(mul(s.c, mul(s.Y, e, M + 1), M + 1)).scale(0.5)
        else:
            e = np.zeros((1, 2 * M + 3), np.clongdouble); e[0, M + 1 + m0] = 1; e = RA(j0, e)
            dY = opA(mul(e, s.Z, M) + mul(s.c, opB(mul(e, s.Y, M), w), M), w)
            dc = opC(mul(e, s.Y2, M + 1)).scale(0.25)
        return dY, dc

    def omega(s):
        M, w = s.M, s.w; P = mul(s.c, s.Y, M); Z = opB(P, w)
        t = np.arange(P.a.shape[0])[:, None]
        Zp = RA(0, (-1j * harm(P.H) * (2 * t / (2 * t + 1j * harm(P.H) * w) / RHO) / (2 * t + 1j * harm(P.H) * w) * P.a)[1:])
        P2 = mul(s.c, Z, M); j = np.arange(P2.a.shape[0])[:, None]
        al = 1 / (2 * j + 1 + 1j * harm(M) * w)
        return RA(0, -1j * harm(M) * al * al * P2.a) + opA(mul(s.c, Zp, M), w)


class Index:
    """the block's coordinates: Y (j, mu), c (p, nu), omega; the order of nk_cut_second.Block"""

    def __init__(s, M, J):
        s.M, s.J = M, J; s.nY = (J + 1) * (M + 1); s.nC = (J + 1) * (M + 2); s.n = s.nY + s.nC + 1

    def y(s, j, m): return j * (s.M + 1) + (m + s.M) // 2
    def c(s, p, n): return s.nY + p * (s.M + 2) + (n + s.M + 1) // 2

    def vec(s, dY, dc):
        v = np.zeros(s.n, np.clongdouble)
        for x, H, f in ((dY, s.M, s.y), (dc, s.M + 1, s.c)):
            for i in range(x.a.shape[0]):
                j = x.r0 + i
                if j > s.J: break
                for m in range(-H, H + 1):
                    if abs(x.a[i, H + m]) > 0 and (m % 2 == (1 if H == s.M else 0)): v[f(j, m)] += x.a[i, H + m]
        return v

    def tail(s, dY, dc, kfar):
        t = 0.0
        for x, wgt in ((dY, 1.0), (dc, kfar)):
            lo = max(0, s.J + 1 - x.r0); t += float(np.abs(x.a[lo:]).sum()) * wgt
        return t



def cmd_columns(a):
    need_longdouble()
    import time
    import nk_cut_second as N
    cen = N.load(a.centre); ctr = load_centre(a.centre); M = ctr["M"]; J = cen.JB; Jw = a.Jw
    t0 = time.time(); say = lambda *v: print(f"[{time.time() - t0:5.0f} s]", *v, flush=True)
    b = N.Bounds(cen, a.kin, a.kfar, Jw); o = b.bounds_Z(); kin, kfar = float(a.kin), float(a.kfar)
    own = Own(ctr, 1.25 if a.mutate == "plant" else 1.0); ix = Index(M, J)
    say(f"program: Z {o['Z']:.6f} (block {o['block']:.6f}, win_Y {o['win_Y']:.6f}, win_c {o['win_c']:.6f}, farj {o['farj_Y']:.6f} {o['farj_c']:.6f})")
    d = np.concatenate([np.ones(ix.nY), np.full(ix.nC, kin), [1.0]])
    # the block of DF = I - DG, columns by own convolution
    DG = np.zeros((ix.n, ix.n), np.clongdouble); tails = np.zeros(ix.n)
    cols = [("Y", j, m) for j in range(J + 1) for m in range(-M, M + 1) if m % 2] + [("c", p, n) for p in range(J + 1) for n in range(-M - 1, M + 2) if n % 2 == 0]
    for k, (kind, j0, m0) in enumerate(cols):
        dY, dc = own.column(kind, j0, m0); DG[:, k] = ix.vec(dY, dc); tails[k] = ix.tail(dY, dc, kfar) / (1.0 if kind == "Y" else kin)
    om = own.omega(); DG[:ix.nY, -1] = ix.vec(om, RA(0, np.zeros((1, 2 * M + 3), np.clongdouble)))[:ix.nY]
    tail_om = ix.tail(om, RA(0, np.zeros((1, 2 * M + 3), np.clongdouble)), kfar); tails[-1] = tail_om
    DF = -DG; DF[np.arange(ix.n - 1), np.arange(ix.n - 1)] += 1; DF[-1, ix.y(0, 1)] = DF[-1, ix.y(0, -1)] = 1
    DFw = DF * (d[:, None] / d[None, :]).astype(np.longdouble)
    say("block of DF formed; |DF - program's float DF| (weighted, largest entry):",
        f"{float(np.abs(DFw - b.DFw.astype(np.clongdouble)).max()):.3e}")
    Aw = b.Aw.astype(np.clongdouble)
    # the rounding model of section 5.1: each float entry of DF^w within (32 U + gamma(m + 4)) |G|^w of the own one, and
    # the float product A^w DF^w within gamma(n + 4) |A^w||DF^w| (column sums) of the exact product of the same floats
    cen_f = cen.floats(); Gab, mm = b.B.DF(b.rho, cen_f[2], cen_f[1], cen_f[0], N.mids(b.e["Z"]), N.mids(b.e["Y2"]), N.mids(b.e["Gw"]), ab=True)
    tr = 1e-3 if a.mutate == "tightround" else 1.0     # the control shrinks the allowance 1000 times
    ent = tr * (32 * N.U + N.gam(mm + 4)) * (d[:, None] * Gab / d[None, :])
    diff = np.abs(DFw - b.DFw.astype(np.clongdouble)).astype(float)
    r_ent = float(np.max(diff[ent > 0] / ent[ent > 0])); n_zero = int(((ent == 0) & (diff > 1e-30)).sum())
    P_float = b.Aw @ b.DFw; P_exact = Aw @ b.DFw.astype(np.clongdouble)
    r_prod = float(np.max(np.abs(P_float - P_exact).sum(0) / (tr * N.gam(ix.n + 4) * (b.v @ np.abs(b.DFw)))))
    say(f"rounding model: largest entry error / its allowance {r_ent:.3f} ({n_zero} entries outside the allowance's support); product error / gamma(n + 4) (v^T |DF^w|) {r_prod:.3f}")
    if r_ent > 1 or n_zero or r_prod > 1: print("ROUNDING MODEL VIOLATED"); return 1
    R = np.eye(ix.n, dtype=np.clongdouble) - Aw @ DFw
    true_block = np.abs(R).sum(0).astype(float) + tails
    say("block columns: largest |I - A DF| column sum (own) %.6f, program's bound %.6f" % (true_block.max(), o["tot"].max()))
    bad = 0; stats = {}
    def rec(cls, true, bound, what):
        nonlocal bad
        stats.setdefault(cls, []).append(true / bound)
        if not true <= bound * (1 + 1e-12):
            bad += 1
            if bad <= 8: print(f"  VIOLATION {cls} {what}: own {true:.9g} > printed bound {bound:.9g}")
    for k, (kind, j0, m0) in enumerate(cols): rec("block Y" if kind == "Y" else "block c", true_block[k], o["tot"][k], (kind, j0, m0))
    rec("omega column", true_block[-1], o["tot"][-1], "omega")
    # window and far columns: A_B (DG e)_B plus the tail rows
    col = o["col"]
    def measure(kind, j0, m0):
        dY, dc = own.column(kind, j0, m0); dk = 1.0 if kind == "Y" else kfar
        u = ix.vec(dY, dc); u[-1] = 0
        return (float(np.abs(Aw @ (d * u).astype(np.clongdouble)).sum()) + ix.tail(dY, dc, kfar)) / dk
    for kind, key, win in (("Y", "cY", "win_Y"), ("c", "cC", "win_c")):
        jj, mm = col[key]
        idx = [i for i in range(len(jj)) if jj[i] > J]
        step = max(1, len(idx) // a.per_class) if not a.all_window else 1
        for i in idx[::step] + [idx[-1]]:
            rec(f"window {kind}", measure(kind, int(jj[i]), int(mm[i])), col[win][i], (kind, int(jj[i]), int(mm[i])))
        hs = [m for m in range(-(M if kind == "Y" else M + 1), (M if kind == "Y" else M + 1) + 1) if m % 2 == (1 if kind == "Y" else 0)]
        for j0 in (Jw + 1, Jw + 2, Jw + 10, 2 * Jw, 5 * Jw, 20 * Jw):
            for m0 in hs[::max(1, len(hs) // 6)] + [hs[-1]]:
                rec(f"far {kind}", measure(kind, j0, m0), o["farj_Y" if kind == "Y" else "farj_c"], (kind, j0, m0))
        say(f"{kind} columns in the window and beyond done")
    print("class          columns   own/bound: smallest  largest")
    for cls, v in stats.items(): print(f"{cls:14s} {len(v):6d}   {min(v):9.4f} {max(v):9.4f}")
    print("columns check passes: every own column sum is below the printed bound" if not bad else f"columns check FAILS: {bad} violations")
    return 1 if bad else 0



def cmd_y0(a):
    """F(x) of a stored centre by own sparse arithmetic in python-flint balls, against nk_cut_second's F and Y0"""
    import time
    from flint import acb, arb, ctx
    import nk_cut_second as N
    ctx.prec = 900; t0 = time.time()
    ctr = load_centre(a.centre); M = ctr["M"]; S = ctr["S"]; Yr, Yi, cr, ci, wi = ctr["ints"]
    J = len(Yr) - 1
    # sparse exact Gaussian integers: dict (row, harmonic) -> (re, im), the value being (re + i im) 2^-S
    gi = lambda R, I, H: {(j, m): (R[j][m + H], I[j][m + H]) for j in range(len(R)) for m in range(-H, H + 1) if R[j][m + H] or I[j][m + H]}
    if a.mutate == "dropend":
        cr = [row[:] for row in cr]; ci = [row[:] for row in ci]
        cr[J][:] = [0] * len(cr[J]); ci[J][:] = [0] * len(ci[J])      # the last row of c lost
    Y = gi(Yr, Yi, M); c = gi(cr, ci, M + 1)
    stray = [k for k in Y if k[1] % 2 == 0] + [k for k in c if k[1] % 2]
    asym = sum(1 for (j, m), (x, y) in Y.items() if Y.get((j, -m)) != (x, -y)) + sum(1 for (j, m), (x, y) in c.items() if c.get((j, -m)) != (x, -y))
    print(f"  stray harmonics (Y even or c odd): {len(stray)}; entries breaking the conjugate symmetry mu -> -mu: {asym}; rows of Y {len(Yr)}, of c {len(cr)}")
    assert not stray and not asym
    cutp = lambda d, H: {k: v for k, v in d.items() if abs(k[1]) <= H}

    def pmul(f, g, H):
        out = {}
        for (j1, m1), (a1, b1) in f.items():
            for (j2, m2), (a2, b2) in g.items():
                m = m1 + m2
                if abs(m) > H: continue
                k = (j1 + j2, m); re, im = out.get(k, (0, 0)); out[k] = (re + a1 * a2 - b1 * b2, im + a1 * b2 + b1 * a2)
        return out
    P1 = pmul(c, Y, M)                                            # scale 2^-2S
    Y2 = pmul(Y, Y, M + 1)                                        # 2^-2S
    Y2c = pmul(Y2, c, M + 1)                                      # 2^-3S
    w = arb(wi) * arb(2) ** (-S); rho = arb(5) / 128
    q = lambda sc: arb(2) ** (-sc)
    toacb = lambda v, sc: acb(arb(v[0]) * q(sc), arb(v[1]) * q(sc))
    Z = {}
    for (t, m), v in P1.items():
        if t >= 1: Z[(t - 1, m)] = acb(2 * t) / acb(2 * t, arb(m) * w) / rho * toacb(v, 2 * S)
    # [c Z]
    P2 = {}
    cA = {k: toacb(v, S) for k, v in c.items()}
    for (j1, m1), v1 in cA.items():
        for (j2, m2), v2 in Z.items():
            m = m1 + m2
            if abs(m) > M: continue
            k = (j1 + j2, m); P2[k] = P2.get(k, acb(0)) + v1 * v2
    FY = {}
    for k, v in Y.items(): FY[k] = toacb(v, S)
    for (j, m), v in P2.items():
        FY[(j, m)] = FY.get((j, m), acb(0)) - v / acb(2 * j + 1, arb(m) * w)
    Fc = {k: toacb(v, S) for k, v in c.items()}
    Fc[(0, 0)] = Fc.get((0, 0), acb(0)) - 1
    for (p1, m), v in Y2c.items():
        k = (p1 + 1, m); Fc[k] = Fc.get(k, acb(0)) - toacb(v, 3 * S) * rho / (p1 + 1) / 4
    Fw = toacb(Y.get((0, 1), (0, 0)), S) + toacb(Y.get((0, -1), (0, 0)), S)
    # compare with the program's balls
    cen = N.load(a.centre); e = cen.exact()
    worst = 0.0
    for name, mine, theirs, hh in (("FY", FY, e["FY"], M), ("Fc", Fc, e["Fc"], M + 1)):
        for (j, m), v in mine.items():
            if j < theirs.shape[0]:
                worst = max(worst, float(abs(v - theirs[j, hh + m]).abs_upper() if hasattr(abs(v - theirs[j, hh + m]), "abs_upper") else abs(complex(v - theirs[j, hh + m]))))
            else: worst = max(worst, float(abs(complex(v))))
        # entries only the program has
        for j in range(theirs.shape[0]):
            for m in range(-hh, hh + 1):
                if (j, m) not in mine: worst = max(worst, abs(complex(theirs[j, hh + m])))
    print(f"M {M}: largest |own F - program's F| over every coefficient: {worst:.3e}  (own has {len(FY)} Y and {len(Fc)} c coefficients)")
    print(f"  F_omega own: {complex(Fw)}")
    # Y0 with the weights of the program's block inverse
    b = N.Bounds(cen, a.kin, a.kfar, max(a.Jw, cen.JB + 2)); v = b.v
    B = b.B; JB = cen.JB; up = lambda z: float(abs(complex(z))) * (1 + 1e-15) + float(z.real.rad() + z.imag.rad())
    tot = 0.0
    for (j, m), z in FY.items():
        tot += (v[B.yi(j, m)] if j <= JB and abs(m) <= M and m % 2 else 1.0) * up(z)
    for (p, n), z in Fc.items():
        tot += (a.kin * v[B.nY + p * (M + 2) + (n + M + 1) // 2] if p <= JB else a.kfar) * up(z)
    tot += v[-1] * up(Fw)
    y0p = b.y0(); mine = tot * (1 + 1e-9)
    print(f"  Y0 own {mine:.6e}  program {y0p:.6e}  ratio {mine / y0p:.9f}  (the program multiplies by 1 + 1e-9 and rounds each ball up)")
    rows = max(j for (j, m) in FY); rc = max(p for (p, n) in Fc)
    print(f"  highest row of F_Y {rows}, of F_c {rc} (3J + 1 = {3 * JB + 1})  [{time.time() - t0:.0f} s]")
    ok = worst < 1e-100 and abs(mine / y0p - 1) < 1e-6 and abs(complex(Fw)) < 1e-100
    print("y0 check passes" if ok else "y0 check FAILS"); return 0 if ok else 1



def own_F(ctr):
    """F_Y, F_c of the centre as python-flint balls (sparse dicts), by exact integer products; also the l1 norms"""
    from flint import acb, arb, ctx
    ctx.prec = 900
    M = ctr["M"]; S = ctr["S"]; Yr, Yi, cr, ci, wi = ctr["ints"]
    gi = lambda R, I, H: {(j, m): (R[j][m + H], I[j][m + H]) for j in range(len(R)) for m in range(-H, H + 1) if R[j][m + H] or I[j][m + H]}
    Y = gi(Yr, Yi, M); c = gi(cr, ci, M + 1)

    def pmul(f, g, H):
        out = {}
        for (j1, m1), (a1, b1) in f.items():
            for (j2, m2), (a2, b2) in g.items():
                m = m1 + m2
                if abs(m) > H: continue
                k = (j1 + j2, m); re, im = out.get(k, (0, 0)); out[k] = (re + a1 * a2 - b1 * b2, im + a1 * b2 + b1 * a2)
        return out
    Y2 = pmul(Y, Y, M + 1); Y2c = pmul(Y2, c, M + 1)
    q = lambda sc: arb(2) ** (-sc); toacb = lambda v, sc: acb(arb(v[0]) * q(sc), arb(v[1]) * q(sc)); rho = arb(5) / 128
    Fc = {k: toacb(v, S) for k, v in c.items()}; Fc[(0, 0)] = Fc.get((0, 0), acb(0)) - 1
    for (p1, m), v in Y2c.items():
        k = (p1 + 1, m); Fc[k] = Fc.get(k, acb(0)) - toacb(v, 3 * S) * rho / (p1 + 1) / 4
    up = lambda z: float(abs(complex(z))) * (1 + 1e-15) + float(z.real.rad() + z.imag.rad())
    nY = sum(float(np.hypot(float(a), float(b))) * 2.0 ** -S for a, b in Y.values()) * (1 + 1e-12)
    nc = sum(float(np.hypot(float(a), float(b))) * 2.0 ** -S for a, b in c.values()) * (1 + 1e-12)
    nFc = sum(up(z) for z in Fc.values())
    return dict(nY=nY, nc=nc, nFc=nFc, Y=Y, c=c, S=S)


def my_K(r, nY, nc, w, rho, kin, kfar):
    """the sup of the weighted norm of D^2 F on the ball of radius r, from the pair bounds derived in forecast.md"""
    kmin, kmax = min(kin, kfar), max(kin, kfar); g = 1 / (1 - r / w)
    a, a1, a2 = g, g * g / w, 2 * g ** 3 / w ** 2                   # |A|, |A'|, |A''| on the ball
    b, b1, b2 = g / rho, g * g / (rho * w), 2 * g ** 3 / (rho * w ** 2)
    Ym, cm = nY + r, nc + r / kmin
    YY = kmax * rho * cm / 2                                        # G_c, both directions in Y
    Yc = 2 * a * b * cm / kmin + kmax * rho * Ym / (2 * kmin)
    cc = 2 * a * b * Ym / kmin ** 2
    Yw = (a1 * b + a * b1) * cm ** 2
    cw = 2 * (a1 * b + a * b1) * cm * Ym / kmin
    ww = (a2 * b + 2 * a1 * b1 + a * b2) * cm ** 2 * Ym
    return max(YY, Yc, cc, Yw, cw, ww)


def cmd_original(a):
    import mpmath as mp
    import nk_cut_second as N
    mp.mp.dps = 40
    ctr = load_centre(a.centre); M = ctr["M"]; f = own_F(ctr); w = float(ctr["w"]); rho = 5 / 128
    cen = N.load(a.centre); b = N.Bounds(cen, a.kin, a.kfar, 110); o = b.bounds_Z(); Z = o["Z"]; Y0 = b.y0()
    Aop = max(b.v.max(), 1.0)
    print(f"M {M}: own N(Y) {f['nY']:.9g} (program {b.nY_:.9g}), N(c) {f['nc']:.9g} (program {b.nc:.9g}), |F_c|_1 {f['nFc']:.4e}, omega {w:.12f}")
    # the radii polynomial with the own K
    p = lambda r: Aop * my_K(r, f["nY"], f["nc"], w, rho, a.kin, a.kfar) * r * r - (1 - Z) * r + Y0
    lo, hi = 1e-300, w / 2
    # r_min: the smallest root; r_max: the largest root below omega / 2, by bisection from the minimum of p
    rs = 10.0 ** np.linspace(-30, -0.5, 6000); good = [r for r in rs if p(r) < 0]
    rmin_grid, rmax_grid = min(good), max(good)
    def root(x0, x1):
        for _ in range(200):
            m = (x0 + x1) / 2
            if (p(m) < 0) == (p(x0) < 0): x0 = m
            else: x1 = m
        return x0
    rmax = root(max(good), min(max(good) * 1.5, w / 2)); rmin = root(rmin_grid / 1.5, rmin_grid)
    prog = json.load(open(os.path.join(os.path.dirname(a.centre), f"verify_M{M}.json")))
    print(f"  own radii: r_min {rmin:.4e} r_max {rmax:.4e};  program (4-digit grid): r_min {prog['rmin']:.4e} r_max {prog['rmax']:.4e}")
    okr = rmax >= prog["rmax"] * (1 - 1e-6) and rmin <= prog["rmin"] * (1 + 1e-6) and prog["rmax"] <= rmax * 1.0001 + 1e-30
    # uniqueness without c: x + kmax exp(rho (N(Y) + x)^2 / 4) (rho/4 x (2N(Y) + x) N(c) + |F_c|) <= r_max
    km = max(a.kin, a.kfar); expf = (lambda t: 1.0) if a.mutate == "noexp" else mp.exp
    ok_x = lambda x: x + km * expf(mp.mpf(rho) * (f["nY"] + x) ** 2 / 4) * (mp.mpf(rho) / 4 * x * (2 * f["nY"] + x) * f["nc"] + f["nFc"]) <= prog["rmax"]
    xl, xh = mp.mpf(0), mp.mpf(prog["rmax"])
    for _ in range(200):
        xm = (xl + xh) / 2
        if ok_x(xm): xl = xm
        else: xh = xm
    print(f"  own radius of uniqueness without c: {float(xl):.4e}   program {prog['r_original']:.4e}")
    okx = abs(float(xl) / prog["r_original"] - 1) < 1e-3 and float(xl) >= prog["r_original"] * (1 - 1e-9)
    # planted test of the c map: Y' = Y + delta with |delta|_1 = x; c' from c = 1 + (1/4) C [c [Y'Y']] row by row, up to row R
    from flint import acb, arb
    ctx_prec = 300
    rng = np.random.default_rng(3); H = M + 1
    Yd = {k: (float(np.longdouble(v[0]) * np.ldexp(np.longdouble(1), -f["S"])), float(np.longdouble(v[1]) * np.ldexp(np.longdouble(1), -f["S"]))) for k, v in f["Y"].items()}
    worst = 0.0
    for x in (1e-8, 1e-3, 0.3, 1.0):
        delta = {}
        keys = [(j, m) for j in range(0, 12) for m in range(-M, M + 1) if m % 2]
        wts = rng.random(len(keys)); wts = wts / wts.sum() * x
        for kk, wv in zip(keys, wts): delta[kk] = wv * np.exp(1j * rng.random() * 6.28)
        Yp = np.zeros((a.rows, 2 * M + 1), complex)
        for (j, m), (re, im) in Yd.items(): Yp[j, M + m] += re + 1j * im
        for (j, m), v in delta.items(): Yp[j, M + m] += v
        Y2 = np.zeros((a.rows, 2 * H + 1), complex)
        from scipy.signal import convolve2d
        full = convolve2d(Yp, Yp)[:a.rows]; Y2[:, :] = full[:, M * 2 - H:M * 2 + H + 1] if False else 0
        # harmonics of the product, cut to |nu| <= M + 1
        for nu in range(-H, H + 1): Y2[:, H + nu] = full[:a.rows, 2 * M + nu] if abs(nu) <= 2 * M else 0
        cc = np.zeros((a.rows, 2 * H + 1), complex); cc[0, H] = 1
        for pw in range(1, a.rows):
            t = np.zeros(2 * H + 1, complex)
            for q in range(pw):
                full2 = np.convolve(cc[q], Y2[pw - 1 - q])
                t += full2[H:3 * H + 1]
            cc[pw] = rho / pw / 4 * t
        cbar = np.zeros((a.rows, 2 * H + 1), complex)
        for (j, m), (re, im) in f["c"].items(): cbar[j, H + m] += (re * 2.0 ** -f["S"]) + 1j * (im * 2.0 ** -f["S"])
        actual = np.abs(cc - cbar).sum()
        nYp = f["nY"] + x; bound = float(mp.exp(mp.mpf(rho) * nYp ** 2 / 4) * (rho / 4 * x * (2 * f["nY"] + x) * f["nc"] + f["nFc"]))
        if a.mutate == "noexp": bound /= float(mp.exp(mp.mpf(rho) * nYp ** 2 / 4))
        if a.mutate == "tight": bound /= 100
        print(f"  planted: |Y'-Y|_1 = {x:g}: |c' - c|_1 = {actual:.6e}  bound {bound:.6e}  ratio {actual / bound:.4f}")
        worst = max(worst, actual / bound)
    ok = okr and okx and worst <= 1
    print("original check passes" if ok else "original check FAILS"); return 0 if ok else 1



def resid_ints(M, S, Y, c, wi):
    """F_Y, F_c of the centre given as sparse dicts of Gaussian integers on the grid 2^-S: F as dicts of python-flint balls"""
    from flint import acb, arb, ctx
    ctx.prec = 900
    def pmul(f, g, H):
        out = {}
        for (j1, m1), (a1, b1) in f.items():
            for (j2, m2), (a2, b2) in g.items():
                m = m1 + m2
                if abs(m) > H: continue
                k = (j1 + j2, m); re, im = out.get(k, (0, 0)); out[k] = (re + a1 * a2 - b1 * b2, im + a1 * b2 + b1 * a2)
        return out
    q = lambda sc: arb(2) ** (-sc); toacb = lambda v, sc: acb(arb(v[0]) * q(sc), arb(v[1]) * q(sc))
    P1 = pmul(c, Y, M); Y2 = pmul(Y, Y, M + 1); Y2c = pmul(Y2, c, M + 1)
    w = arb(wi) * q(S); rho = arb(5) / 128; Z = {}
    for (t, m), v in P1.items():
        if t >= 1: Z[(t - 1, m)] = acb(2 * t) / acb(2 * t, arb(m) * w) / rho * toacb(v, 2 * S)
    cA = {k: toacb(v, S) for k, v in c.items()}; P2 = {}
    for (j1, m1), v1 in cA.items():
        for (j2, m2), v2 in Z.items():
            m = m1 + m2
            if abs(m) <= M: P2[(j1 + j2, m)] = P2.get((j1 + j2, m), acb(0)) + v1 * v2
    FY = {k: toacb(v, S) for k, v in Y.items()}
    for (j, m), v in P2.items(): FY[(j, m)] = FY.get((j, m), acb(0)) - v / acb(2 * j + 1, arb(m) * w)
    Fc = dict(cA); Fc[(0, 0)] = Fc.get((0, 0), acb(0)) - 1
    for (p1, m), v in Y2c.items(): Fc[(p1 + 1, m)] = Fc.get((p1 + 1, m), acb(0)) - toacb(v, 3 * S) * rho / (p1 + 1) / 4
    return FY, Fc


def cmd_deriv(a):
    """the columns of DG by a central difference of the exact residual with step 2^-128, against the own convolution columns"""
    need_longdouble()
    from flint import arb
    ctr = load_centre(a.centre); M = ctr["M"]; S = ctr["S"]; Yr, Yi, cr, ci, wi = ctr["ints"]
    gi = lambda R, I, H: {(j, m): (R[j][m + H], I[j][m + H]) for j in range(len(R)) for m in range(-H, H + 1) if R[j][m + H] or I[j][m + H]}
    Y0d = gi(Yr, Yi, M); c0d = gi(cr, ci, M + 1); J = len(Yr) - 1
    own = Own(ctr, 1.001 if a.mutate == "plant" else 1.0); rng = random.Random(a.seed); worst = 0.0
    cases = [("Y", 0, 1), ("Y", 0, -M), ("c", 0, 0), ("c", 0, M + 1)]
    for kind, H, par in (("Y", M, 1), ("c", M + 1, 0)):
        hs = [m for m in range(-H, H + 1) if m % 2 == par]
        cases += [(kind, rng.choice([1, 2, 5, 17, 30, J - 1, J, J + 1, J + 5, 3 * J]), rng.choice(hs)) for _ in range(a.count)]
    cases.append(("w", 0, 0))
    def fd(kind, j0, m0):
        out = []
        for sg in (1, -1):
            Yd, cd, w1 = dict(Y0d), dict(c0d), wi
            if kind == "Y": Yd[(j0, m0)] = tuple(x + (sg if i == 0 else 0) for i, x in enumerate(Yd.get((j0, m0), (0, 0))))
            elif kind == "c": cd[(j0, m0)] = tuple(x + (sg if i == 0 else 0) for i, x in enumerate(cd.get((j0, m0), (0, 0))))
            else: w1 = wi + sg
            out.append(resid_ints(M, S, Yd, cd, w1))
        h = arb(2) ** (-S)
        d = lambda i, k: (out[0][i].get(k, 0) - out[1][i].get(k, 0)) / (2 * h) if k in out[0][i] or k in out[1][i] else 0
        return {i: {k: (out[0][i][k] - out[1][i][k]) / (2 * h) for k in set(out[0][i]) | set(out[1][i]) if k in out[0][i] and k in out[1][i]} for i in (0, 1)}
    for kind, j0, m0 in cases:
        dF = fd(kind, j0, m0)
        if kind == "w": dY, dc = own.omega(), RA(0, np.zeros((1, 2 * M + 3), np.clongdouble))
        else: dY, dc = own.column(kind, j0, m0)
        # DG e = e - dF (the omega column: DG e = -dF)
        err = 0.0
        for idx, x, H in ((0, dY, M), (1, dc, M + 1)):
            seen = set()
            for k, v in dF[idx].items():
                j, m = k
                mine = x.a[j - x.r0, H + m] if 0 <= j - x.r0 < x.a.shape[0] and abs(m) <= H else 0
                e_part = 1.0 if (kind == ("Y" if idx == 0 else "c") and k == (j0, m0)) else 0.0
                fdval = complex(e_part - v) if kind != "w" else complex(-v)
                err = max(err, abs(fdval - complex(mine))); seen.add(k)
            for i in range(x.a.shape[0]):
                for m in range(-H, H + 1):
                    if (x.r0 + i, m) not in seen and abs(x.a[i, H + m]) > 1e-12 and m % 2 == (1 if idx == 0 else 0):
                        err = max(err, float(abs(x.a[i, H + m])))
        worst = max(worst, err)
        print(f"  {kind} ({j0:3d}, {m0:3d}): largest |central difference - own column| over every row: {err:.2e}")
    print("derivative check passes" if worst < 1e-15 else "derivative check FAILS"); return 0 if worst < 1e-15 else 1



def block_dg(own, ix, kfar=16.0):
    """DG on the block as a dense matrix, the omega column included"""
    M, J = own.M, ix.J
    DG = np.zeros((ix.n, ix.n), np.clongdouble)
    cols = [("Y", j, m) for j in range(J + 1) for m in range(-M, M + 1) if m % 2] + [("c", p, n) for p in range(J + 1) for n in range(-M - 1, M + 2) if n % 2 == 0]
    for k, (kind, j0, m0) in enumerate(cols):
        dY, dc = own.column(kind, j0, m0); DG[:, k] = ix.vec(dY, dc)
    om = own.omega(); DG[:ix.nY, -1] = ix.vec(om, RA(0, np.zeros((1, 2 * M + 3), np.clongdouble)))[:ix.nY]
    return DG


def cmd_kcheck(a):
    """a numerical necessary condition for Z2: the block part of |A (DF(x) - DF(xbar))| at points of the ball of radius r against Aop K(r) r"""
    need_longdouble()
    import nk_cut_second as N
    cen = N.load(a.centre); ctr = load_centre(a.centre); M = ctr["M"]; J = cen.JB
    b = N.Bounds(cen, a.kin, a.kfar, 110); Aw = b.Aw.astype(np.clongdouble); ix = Index(M, J)
    d = np.concatenate([np.ones(ix.nY), np.full(ix.nC, a.kin), [1.0]]).astype(np.longdouble)
    own0 = Own(ctr); D0 = block_dg(own0, ix); w = float(ctr["w"]); rho = 5 / 128
    r = a.r if a.r else float(json.load(open(os.path.join(os.path.dirname(a.centre), f"verify_M{M}.json")))["rmax"])
    Aop = max(b.v.max(), 1.0); K = my_K(r, b.nY_, b.nc, w, rho, a.kin, a.kfar)
    rng = np.random.default_rng(a.seed); worst = 0.0
    shape_Y, shape_c = ctr["Y"].shape, ctr["c"].shape
    for name in [n for n in ("omega+", "omega-", "Y", "c", "mixed", "Y(0,1)", "Y(1,-3)", "c(1,0)", "c(2,2)", "c(5,-2)") if not a.only or n in a.only.split(";")]:
        dY = np.zeros(shape_Y, np.clongdouble); dc = np.zeros(shape_c, np.clongdouble); dw = np.longdouble(0)
        if name in ("omega+", "omega-"): dw = np.longdouble(r) * (1 if name == "omega+" else -1)
        elif name[0] in "Yc" and "(" in name:
            j, m = (int(x) for x in name[2:-1].split(","))
            if name[0] == "Y": dY[j, M + m] = r
            else: dc[j, M + 1 + m] = r / a.kin
        else:
            # Y_(0, mu) and c_(1, nu) directions of norm r (weight 1 for Y, 4 for c in the block)
            wy = 1.0 if name != "mixed" else 1 / 3; wc = 1.0 if name != "mixed" else 1 / 3
            if name in ("Y", "mixed"):
                v = rng.normal(size=(shape_Y[0], shape_Y[1])) + 1j * rng.normal(size=shape_Y); v[:, ::2] = 0; v[J + 1:] = 0
                dY = (v / np.abs(v).sum() * r * wy).astype(np.clongdouble)
            if name in ("c", "mixed"):
                v = rng.normal(size=shape_c) + 1j * rng.normal(size=shape_c); v[:, 1::2] = 0; v[J + 1:] = 0; v[0] = 0
                dc = (v / (np.abs(v).sum() * a.kin) * r * wc).astype(np.clongdouble)
            if name == "mixed": dw = np.longdouble(r / 3)
        own1 = Own(ctr, 1.0, ctr["Y"] + dY, ctr["c"] + dc, ctr["w"] + dw)
        D1 = block_dg(own1, ix); dD = (D1 - D0) * (d[:, None] / d[None, :])
        act = float(np.abs(Aw @ dD).sum(0).max()); bound = Aop * K * r
        worst = max(worst, act / (bound / (1 if a.mutate != "tightK" else 1e5)))
        print(f"  direction {name:7s}: block part of |A (DF(x) - DF(xbar))| = {act:.4e}  against Aop K(r) r = {bound:.4e}  ratio {act / bound:.4f}")
    ok = worst <= 1
    print("K check passes (a necessary condition: the bound covers these points)" if ok else "K check FAILS"); return 0 if ok else 1



def cmd_selftest(a):
    """every check on the centre of M = 3 in DIR, then each with its --mutate, which must exit 1"""
    import subprocess, time
    me = os.path.abspath(__file__); c3 = os.path.join(a.dir, "centre_M3.json")
    plan = [("lemma --M 3", []), ("lemma --M 9", []), ("y0 --centre " + c3, ["dropend"]), ("columns --centre " + c3, ["plant", "tightround"]),
            ("original --centre " + c3, ["noexp", "tight"]), ("deriv --centre " + c3 + " --count 3", ["plant"]), ("kcheck --centre " + c3, ["tightK"])]
    plan[0] = ("lemma --M 3", ["swap", "oneshot", "ximix", "cutlate", "vshift", "frho"])
    if not os.path.exists(c3):
        subprocess.run([sys.executable, os.path.join(os.path.dirname(me), "nk_cut_second.py"), "table", "--Ms", "3",
                        "--dir", a.dir, "--csv", os.path.join(a.dir, "table.csv")], check=True)
    bad = 0
    for cmd, muts in plan:
        for mu in [None] + muts:
            t = time.time(); args = [sys.executable, me] + cmd.split() + (["--mutate", mu] if mu else [])
            rc = subprocess.run(args, capture_output=True, text=True).returncode
            want = 1 if mu else 0; ok = rc == want; bad += not ok
            print(f"{'ok ' if ok else 'BAD'} exit {rc} (want {want}) {time.time() - t:5.1f} s  {' '.join(x if not x.startswith('/') else os.path.basename(x) for x in cmd.split())} {'--mutate ' + mu if mu else ''}", flush=True)
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0]); sub = ap.add_subparsers(dest="cmd", required=True)
    l = sub.add_parser("lemma"); l.add_argument("--M", type=int, default=3); l.add_argument("--N", type=int, default=9)
    l.add_argument("--trials", type=int, default=3); l.add_argument("--seed", type=int, default=1)
    l.add_argument("--skip-code", action="store_true")
    l.add_argument("--mutate", choices=["swap", "oneshot", "ximix", "cutlate", "vshift", "frho"])
    y = sub.add_parser("y0"); y.add_argument("--centre", required=True); y.add_argument("--Jw", type=int, default=110)
    y.add_argument("--kin", type=float, default=4.0); y.add_argument("--kfar", type=float, default=16.0); y.add_argument("--mutate", choices=["dropend"])
    g = sub.add_parser("original"); g.add_argument("--centre", required=True); g.add_argument("--kin", type=float, default=4.0)
    g.add_argument("--kfar", type=float, default=16.0); g.add_argument("--rows", type=int, default=260); g.add_argument("--mutate", choices=["noexp", "tight"])
    dd = sub.add_parser("deriv"); dd.add_argument("--centre", required=True); dd.add_argument("--count", type=int, default=6); dd.add_argument("--seed", type=int, default=2)
    dd.add_argument("--mutate", choices=["plant"])
    k = sub.add_parser("kcheck"); k.add_argument("--centre", required=True); k.add_argument("--kin", type=float, default=4.0)
    k.add_argument("--kfar", type=float, default=16.0); k.add_argument("--r", type=float, default=0.0); k.add_argument("--seed", type=int, default=5)
    k.add_argument("--mutate", choices=["tightK"]); k.add_argument("--only", default="")
    st = sub.add_parser("selftest"); st.add_argument("--dir", required=True)
    c = sub.add_parser("columns"); c.add_argument("--centre", required=True); c.add_argument("--Jw", type=int, default=110)
    c.add_argument("--kin", type=float, default=4.0); c.add_argument("--kfar", type=float, default=16.0)
    c.add_argument("--per-class", type=int, default=40); c.add_argument("--all-window", action="store_true")
    c.add_argument("--mutate", choices=["plant", "tightround"])
    a = ap.parse_args()
    return {"lemma": cmd_lemma, "columns": cmd_columns, "y0": cmd_y0, "original": cmd_original, "deriv": cmd_deriv, "kcheck": cmd_kcheck, "selftest": cmd_selftest}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
