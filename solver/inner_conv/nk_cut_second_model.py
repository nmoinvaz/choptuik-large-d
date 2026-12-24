#!/usr/bin/env python3
"""The M-harmonic model of Theorem A and the system nk_cut_second.py certifies have the same series at the center.

System 1, proof/A_lemmas_M.md section 1, in z = xi^2 with Q = V + (1+s)P, W = V + [(C-1)Q], E = [P P]/2, s = i mu omega:
    2z P' = W,   2 C' = [C E],   2z^2 V' = V + [(C-1)Q] + [(C-1)W] + z (-(2+s)Q - (1+s)W + [[C E] P]).
System 2, proof/A_cut_second.md section 2, with T = u d/du:
    (2T+1+s)Y = [cZ],   u(2T+2+s)Z = 2T[cY],   2Tc = [c u [Y Y]/2].
D, P, Q, Y, Z have odd |mu| <= M, C, E, c have even |nu| <= M+1, and [] is the cut to the result's harmonics.
The claim is P = Y, Q = Z, C = c, coefficient by coefficient up to u^J, in exact Gaussian rationals.

    python3 nk_cut_second_model.py [--M=1,3,5,9] [--J=12] [--points=3]
    --mutate=early|late [--product=cZ|cY|YY|cE]  one product of system 2 cut one harmonic too early or too late
    --mutate=swap|oneshot    system 1 with [C [E P]], or with the triple product cut once
    --no-code                skip the comparison of system 1 with lemma6_usys_M.rhs_gen_M (ball arithmetic)
Exit status 0 only when every comparison agrees."""
import argparse
import os
import random
import sys

from flint import acb, acb_series, arb, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))


class G:
    """a Gaussian rational"""
    __slots__ = ("r", "i")

    def __init__(s, r=0, i=0): s.r, s.i = fmpq(r), fmpq(i)

    def __add__(a, b): b = gauss(b); return G(a.r + b.r, a.i + b.i)

    def __sub__(a, b): b = gauss(b); return G(a.r - b.r, a.i - b.i)

    def __neg__(a): return G(-a.r, -a.i)

    def __mul__(a, b): b = gauss(b); return G(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r)

    def __truediv__(a, b):
        b = gauss(b); d = b.r * b.r + b.i * b.i
        return G((a.r * b.r + a.i * b.i) / d, (a.i * b.r - a.r * b.i) / d)

    def __eq__(a, b): return a.r == b.r and a.i == b.i

    __radd__, __rmul__ = __add__, __mul__

    def acb(a): return acb(arb(a.r), arb(a.i))


def gauss(x): return x if isinstance(x, G) else G(x)


def odd(M): return [m for m in range(-M, M + 1) if m % 2]


def even(M): return [n for n in range(-M, M + 1) if n % 2 == 0]


def prod(a, b, out):
    return {k: sum((a[i] * b[k - i] for i in a if k - i in b), G()) for k in out}


def conv(a, b, n, out, first=0):
    """coefficient n of the product of two series of harmonic vectors, cut to out"""
    r = {k: G() for k in out}
    for i in range(first, n + 1):
        t = prod(a[i], b[n - i], out)
        for k in out: r[k] = r[k] + t[k]
    return r


def data(M, rng):
    """omega and the start values P_0 = 2F: F_1 = -iA/2, F_nu = -i B_nu/2 + C_nu/2, F_-nu = conj F_nu"""
    q = lambda: fmpq(rng.randint(-30, 30) or 7, rng.randint(5, 23))
    w = fmpq(rng.randint(20, 90), rng.randint(17, 41))
    A = q(); P0 = {1: G(0, -A), -1: G(0, A)}
    for nu in range(3, M + 1, 2):
        B, C = q(), q(); P0[nu] = G(C, -B); P0[-nu] = G(C, B)
    return w, P0


def system1(M, J, w, P0, mutate=None):
    o, e = odd(M), even(M + 1)
    s = {m: G(0, m * w) for m in o}
    zero = {m: G() for m in o}
    P, V, C = [dict(P0)], [dict(zero)], [{n: G(int(n == 0)) for n in e}]
    Q = [{m: P0[m] * (1 + s[m]) for m in o}]
    W = [dict(zero)]                                     # W_0 = V_0 + [(C_0 - 1) Q_0] = 0
    E, CE, T = [], [], []
    Cm1 = [{n: G() for n in e}]
    for j in range(1, J + 1):
        # coefficient j-1 of E = [P P]/2, [C E] and [[C E] P]
        E.append({k: v / 2 for k, v in conv(P, P, j - 1, e).items()})
        CE.append(conv(C, E, j - 1, e))
        if mutate == "swap":                             # [C [E P]]
            EP = [conv(E, P, n, o) for n in range(j)]
            T.append(conv(C, EP, j - 1, o))
        elif mutate == "oneshot":                        # [C E P], cut once
            wide = [{k: v / 2 for k, v in conv(P, P, n, even(2 * M)).items()} for n in range(j)]
            CEw = [conv(C, wide, n, even(3 * M + 1)) for n in range(j)]
            T.append(conv(CEw, P, j - 1, o))
        else:
            T.append(conv(CE, P, j - 1, o))
        C.append({n: CE[j - 1][n] / (2 * j) for n in e})
        Cm1.append(C[j])
        CQ = conv(Cm1[:j + 1], Q + [zero], j, o, first=1)    # [(C-1) Q]_j, which uses Q_0 .. Q_(j-1)
        CW = conv(Cm1[:j + 1], W + [zero], j, o, first=1)
        V.append({m: V[j - 1][m] * (2 * (j - 1)) - CQ[m] - CW[m] + (2 + s[m]) * Q[j - 1][m]
                  + (1 + s[m]) * W[j - 1][m] - T[j - 1][m] for m in o})
        P.append({m: (V[j][m] + CQ[m]) / (2 * j) for m in o})
        Q.append({m: V[j][m] + (1 + s[m]) * P[j][m] for m in o})
        W.append({m: V[j][m] + CQ[m] for m in o})
    return dict(P=P, V=V, Q=Q, C=C)


def system2(M, J, w, P0, mutate=None, product="cY"):
    cuts = dict(cZ=M, cY=M, YY=M + 1, cE=M + 1)
    if mutate in ("early", "late"):
        cuts[product] += -2 if mutate == "early" else 2
    hZ, hY, hE, hc = (cuts[k] for k in ("cZ", "cY", "YY", "cE"))
    o = odd(max(M, hZ, hY)); s = {m: G(0, m * w) for m in odd(max(cuts.values()) + 2)}   # Y, Z keep what a late cut adds
    P0 = {m: P0.get(m, G()) for m in o}
    Y = [dict(P0)]
    c = [{n: G(int(n == 0)) for n in even(max(hc, 0))}]
    Z = [{m: (1 + s[m]) * P0[m] for m in o}]             # (1+s) Y_0 = [c_0 Z_0] = Z_0
    E = []
    for j in range(J):
        E.append({k: v / 2 for k, v in conv(Y, Y, j, even(hE) if hE >= 0 else []).items()})
        cE = conv(c, E, j, even(max(hc, 0)))
        c.append({n: cE[n] / (2 * (j + 1)) for n in cE})
        # u^(j+1) of the second equation: (2j+2+s) Z_j = 2(j+1) [cY]_(j+1)
        cY = conv(c, Y + [{}], j + 1, odd(hY), first=1)
        Y.append({m: (2 * j + 2 + s[m]) * Z[j][m] / (2 * j + 2) - cY.get(m, G()) for m in o})
        # u^(j+1) of the first: (2j+3+s) Y_(j+1) = [cZ]_(j+1)
        cZ = conv(c, Z + [{}], j + 1, odd(hZ), first=1)
        Z.append({m: (2 * j + 3 + s[m]) * Y[j + 1][m] - cZ.get(m, G()) for m in o})
    return dict(Y=Y, Z=Z, c=c)


def differ(a, b, M, J):
    """the first coefficient on which the two systems disagree, or None"""
    for j in range(J + 1):
        for x, y, keys in (("P", "Y", odd(M)), ("Q", "Z", odd(M)), ("C", "c", even(M + 1))):
            for m in keys:
                if not a[x][j][m] == b[y][j].get(m, G()):
                    return f"{x}/{y} at u^{j}, harmonic {m}"
    return None


def code_check(M, J, w, a):
    """system 1 in lemma6_usys_M.rhs_gen_M, the right-hand side Theorem A(M) integrates (u = 1/z, d/du = -z^2 d/dz)"""
    sys.path.insert(0, os.path.join(HERE, "..", "proof"))
    import lemma6_usys_M as L
    ctx.prec, ctx.cap = 2000, J + 1
    o, e = odd(M), even(M + 1)
    ser = lambda key, m, f=1, shift=0: acb_series([(a[key][j][m] * f - (shift if j == 0 else 0)).acb() for j in range(J + 1)])
    Y = [ser("P", m) for m in o] + [ser("V", m) for m in o] + [ser("C", n, L.KAPPA, L.KAPPA * int(n == 0)) for n in e]
    rhs = L.rhs_gen_M(M, Y, acb_series([0, 1]), arb(w), acb_series([0]))
    worst, size = arb(0), arb(0)
    for y, f in zip(Y, rhs):
        for k in range(J + 1):
            lhs = -(k - 1) * y[k - 1] if k >= 2 else acb(0)
            d = lhs - f[k]
            if not d.contains(0):
                return False, abs(d).abs_upper(), None
            worst = worst.max(abs(d).abs_upper())
            size = size.max(abs(f[k]).abs_lower())
    return True, worst, size


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--M", default="1,3,5,9"); ap.add_argument("--J", type=int, default=12)
    ap.add_argument("--points", type=int, default=3); ap.add_argument("--seed", type=int, default=360)
    ap.add_argument("--mutate", choices=["early", "late", "swap", "oneshot"])
    ap.add_argument("--product", choices=["cZ", "cY", "YY", "cE"], default="cY")
    ap.add_argument("--no-code", action="store_true")
    a = ap.parse_args()
    bad = 0
    for M in map(int, a.M.split(",")):
        rng = random.Random(a.seed + M)
        for k in range(a.points):
            w, P0 = data(M, rng)
            one = system1(M, a.J, w, P0, a.mutate if a.mutate in ("swap", "oneshot") else None)
            two = system2(M, a.J, w, P0, a.mutate if a.mutate in ("early", "late") else None, a.product)
            d = differ(one, two, M, a.J)
            bits = max(one["P"][a.J][1].r.p.bit_length(), one["P"][a.J][1].i.p.bit_length())
            line = f"M {M} point {k} (omega {w}): systems 1 and 2 " + (f"DIFFER: {d}" if d else f"agree to u^{a.J} "
                   f"({a.J + 1} coefficients, numerators of P[u^{a.J}, 1] up to {bits} bits)")
            if d: bad += 1
            if k == 0 and not a.no_code:
                ok, worst, size = code_check(M, a.J, w, one)
                line += "; rhs_gen_M " + (f"agrees (|diff| <= {worst.str(2, radius=False)}, largest term {size.str(2, radius=False)})" if ok
                                          else f"DIFFERS (|diff| up to {worst.str(2, radius=False)})")
                if not ok: bad += 1
            print(line, flush=True)
    print("same model" if not bad else f"NOT the same: {bad} failed comparisons")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
