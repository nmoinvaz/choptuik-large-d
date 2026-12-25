#!/usr/bin/env python3
"""no_echo_whole_D.py [--n=33:60] [--csv=FILE] [--append] [--mutate=index|linear|tail]: S(n) is not 0 at whole n = D - 2, by ball arithmetic (Theorem C of
notes/NO_ECHO_WHOLE_D.md). With T = w + psi = sum t_i w^i, t_1 = 2, t_i = a_i, the recursion of Theorem 2 at epsilon = 0 is

    a_j = -a_(j-1) + q ( (j+1)/3 [T^3]_(j+1) - [T^2]_j ) = (4qj - 1) a_(j-1) + q rest_j,    q = 1/n,
and every product in rest_j has all its indices <= j - 2.
1. t_i for i <= J as balls.   2. Claim: |r_j - (4qj - 1)| <= E for all j > J, r_j = a_j/a_(j-1), with l_j = 4qj - 1 - E > 0. By induction |rest_j/a_(j-1)| <= X_j:
J < j < 2J:  X_j from the cube and the square of V = sum v_i w^i, v_i = |t_i| up to J, then v_i = l_i v_(i-1) (two of three indices are <= J, the third is divided by a_(j-1)).
j >= 2J:     X_j <= Y + Z. Y is the sum at j = 2J with |a_m/a_(j-1)| <= prod 1/w_i, w the largest nondecreasing sequence below r_i and l_i: each term falls when m and j go up by
             one. Z is the sum of the terms with two equal largest indices, which enter later, twice since either of the two may be the one that grows: geometric in both directions, with ratios g1 and g2 as computed.
PASS: q max X_j <= E and q (Y + Z) <= E, all in balls. Then a_j keeps the sign of a_J, S(n) has that sign, and it is not 0.
From n = 5 on the sign must also be the forecast of no_echo_late.py: + for n = 0, 3 mod 4, - for n = 1, 2 mod 4.
Controls that must fail: n = 4 (S(4) = 0: a_j = 0 there); --mutate=tail stops at J = 1.2 n; by the forecast, --mutate=index (forgets the terms with an index 2) and
linear (flips the sign of -a_(j-1)), at n = 50 to 53."""
import csv
import math
import sys
import time

from flint import arb, arb_poly, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mut = kw.get("mutate")


def series(n, J, prec, B=48):
    """t_0..t_J as balls; products with both indices below the current block come from polynomial products"""
    ctx.prec = prec; q = arb(1) / n; Z = arb(0); t = [Z, arb(2)]; c = [Z, Z]; base = 1; P2 = P3 = None; lin = 1 if mut == "linear" else -1
    for j in range(2, J + 1):
        if j >= 2 * B and j % B == 0:
            base = j; pt = arb_poly(t); P2, P3 = pt * pt, pt * arb_poly(c)
        s = d = Z
        if base == 1:
            for p in range(1, j): s += t[p] * t[j - p]
            c.append(s)
            for p in range(1, j): d += t[p] * c[j + 1 - p]
        else:
            for p in range(base, j): s += t[p] * t[j - p]
            c.append(P2[j] + 2 * s)
            for p in range(base, j): d += t[p] * c[j + 1 - p]
            for l in range(base, j + 1): d += c[l] * t[j + 1 - l]
            d += P3[j + 1]
        if mut == "index" and j > 4: d -= 6 * t[1] * t[2] * t[j - 2]
        t.append(lin * (t[j - 1] if j > 2 else arb(1)) + q * ((j + 1) * d / 3 - c[j]))
    return t


def up(x): return x.abs_upper()


def certify(n):
    """(ok, sign, J, prec, E, worst q X_j, q (Y + Z)); None in place of the bounds if the start already fails"""
    J = math.ceil(1.2 * n) if mut == "tail" else math.ceil(2.3 * n) + 40; prec = int(3.8 * n) + 260; t = series(n, J, prec); sg = 1 if t[J] > 0 else -1 if t[J] < 0 else 0
    ctx.prec = 96; q = arb(1) / n; v = [abs(+x) for x in t]; v[0] = arb(0); lo = [x.abs_lower() for x in t]; M0 = (2 * J + 1) // 3
    if not all(x > 0 for x in lo[M0 - 1:]) or not all((t[i] > 0) == (sg > 0) for i in range(M0 - 1, J + 1)): return False, sg, J, prec, None, None, None
    E = arb(3)                                                                              # any E with l_(J+1) > 0 may be tried
    l = lambda i: 4 * q * i - 1 - E
    if not l(J + 1) > 0: return False, sg, J, prec, E, None, None
    for i in range(J + 1, 2 * J + 3): v.append(l(i) * v[-1])
    V = arb_poly(v[:2 * J + 2]); V2 = V * V; V3 = V2 * V; X = arb(0)
    for j in range(J + 1, 2 * J):
        x = ((arb(j + 1) / 3) * (V3[j + 1] - 12 * v[j - 1]) + V2[j] - 4 * v[j - 1]) / v[j - 1]; X = X if X > x else x.upper()
    w = [None] * (2 * J + 2); w[2 * J + 1] = l(2 * J + 1)                                      # nondecreasing lower sequence of the ratios
    for i in range(2 * J, M0 - 1, -1):
        r = (lo[i] / v[i - 1]).lower() if i <= J else l(i).lower(); w[i] = r if r < w[i + 1] else w[i + 1]
    j = 2 * J; A = arb_poly(v[:J + 1]); A2 = A * A; Y, pr = arb(0), arb(1)                       # l = p + s, m = j + 1 - l >= (j+1)/3
    for k in range(3, 2 * (j + 1) // 3 + 1): pr = pr / w[j + 2 - k]; Y += A2[k] * pr
    Y = up(Y * (j + 1) * (1 + arb(1) / (2 * (j + 1)))); p0 = (2 * J + 4) // 3; Z = arb(0); U = [up(x) for x in t] + [up(t[J]) * (4 * q * (J + 1) - 1 + E)]
    hi = [up(t[M + 1]) / lo[M] / l(2 * J + 1) for M in range(p0, J)] + [(4 * q * (J + 1) - 1 + E) / l(2 * J)]; g = arb(0)
    for x in hi: g = g if g > x else x.upper()
    g1, g2 = g ** 2 * (1 + arb(1) / J), g ** 3 * (1 + arb(2) / J)
    if not (g1 < 1 and g2 < 1): return False, sg, J, prec, E, q * X, None
    for p in range(1, p0 + 1):
        M = max(p, (2 * J + 3 - p) // 2); k = p + 2 * M - 1; Z += 2 * (k + 2) * U[p] * U[M] ** 2 / v[k - 1] / (1 - g1) / (1 - g2 if p == p0 else 1)
    x, y = up(q * X), up(q * (Y + Z)); return bool(x < E and y < E), sg, J, prec, E, x, y


if __name__ == "__main__":
    a = kw.get("n", "33:60").split(":"); bad = 0; t0 = time.time(); f = open(kw["csv"], "a" if "append" in kw else "w", newline="") if "csv" in kw else None
    out = csv.writer(f, lineterminator="\n") if f else None
    if f and "append" not in kw: out.writerow(["D", "n", "sign", "J", "bits", "bound_J_2J", "bound_2J_up", "certified"])
    for n in range(int(a[0]), int(a[-1]) + 1):
        ok, sg, J, prec, E, x, y = certify(n); fc = 0 if n < 5 else 1 if n % 4 in (0, 3) else -1; good = ok and fc in (0, sg); bad += not good
        r = [n + 2, n, "+" if sg > 0 else "-" if sg < 0 else "?", J, prec] + ["" if u is None else f"{float(u):.3f}" for u in (x, y)] + ["yes" if good else "no"]
        if f: out.writerow(r); f.flush()
        if n % int(kw.get("show", 1)) == 0 or not good:
            print(f"n {n:5d}  D {n + 2:5d}  sign {r[2]} (forecast {'+' if fc > 0 else '-' if fc else 'none'})  J {J}  bits {prec}  bounds {r[5]} {r[6]} of 3  {'certified' if good else 'NOT certified'}  {time.time() - t0:.1f} s", flush=True)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
