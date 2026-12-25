#!/usr/bin/env python3
"""no_echo_every_D.py [--D=5,6,...] [--J=300] [--csv=FILE] [--mutate=tail|sign]: the finite part of the proof that at dimension D the solutions without an
echo that are smooth at the light cone are infinitely many (notes/NEW_MATH.md, second theorem).

With q = 1/n, n = D - 2, the cone's series psi = sum a_j w^j has the limit N -> infinity
    a_1 = 1,  a_j = -a_(j-1) + q [(w + psi)^2 psi']_j = (4qj - 1) a_(j-1) + rest_j.
Checked in ball arithmetic: ratios a_i/a_(i-1) lie in [2qi, 6qi] for I0 <= i <= J with J >= 3 I0, |a_i| <= K (6q)^i i! for i <= J, and
1 + 2880 q^3 K^2 < 2qJ. For j > J the two bounds give |rest_j/a_(j-1)| <= 12 q^3 K^2 (j-2) T_j with T_j = tail(j) <= 240/(j-1) for all j >= 300 (the
text proves it; here it is evaluated for 300 <= j <= 900 as a check of the algebra), so the ratios stay in the band for all j and the a_j keep one sign. At D = 6 the limit is psi = w exactly and the first order in
1/N is used: b_j = (j-1) b_(j-1), b_2 = -1/2. Last, the exact rational signs of R_k at N = k are compared, k <= 60 (a check, not part of the proof).
--zeros=HI lists the real n < HI where the limit's late sign changes (order 90, not a proof). --mutate=tail multiplies K by 40; --mutate=sign compares with the sign at the next dimension
(fails at D = 5; D = 7 and 8 share their sign). Both must fail."""
import csv
import sys
from fractions import Fraction as Fr

from flint import arb, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))
ctx.prec = 1200


def limit(n, J):
    q = arb(1) / n; a, t, t2 = [arb(0), arb(1)], [arb(0), arb(2)], [arb(0), arb(0), arb(4)]
    for k in range(2, J + 1):
        a.append(-a[k - 1] + q * sum((t2[i] * ((k - i + 1) * a[k - i + 1]) for i in range(2, k + 1)), arb(0))); t.append(a[k])
        t2.append(sum((t[i] * t[k + 1 - i] for i in range(1, k + 1)), arb(0)))
    return a


def first_order(J):
    """D = 6: a_j = (j == 1) + eps b_j + O(eps^2), from the recursion with 1/N = eps kept to first order"""
    b = [Fr(0), Fr(1)]
    for j in range(2, J + 1): b.append((Fr(1, 2) - 2 + (-b[1] + 2 * b[1])) if j == 2 else (j - 1) * b[j - 1])
    return b


def tail(j, fac):
    """sum over l = p + s of 3^l (number of pairs) p! s! m!/(j-1)!, m = j + 1 - l >= p, s"""
    S = arb(0)
    for l in range(3, 2 * (j + 1) // 3 + 1):
        m = j + 1 - l; S += arb(3)**l * (arb("3.1") * fac[l - 1] if l <= m + 1 else l * fac[l - m] * fac[m]) * fac[m] / fac[j - 1]
    return S


def R_signs(n, k1):
    """exact signs of the obstruction R_k at N = k"""
    out = {}
    for k in range(n // 2 + 1, k1 + 1):
        N = k
        if N < 2: continue
        ka = Fr(2 * N, n) - 1; a, t, t2 = [Fr(0), Fr(N, N - 1)], [Fr(0), 1 + Fr(N, N - 1)], [Fr(0), Fr(0), (1 + Fr(N, N - 1))**2]
        for i in range(2, k + 1):
            v = (i - 1 - 2 * N) * a[i - 1] + ka * sum(t2[h] * (i - h + 1) * a[i - h + 1] for h in range(2, i + 1))
            if i == k: out[k] = (v > 0) - (v < 0); break
            a.append(v / (2 * (N - i))); t.append(a[i]); t2.append(sum(t[h] * t[i + 1 - h] for h in range(1, i + 1)))
    return out


if __name__ == "__main__":
    if "zeros" in kw:
        f = lambda v: limit(arb(v), 90)[90] > 0; xs = [Fr(101, 100) + Fr(i, 10) for i in range(int(10 * float(kw["zeros"])) - 10)]; g = [f(arb(x.numerator) / x.denominator) for x in xs]
        for x, y, p, r in zip(xs, xs[1:], g, g[1:]):
            if p == r: continue
            for _ in range(34): z = (x + y) / 2; x, y = (z, y) if f(arb(z.numerator) / z.denominator) == p else (x, z)
            print(f"n = {float(x):.8f}  D = {float(x) + 2:.8f}")
        sys.exit(0)
    J = int(kw.get("J", 300)); Ds = [int(v) for v in kw["D"].split(",")] if "D" in kw else list(range(4, 13)); fac = [arb(1)]; rows, bad = [], 0
    for i in range(1, 902): fac.append(fac[-1] * i)
    T = {j: tail(j, fac) * (j - 1) for j in range(300, 901)}; fall = J >= 300 and all(v < 240 for v in T.values()); print(f"tail: largest (j-1) T_j for 300 <= j <= 900 is {max(float(v.upper()) for v in T.values()):.2f} < 240")
    for D in Ds:
        n = D - 2; q = arb(1) / n
        if n == 4:
            b = first_order(J); r = [None, None, None] + [arb(int((b[i] / b[i - 1]).numerator)) / int((b[i] / b[i - 1]).denominator) for i in range(3, J + 1)]; sg = -1 if b[J] < 0 else 1; K = 2 / (6 * q)
        else:
            a = limit(n, J); r = [None, None] + [a[i] / a[i - 1] for i in range(2, J + 1)]; sg = 1 if a[J] > 0 else -1 if a[J] < 0 else 0
            K = max([2 / (6 * q)] + [abs(a[i]) / ((6 * q)**i * fac[i]) for i in range(2, J + 1)], key=lambda v: float(v.upper()))
        if kw.get("mutate") == "tail": K = 40 * K
        I0 = J
        while I0 > 3 and r[I0] is not None and r[I0] > 2 * q * I0 and r[I0] < 6 * q * I0: I0 -= 1
        lhs = 1 + 2880 * q**3 * K**2; ok = bool(3 * (I0 + 1) <= J and lhs < 2 * q * J and fall)
        k1 = 60 if n < 40 else n // 2 + 30; R = R_signs(n + (kw.get("mutate") == "sign"), k1) if "nosigns" not in kw else {}; same = [k for k in R if R[k] == sg]; k0 = next((k for k in sorted(R) if all(R[h] == sg for h in R if h >= k)), None)
        good = ok and (not R or (k0 is not None and k0 <= k1 - 20)); bad += not good
        print(f"D {D}: limit sign {'+' if sg > 0 else '-'}, band holds from i = {I0 + 1} to {J}, K = {float(K.mid()):.3f}, (1 + 2880 q^3 K^2)/(2qJ) = {float((lhs / (2 * q * J)).upper()):.3f}; sign R_k equals it for k = {k0}..{k1}  {'OK' if good else 'FAIL'}", flush=True)
        rows.append([D, sg, I0 + 1, J, f"{float(K.mid()):.4f}", k0, k1, "OK" if good else "FAIL"])
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([["D", "sign", "band_from", "J", "K", "R_same_sign_from", "R_checked_to", "verdict"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
