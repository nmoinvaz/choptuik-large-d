#!/usr/bin/env python3
"""no_echo_late.py [--n=20:200] [--forecast] [--csv=FILE] [--members=FILE] [--mutate=phase|sign]: the late constant of the recursion of Theorem 2 (notes/NEW_MATH.md) against
its large-n form (notes/NO_ECHO_LARGE_D.md).

    a_1 = 1,  a_j = -a_(j-1) + (1/n)[(w + psi)^2 psi']_j,     S(n) = lim a_j / ( n^(5/4) 2^(n/2-2) e^(-3n/8) (4/n)^g Gamma(g) ),  g = j + 2 - n/2.
Forecast:  S(n) = -(2 s0/pi) sin(pi n/2 - pi/4) (1 + O(n^(-1/2))),  so the sign at an integer n is + for n = 0, 3 mod 4 and - for n = 1, 2 mod 4, and |S(n)| tends to
sqrt(2) s0/pi.  s0 > 0 is the late constant of the problem at the critical point, F = 1 + x F^2 (F + 4 x F_x), F = sum c_k x^k:  c_k ~ (s0/pi) 4^(k+5/4) Gamma(k+5/4).
Limits in j and k by Richardson's rule in 1/j (numbers, not enclosures). PASS: every sign is as forecast and | |S| pi/(sqrt(2) s0) - 1 | < 3/sqrt(n).
--members=FILE checks instead that the difference of the center's and the cone's series (no_echo_rule.py, 600 bits) changes sign within 1e-6 of each N of FILE.
--mutate=phase moves the forecast by a quarter turn, --mutate=sign flips the sign of the linear term -a_(j-1) of the recursion; both must fail (with --members, phase shifts each N by 1e-5)."""
import csv
import sys

from flint import arb, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mut = kw.get("mutate"); ctx.prec = 2400


def richardson(v, j, m):
    """limit of v(j) = v + c1/j + c2/j^2 + ... from v[j], v[j-1], ..., v[j-m], exact for a polynomial of degree m in 1/j"""
    s = arb(0); b = arb(1)
    for i in range(m + 1):
        s += (-1)**i * b * arb(j - i)**m * v[j - i]; b = b * (m - i) / (i + 1)
    f = arb(1)
    for i in range(1, m + 1): f *= i
    return s / f


def conv(a, b, lo, hi, k): return sum((a[i] * b[k - i] for i in range(lo, hi + 1)), arb(0))


def tip(K):
    """c_k of F = 1 + x F^2 (F + 4 x F_x), all positive"""
    c, e, sq = [arb(1)], [arb(1)], [arb(1)]                       # e_k = (4k + 1) c_k, sq = F^2
    for k in range(1, K + 1):
        c.append(conv(sq, e, 0, k - 1, k - 1)); e.append((4 * k + 1) * c[k]); sq.append(conv(c, c, 0, k, k))
    return c


def late(n, J):
    a, t, t2, d = [arb(0), arb(1)], [arb(0), arb(2)], [arb(0), arb(0), arb(4)], [arb(0), arb(1)]
    for k in range(2, J + 1):
        v = conv(t2, d, 2, k, k + 1) / n + (a[k - 1] if mut == "sign" else -a[k - 1]); a.append(v); t.append(v); d.append(k * v); t2.append(conv(t, t, 1, k, k + 1))
    return a


def S_of_n(n, J, m=40):
    n = arb(n); a = late(n, J); out = {}
    for j in range(J - m, J + 1):
        g = j + 2 - n / 2; out[j] = a[j] / (n**(arb(5) / 4) * arb(2)**(n / 2 - 2) * (-3 * n / 8).exp() * (4 / n)**g * g.gamma())
    return richardson(out, J, m).mid(), richardson(out, J, m - 4).mid()


if __name__ == "__main__":
    if "members" in kw:
        path, sys.argv = kw["members"], sys.argv[:1]; from no_echo_rule import gap
        ctx.prec = 600; bad = 0
        for v in csv.DictReader(open(path)):
            n, N, e = arb(v["n"]), arb(v["N"]) + (arb("1e-5") if mut == "phase" else 0), arb("1e-6"); ok = bool(gap(n, N - e)[0] * gap(n, N + e)[0] < 0); bad += not ok; print(f"n {v['n']}  N {v['N']}: {'sign change OK' if ok else 'no sign change FAIL'}", flush=True)
        print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
    K = 300; c = tip(K); q = arb(5) / 4; v = {k: c[k] * arb.pi() / (arb(4)**(k + q) * (k + q).gamma()) for k in range(K - 30, K + 1)}
    s0, s1 = richardson(v, K, 30), richardson(v, K, 24); print(f"s0 = {s0.mid().str(15, radius=False)}  (second order: {s1.mid().str(15, radius=False)}), least c_k: {min(float(x) for x in c[:20]):g}")
    lo, hi = (int(x) for x in kw.get("n", "20:200").split(":")); step = int(kw.get("step", 1)); bad, rows = 0, []
    for n in range(lo, hi + 1, step):
        want = -(2 * s0 / arb.pi()) * (arb.pi() * n / 2 - arb.pi() / 4 + (arb.pi() / 2 if mut == "phase" else 0)).sin()
        if "forecast" in kw: print(n, "+" if want > 0 else "-"); continue
        S, S2 = S_of_n(n, 5 * n + 140); r = S / want; ok = bool(r > 0) and bool(abs(r - 1) < 3 / arb(n).sqrt()) and bool(abs(S / S2 - 1) < arb("1e-6")); bad += not ok
        rows.append([n, "+" if S > 0 else "-", S.str(12, radius=False), f"{float(r):.8f}", f"{float((r - 1) * arb(n).sqrt()):.5f}"]); print(f"n {n}: S = {rows[-1][2]}, over the forecast {rows[-1][3]}, (that - 1) sqrt(n) = {rows[-1][4]}  {'OK' if ok else 'FAIL'}", flush=True)
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["n", "sign", "S", "over_forecast", "rest_times_sqrt_n"]] + rows)
    if "forecast" not in kw: print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
