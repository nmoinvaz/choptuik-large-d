#!/usr/bin/env python3
"""no_echo_infinity.py [--csv=FILE] [--procs=2] [--mutate=drop]: two lists behind the large-r rule of notes/NEW_MATH.md, and their constants.

members  r_j^2 at D = infinity: the zero in x = r^2 near 2j - 5/2 + 1.8/r of g_J, g_1 = 1, g_2 = 1 - x, g_j = (j-1) sum_i g_i g_(j-i);  rule r_j^2 = 2j - 5/2 + 2 b/r + ...
flips    the n where the late sign of Theorem 2's limit changes: a_1 = 1, a_j = -a_(j-1) + (1/n)[(w + psi)^2 psi']_j;                       rule n = 2m + 1/2 - b/sqrt(n) + ...
Each list is fitted exactly by powers of its variable to the -1/2; the constant and b are printed for three choices of the first point (a spread, not a
bound). PASS if both constants are within 1e-5 of -5/2 and 1/2 and the two b agree to 1e-3. Zeros from two orders J must agree to 1e-15.
--mutate=drop leaves the factor j - 1 out of one term of the recursion and must fail."""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor

from flint import arb, ctx
from mpmath import lu_solve, matrix, mp, mpf, nstr

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mp.dps = 30


def members(x, J):
    g = [arb(0), arb(1), 1 - x]
    for j in range(3, J + 1):
        h = 2 * sum((g[i] * g[j - i] for i in range(1, (j - 1) // 2 + 1)), arb(0)) + (g[j // 2]**2 if j % 2 == 0 else 0); g.append(((j - 1) if not (j == 5 and kw.get("mutate") == "drop") else 1) * h)
    return g[J]


def flips(n, J):
    a, t, t2, b = [arb(0), arb(1)], [arb(0), arb(2)], [arb(0), arb(0), arb(4)], [arb(0), arb(1)]
    for k in range(2, J + 1):
        v = sum((t2[i] * b[k - i + 1] for i in range(2, k + 1)), arb(0)) / n - a[k - 1]; a.append(v); t.append(v); b.append(k * v)
        t2.append(2 * sum((t[i] * t[k + 1 - i] for i in range(1, k // 2 + 1)), arb(0)) + (t[(k + 1) // 2]**2 if k % 2 else 0))
    return a[J]


def zero(job):
    kind, j, J = job; ctx.prec = 1500 + 3 * J; f = members if kind == "members" else flips; c = arb(2 * j) + (arb("-2.5") + arb("1.7") / arb(j).sqrt() if kind == "members" else arb("0.5") - 1 / arb(2 * j).sqrt())
    a, b = c - arb("0.01"), c + arb("0.01"); fa, fb = f(a, J).mid(), f(b, J).mid()
    for _ in range(16):
        c = (b - fb * (b - a) / (fb - fa)).mid(); d = abs(c - b); a, fa, b = b, fb, c; fb = f(b, J).mid()
        if d < arb("1e-24"): return kind, j, J, b.str(24, radius=False)
    return kind, j, J, "nan"


if __name__ == "__main__":
    jobs = [("members", j, max(160, 5 * j + 60)) for j in (16, 20, 25, 32, 40, 50, 64, 80, 100, 128)] + [("flips", m, max(160, 5 * m + 100)) for m in (8, 10, 13, 16, 20, 25, 32, 40)] + [("members", 40, 400), ("flips", 16, 260)]
    with ProcessPoolExecutor(int(kw.get("procs", 2))) as p: R = list(p.map(zero, jobs))
    X = {(k, j): (J, v) for k, j, J, v in R[:-2]}; bad = sum(abs(mpf(v) - mpf(X[k, j][1])) > mpf("1e-15") or v == "nan" for k, j, J, v in R[-2:]); out = {}
    print("zeros from a second order J agree:", "OK" if not bad else "FAIL")
    for kind, want in (("members", mpf(-5) / 2), ("flips", mpf(1) / 2)):
        js = sorted(j for k, j in X if k == kind); print(kind, " ".join(nstr(mpf(X[kind, j][1]), 11) for j in js))
        for use in (js, js[1:], js[2:]):
            m = len(use); A, B = matrix(m, m), matrix(m, 1)
            for i, j in enumerate(use):
                x = mpf(X[kind, j][1]); B[i] = x - 2 * j
                for k in range(m): A[i, k] = x**(-mpf(k) / 2)
            c = lu_solve(A, B); b = c[1] / 2 if kind == "members" else -c[1]; ok = abs(c[0] - want) < mpf("1e-5"); bad += not ok; out.setdefault(kind, b); print(f"   from {use[0]}: constant {nstr(c[0], 10)} (rule {nstr(want, 3)}), b {nstr(b, 7)}  {'OK' if ok else 'FAIL'}")
    ok = abs(out["members"] - out["flips"]) < mpf("1e-3"); bad += not ok; print("b from both lists:", nstr(out["members"], 7), nstr(out["flips"], 7), "OK" if ok else "FAIL")
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["list", "index", "order_J", "value"]] + [[k, j, v[0], v[1]] for (k, j), v in X.items()])
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
