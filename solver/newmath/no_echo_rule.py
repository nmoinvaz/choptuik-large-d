#!/usr/bin/env python3
"""no_echo_rule.py [--n=40,100] [--m=6,10,...] [--tol=2] [--csv=FILE] [--mutate=phase]: smooth solutions without an echo at large r, against the rule
    N = n/2 + m + 3/4 + b(Q)/r + O(1/r^2),   n = D - 2, r^2 = nQ, N = n/(2(1 - Q)).

The plane system in u = (1 + w)^2, psi = 1 - F/(1 + w) is  [(1 - Q) u (u - 1) + Q (u - F)^2](2u F' - F) = n u^2 (F - 1).
The center's solution (series in 1/u at u = inf) is carried by Taylor steps to u1 = 1 + 0.3 (1 - Q) and compared there with the cone's analytic series at
u = 1; a member is a zero of the difference times sin(pi N) in N, bracketed within 0.1 of the rule (no sign change there: a miss). b(Q) = b0 (1 - Q/2), b0 = 0.91026 from the D = infinity list
(no_echo_infinity.py). Prints r times (N - rule without b), and what is left times r^2, which must stay below --tol.
--mutate=phase puts 1/4 for 3/4 in the rule and must fail."""
import csv
import sys

from flint import arb, ctx

kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); ctx.prec = 600; B0 = arb("0.91026"); TOL = arb(kw.get("tol", "2"))


def mul(a, b, k): return sum((a[i] * b[k - i] for i in range(k + 1)), arb(0))


def center(n, Q, K=220):
    """coefficients of F = sum f_k u^-k"""
    f = [n / (n + 1)]; q1 = 1 - Q                      # with y = 1/u: [(1-Q)(1 - y) + Q (1 - yF)^2](-2y F_y - F) = n(F - 1)
    for k in range(1, K):
        f.append(arb(0)); s = lambda i: (arb(1) if i == 0 else arb(0)) - (f[i - 1] if i else 0)
        S = [s(i) for i in range(k + 1)]; P = [q1 * (1 if i == 0 else -1 if i == 1 else 0) + Q * mul(S, S, i) for i in range(k + 1)]
        f[k] = -sum((P[i] * (2 * (k - i) + 1) * f[k - i] for i in range(1, k + 1)), arb(0)) / (n + 2 * k + 1); f[k] = f[k].mid()
    return f


def cone(n, Q, K=260):
    """coefficients of F = sum f_k h^k, h = u - 1, with F(1) = 1; the factor of f_k has a zero at N = k"""
    f = [arb(1)]; q1 = 1 - Q; N = n / (2 * q1); S = []                 # S = (u - F)^2, coefficients below k final
    for k in range(1, K):
        g = f + [arb(0), arb(0)]; vv = [arb(0)] + [(1 if i == 1 else 0) - g[i] for i in range(1, k + 1)]; S.append(mul(vv, vv, k - 1) if k > 1 else arb(0))
        P = lambda i: (q1 if i in (1, 2) else 0) + Q * (S[i] if i < k else mul(vv, vv, k)); G = lambda i: (2 * i - 1) * g[i] + 2 * (i + 1) * g[i + 1]
        r0 = sum((P(i) * G(k - i) for i in range(1, k + 1)), arb(0)) - n * ((2 * g[k - 1] if k >= 2 else 0) + (g[k - 2] if k >= 3 else 0)); f.append((r0 / (2 * q1 * (N - k))).mid())
    return f


def step(n, Q, u0, F0, h, K=130):
    """Taylor step of F' = (F + n u^2 (F - 1)/P)/(2u)"""
    q1 = 1 - Q; f = [F0]; g = []; U = [u0, arb(1)] + [arb(0)] * K; A = [q1 * (u0 * u0 - u0), q1 * (2 * u0 - 1), q1] + [arb(0)] * K; P = []; R = []; v = []
    for k in range(K):
        v.append(U[k] - f[k]); P.append(A[k] + Q * mul(v, v, k)); e = [f[i] - (1 if i == 0 else 0) for i in range(k + 1)]
        R.append((n * (u0 * u0 * e[k] + (2 * u0 * e[k - 1] if k else 0) + (e[k - 2] if k > 1 else 0)) - sum((P[i] * R[k - i] for i in range(1, k + 1)), arb(0))) / P[0])
        g.append((f[k] + R[k] - 2 * g[k - 1] if k else f[0] + R[0]) / (2 * u0)); f.append(g[k] / (k + 1))
    x = arb(0)
    for c in reversed(f): x = x * h + c
    return x.mid(), abs(f[-1] * h**K)


def gap(n, N):
    N = N.mid(); Q = 1 - n / (2 * N); f = center(n, Q); u = arb(6); y = 1 / u; F = arb(0)
    for c in reversed(f): F = F * y + c
    u1 = 1 + arb("0.3") * (1 - Q); F = F.mid(); worst = 0.0
    while u > u1 * (1 + arb("1e-60")):
        h = min((u - 1) * arb("0.18"), u - u1, key=float).mid(); F, e = step(n, Q, u.mid(), F, -h); u = (u - h).mid(); worst = max(worst, float(e / (u - 1)**N))
    g = cone(n, Q, max(260, int(3 * float(N)))); x = (u - 1).mid(); G = arb(0)
    for c in reversed(g): G = G * x + c.mid()
    return ((F - G) / x**N * (N * arb.pi()).sin()).mid(), float(abs(g[-1]) * x**(len(g) - 1) / x**N), worst


def member(n, start):
    """the zero within 0.1 of start, bracketed; None if the sign does not change there"""
    a, b = (start - arb("0.1")).mid(), (start + arb("0.1")).mid(); (fa, ca, sa), (fb, cb, sb) = gap(n, a), gap(n, b)
    if max(ca, sa) > 1e-9 * abs(float(fa)) or max(cb, sb) > 1e-9 * abs(float(fb)): raise SystemExit(f"n {float(n):g}: the series' last terms are too large, raise their orders")
    if not fa * fb < 0: return None
    for _ in range(40):                                                         # Illinois rule: the bracket stays
        c = (b - fb * (b - a) / (fb - fa)).mid(); fc = gap(n, c)[0]
        if fc * fb < 0: a, fa = b, fb
        else: fa = fa / 2
        d = abs(c - b); b, fb = c, fc
        if d < arb("1e-13") or fc == 0: return b
    return None


if __name__ == "__main__":
    rows, bad = [], 0; ph = arb("0.25") if kw.get("mutate") == "phase" else arb("0.75")
    for n in [arb(v) for v in kw.get("n", "40,100").split(",")]:
        for m in [int(v) for v in kw.get("m", "6,10,16,24").split(",")]:
            N0 = n / 2 + m + ph; Q = 1 - n / (2 * N0); r = (n * Q).sqrt(); want = N0 + B0 * (1 - Q / 2) / r; N = member(n, want)
            if N is None: bad += 1; print(f"n {float(n):g}  m {m}: no member within 0.1 of {float(want):.6f}  FAIL", flush=True); continue
            Q = 1 - n / (2 * N); r = (n * Q).sqrt(); lead = (N - N0) * r; rest = (N - N0 - B0 * (1 - Q / 2) / r) * r * r
            ok = abs(rest) < TOL; bad += not ok; rows.append([f"{float(n):g}", m, f"{float(N):.12f}", f"{float(Q):.6f}", f"{float(r*r):.6f}", f"{float(lead):.6f}", f"{float(B0*(1-Q/2)):.6f}", f"{float(rest):.4f}"])
            print(f"n {float(n):g}  m {m}  N {float(N):.10f}  Q {float(Q):.5f}  r^2 {float(r*r):.4f}  (N - n/2 - m - {float(ph):g}) r = {float(lead):.5f}, rule {float(B0*(1-Q/2)):.5f}; rest times r^2 {float(rest):.4f}  {'OK' if ok else 'FAIL'}", flush=True)
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as h: csv.writer(h, lineterminator="\n").writerows([["n", "m", "N", "Q", "r2", "lead_times_r", "rule", "rest_times_r2"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
