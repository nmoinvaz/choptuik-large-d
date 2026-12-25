#!/usr/bin/env python3
"""finite_part.py CENTER.json [...] [--top=0] [--terms=8,6,4] [--csv=FILE] [--mutate=low|omega]: the finite part of d phi/d theta at its complex pole, D = infinity.

d phi/d theta = sum a_nu e^(i nu theta), nu odd, real. Its late harmonics are a_nu = C e^(-i nu theta*) (1 + b_2/nu^2 + b_3/nu^3 + ...), C = -2 i sigma, so
theta* is a pole of strength sigma = +-1. The finite part there is
    F = sum_(nu > 0) (a_nu e^(i nu theta*) - C) + sum_(nu > 0) conj(a_nu) e^(-i nu theta*),
summed to a cut with the rest from the fitted b_k. The cut and the number of terms are those (cut 17 to 55) whose fitted C is nearest to -2i or 2i; F is
not used to choose them. --top fixes the cut. Forecast: F = -sigma/(2 omega). The largest change of F to the next two best choices is printed as its error (a spread, not a bound). --mutate=low changes a_1 by 1 percent; --mutate=omega compares with the omega of the next solution. Both must fail."""
import csv
import json
import sys

from mpmath import arg, conj, exp, inf, log, matrix, mp, mpc, mpf, nstr, pi, qr_solve, zeta

mp.dps = 40; kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--"))


def harmonics(path):
    d = json.load(open(path)); w = mpf(d["omega"]); return w, {r[1]: mpc(mpf(r[2]) + mpf(r[4]), mpf(r[3]) + mpf(r[5])) / (mp.sqrt(2) * w) for r in d["Y"] if r[0] == 0 and r[1] > 0}


def finite_part(a, top, K):
    """fit ln a_nu = c - i nu theta* + sum_(k=2..K) d_k nu^-k on the last harmonics up to top; returns C, theta*, F"""
    nus = list(range(top - 2 * (K + 5), top + 1, 2)); L, prev = [], None
    q = a[top] / a[top - 2]; base = log(q) / 2                                                          # remove the bulk to keep the branch of the logarithm
    for nu in nus: L.append(log(a[nu] / exp(base * nu) / (a[nus[0]] / exp(base * nus[0]))) + log(a[nus[0]] / exp(base * nus[0])))
    A = matrix(len(nus), K + 1); B = matrix(len(nus), 1)
    for i, nu in enumerate(nus):
        A[i, 0], A[i, 1], B[i] = 1, mpf(nu) / top, L[i]
        for k in range(2, K + 1): A[i, k] = (mpf(top) / nu)**k
    x, _ = qr_solve(A, B); C = exp(x[0]); th = 1j * (x[1] / top + base); d = {k: x[k] * mpf(top)**k for k in range(2, K + 1)}
    b = {}                                                                                             # exp of the correction as a series in 1/nu
    for k in range(2, K + 1): b[k] = d[k] + sum(j * d[j] * b.get(k - j, 0) for j in range(2, k - 1)) / k
    F = sum(a[nu] * exp(1j * nu * th) - C + conj(a[nu]) * exp(-1j * nu * th) for nu in range(1, top + 1, 2))
    F += C * sum(b[k] * zeta(k, mpf(top + 2) / 2) / mpf(2)**k for k in b); return C, th, F


if __name__ == "__main__":
    paths = [p for p in sys.argv[1:] if not p.startswith("--")]; top, Ks = int(kw.get("top", 0)), [int(k) for k in kw.get("terms", "8,6,4").split(",")]; data = [harmonics(p) for p in paths]; rows, bad = [], 0
    for i, (w, a) in enumerate(data):
        if kw.get("mutate") == "low": a = dict(a); a[1] *= mpf("1.01")
        v = []
        for K in Ks:
            for t in ([top] if top else range(17, 56, 2)):
                if t - 2 * (K + 5) >= 1 and all(nu in a and a[nu] != 0 for nu in range(1, t + 1, 2)):
                    c = finite_part(a, t, K); v.append((min(abs(c[0] - 2j), abs(c[0] + 2j)), t, K, c))
        v.sort(key=lambda u: u[0]); dC, cut, K, (C, th, F) = v[0]; err = max(abs(u[3][2] - F) for u in v[1:3]); s = 1 if C.imag < 0 else -1
        W = data[(i + 1) % len(data)][0] if kw.get("mutate") == "omega" else w; want = -s / (2 * W); off = abs(F - want); ok = off < max(3 * err, mpf("1e-6")) and err < 1e-2; bad += not ok
        print(f"{paths[i].split('/')[-1]}  omega {nstr(w, 8)}  cut {cut}, {K} terms, |C| off 2 by {nstr(dC, 2)}  theta* {nstr(th, 8)}  F {nstr(F, 9)}  forecast {nstr(want, 9)}  off {nstr(off, 2)}  spread {nstr(err, 2)}  {'OK' if ok else 'FAIL'}")
        rows.append([paths[i].split("/")[-1], cut, K, nstr(dC, 2), nstr(w, 12), s, nstr(th.real, 10), nstr(th.imag, 10), nstr(F.real, 10), nstr(F.imag, 10), nstr(want, 10), nstr(off, 2), nstr(err, 2)])
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as g: csv.writer(g, lineterminator="\n").writerows([["center", "cut", "terms", "C_off", "omega", "sigma", "theta_re", "theta_im", "F_re", "F_im", "forecast", "off", "spread"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
