#!/usr/bin/env python3
"""finite_part_D.py STATE.npz [...] [--tops=...] [--csv=FILE] [--mutate=clock|low]: the finite part of d phi/d theta at its complex pole, finite D.

As finite_part.py, but from a solver state, with the echo's phase in the proper time of the center. Forecast: C = -2 i sigma g, F = -sigma g/(2 omega),
g = sqrt((D-2)/(D-1)). Near the big bang phi has the powers T^(m p), p = 2(D-2)/(D-1), with logarithms and no T^1, so the late harmonics go like
C e^(-i nu theta*) [1 + sum c nu^-e (ln nu)^l], e = m p + j. Fitted by least squares with theta* found by iteration; the cut is the one whose C is nearest to
the forecast C (F is not used). --mutate=clock uses the solver's time, --mutate=low changes a_1 by 1 percent; both must fail."""
import csv
import sys

import mpmath as mp

ARGS = sys.argv[:]; sys.argv = ARGS[:1]
from late_harmonics import center, late

sys.argv = ARGS; kw = dict((a[2:].split("=", 1) + ["1"])[:2] for a in sys.argv[1:] if a.startswith("--")); mp.mp.dps = 34


def powers(p, K):
    e = sorted({(round(float(m * p + j), 9), m * p + j, m) for m in range(1, 5) for j in range(0, 6)}); out = []
    for _, v, m in e:
        out.append((v, 0))
        if m == 1: out.append((v, 1))
    return out[:K]


def fit(a, top, K, p):
    ex = powers(p, K); nus = list(range(top - 2 * (K + 6), top + 1, 2)); th = 1j * mp.log(a[top] / a[top - 2]) / 2
    for _ in range(12):
        A, B = mp.matrix(len(nus), K + 2), mp.matrix(len(nus), 1)
        for i, nu in enumerate(nus):
            A[i, 0], A[i, 1], B[i] = 1, mp.mpf(nu) / top, a[nu] * mp.exp(1j * nu * th)
            for k, (e, l) in enumerate(ex): A[i, k + 2] = (mp.mpf(top) / nu)**e * mp.log(nu)**l
        x, _ = mp.qr_solve(A, B); d = x[1] / top / x[0]; th = th + 1j * d
        if abs(d) < mp.mpf("1e-24"): break
    C = x[0]; F = mp.fsum(a[nu] * mp.exp(1j * nu * th) - C + mp.conj(a[nu]) * mp.exp(-1j * nu * th) for nu in range(1, top + 1, 2)); z = mp.mpf(top + 2) / 2
    for k, (e, l) in enumerate(ex):
        c = x[k + 2] * mp.mpf(top)**e * mp.mpf(2)**-e; F += c * (mp.zeta(e, z) if l == 0 else mp.log(2) * mp.zeta(e, z) - mp.zeta(e, z, 1))
    return C, th, F


if __name__ == "__main__":
    rows, bad = [], 0
    for path in [q for q in sys.argv[1:] if not q.startswith("--")]:
        D, M, p1, c0, Delta = center(path); hi = min(M - 3, int(kw.get("max", 91))); hi -= 1 - hi % 2; n, w, r = late(M, D, p1, c0, Delta, hi, N=2 * M); a = {nu: v[0 if kw.get("mutate") == "clock" else 1] for nu, v in r.items()}
        if kw.get("mutate") == "low": a[1] *= mp.mpf("1.01")
        g = mp.sqrt(n / (n + 1)); p = 2 * n / (n + 1); v = []
        for K in (5, 7, 9):
            for t in range(2 * K + 15, hi + 1, 4):
                try: c = fit(a, t, K, p)
                except (ZeroDivisionError, ValueError, OverflowError): continue
                v.append((min(abs(c[0] - 2j * g), abs(c[0] + 2j * g)), t, K, c))
        v.sort(key=lambda u: u[0]); dC, cut, K, (C, th, F) = v[0]; s = 1 if C.imag < 0 else -1; want = -s * g / (2 * w); err = max(abs(u[3][2] - F) for u in v[1:3]); off = abs(F - want); ok = off < max(3 * err, mp.mpf("1e-6")) and err < abs(want) / 20; bad += not ok
        print(f"{path.split('/')[-1]}  D {mp.nstr(D, 8)}  omega {mp.nstr(w, 8)}  cut {cut}, {K} terms, C off by {mp.nstr(dC, 2)}  F {mp.nstr(F, 8)}  forecast {mp.nstr(want, 8)}  off {mp.nstr(off, 2)}  spread {mp.nstr(err, 2)}  {'OK' if ok else 'FAIL'}", flush=True)
        rows.append([path.split("/")[-1].removesuffix(".npz"), mp.nstr(D, 8), mp.nstr(w, 10), cut, K, mp.nstr(dC, 2), mp.nstr(F.real, 9), mp.nstr(F.imag, 9), mp.nstr(want, 9), mp.nstr(off, 2), mp.nstr(err, 2)])
    if "csv" in kw:
        with open(kw["csv"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["state", "D", "omega", "cut", "terms", "C_off", "F_re", "F_im", "forecast", "off", "spread"]] + rows)
    print("PASS" if not bad else "FAIL"); sys.exit(bad > 0)
