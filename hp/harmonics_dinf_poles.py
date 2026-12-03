#!/usr/bin/env python3
"""The D = infinity limit of p1's harmonics (data/harmonics_vs_D_limit.csv): their ratios, and Prony fits by sums of
m geometric sequences (G. R. de Prony, J. Ec. Polytech. 1, 24-76, 1795), each m's roots and worst relative misfit.

    python3 harmonics_dinf_poles.py data/harmonics_vs_D_limit.csv

A sum of m geometric sequences in odd k is the Fourier series of a rational function of e^(2 i theta) with m simple
pole pairs. The planted test (two known sequences) must return its roots to 1e-30, or the script exits 1.
"""
import csv
import sys

import mpmath as mp

mp.mp.dps = 50


def prony(s, m):
    J = len(s)
    A = mp.matrix([[s[j + i] for i in range(m)] for j in range(J - m)])
    a = mp.lu_solve(A.H * A, A.H * mp.matrix([s[j + m] for j in range(J - m)]))
    z = mp.polyroots([1] + [-a[i] for i in reversed(range(m))], maxsteps=200, extraprec=200)
    V = mp.matrix([[zz ** j for zz in z] for j in range(J)])
    w = mp.lu_solve(V.H * V, V.H * mp.matrix(s))
    return z, [sum(w[i] * z[i] ** j for i in range(m)) for j in range(J)]


def main():
    zp, wp = [mp.mpc("-0.0573", "0.0042"), mp.mpc("0.02", "-0.011")], [mp.mpf("2.7"), mp.mpc("0.3", "0.1")]
    sp = [sum(wp[i] * zp[i] ** j for i in range(2)) for j in range(9)]
    z, _ = prony(sp, 2)
    err = max(min(abs(x - y) for x in z) for y in zp)
    print(f"planted: roots recovered to {mp.nstr(err, 3)}", "PASS" if err < 1e-30 else "FAIL")
    if err >= 1e-30:
        sys.exit(1)
    rows = list(csv.DictReader(open(sys.argv[1])))
    c = {int(r["k"]): mp.mpc(r["a_inf_sqrt_n"], r["b_inf_sqrt_n"]) for r in rows}
    print("k   |c_k| sqrt(n)    |c_(k-2) / c_k|   arg(c_k / c_(k-2)) / pi")
    for k in sorted(c):
        if k - 2 in c:
            q = c[k] / c[k - 2]
            print(f"{k:2d}  {mp.nstr(abs(c[k]), 8):>14}  {mp.nstr(1 / abs(q), 8):>12}  {mp.nstr(mp.arg(q) / mp.pi, 6):>10}")
    s = [c[k] for k in sorted(c)]
    for m in (1, 2, 3, 4):
        z, fit = prony(s, m)
        mis = max(abs(fit[j] / s[j] - 1) for j in range(len(s)))
        print(f"m {m}: 1/|z| = {', '.join(mp.nstr(1 / abs(x), 7) for x in sorted(z, key=abs, reverse=True))}; "
              f"worst relative misfit {mp.nstr(mis, 3)}")


if __name__ == "__main__":
    main()
