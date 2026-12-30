"""Where the series in s at finite D stops, and the light cone (#1329).

    python3 proof/series_edge.py [--check] [--mutate=dim|ray]     writes series_edge.csv; about 20 s on 6 processes

For phi_0 = cos(tau), a_0 = 1 at the six e = 1/(D - 2) of series_convergence_radius.csv, all distances as x^2 = r^2 / t^2 = 2 s / (e t^2):
  read     the root test's distance at order 60 (series_convergence_radius.csv)
  flat     the same reading for a field without gravity, whose terms are |c_n| = prod_{j<n} |(2j - i)(2j + 1 - i)| / ((j + 1)(1 + e + 2 e j)), a 2F1 in x^2, singular at x = 1
  ratio    read / flat, the part gravity adds
  cone     the least and the largest x^2 on the light cone of the same solution: the closed ray dx/dtau = 1/a - x, with a summed by diagonal Pade from 40 orders, and from 34 as a check
The bar, set after trial runs at D 4, 10 and 34: the ratio lies within 0.01 of the cone's range, and the two Pade orders agree to 1e-3.  --mutate=dim takes D + 1 in the flat terms, --mutate=ray sends the
ray the other way (c = a); both must exit 1.  Needs python-flint and mpmath.  No 80-bit longdouble.
"""
import csv
import math
import os
import sys
from multiprocessing import get_context

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
MUT = next((v.split("=", 1)[1] for v in sys.argv[1:] if v.startswith("--mutate=")), "")
CSV, COLS, ORDERS, NT = os.path.join(HERE, "series_edge.csv"), ["e", "D", "order", "read", "flat", "ratio", "cone_min", "cone_max", "pade_miss"], 40, 64


def flat(e, n):
    """the root test's distance s/t^2 at order n without gravity"""
    e = e / (1 + e) if MUT == "dim" else e
    return math.exp(-sum(math.log(abs((2 * j - 1j) * (2 * j + 1 - 1j)) / ((j + 1) * (1 + e + 2 * e * j))) for j in range(n)) / n)


def pade(c, mp):
    m = (len(c) - 1) // 2; A = mp.matrix(m, m); b = mp.matrix(m, 1)
    for i in range(m):
        b[i] = -c[m + 1 + i]
        for j in range(m): A[i, j] = c[m + i - j]
    q = [mp.mpf(1)] + list(mp.lu_solve(A, b)); return [sum(q[j] * c[i - j] for j in range(min(i, m) + 1)) for i in range(m + 1)], q


def cone(label):
    """(least, largest) x^2 of the light cone, from ORDERS and from ORDERS - 6 terms of a"""
    import mpmath as mp
    from flint import arb, ctx
    import check_series_convergence as sc
    ctx.prec = 256; mp.mp.dps = 50; half = arb(1) / 2; num = lambda z: mp.mpf(z.str(45, radius=False)); s = mp.mpf(sc.e_float(label)) / 2
    a = sc.series(sc.e_arb(label), sc.Lau.from_dict({0: arb(1)}), sc.Lau.from_dict({1: half, -1: half}), ORDERS)[1]; a = [[(m, num(z.real), num(z.imag)) for m, z in L.modes()] for L in a]
    tau = [mp.pi * j / NT for j in range(NT)]; A = [[sum(re * mp.cos(m * t) - im * mp.sin(m * t) for m, re, im in L) * s ** n for n, L in enumerate(a)] for t in tau]; out = []
    for cut in (0, 6):
        w = [pade(row[:ORDERS - cut + 1], mp) for row in A]; h = 2 * mp.pi / NT; x, old = mp.mpf("1.1"), None

        def f(x, j):
            p, q = w[j % NT]; v = mp.polyval(q[::-1], x * x) / mp.polyval(p[::-1], x * x); return (1 / v if MUT == "ray" else v) - x
        for _ in range(40):
            path = []
            for j in range(0, NT, 2):
                path.append(x); k1 = f(x, j); k2 = f(x + h * k1 / 2, j + 1); k3 = f(x + h * k2 / 2, j + 1); x += h * (k1 + 2 * k2 + 2 * k3 + f(x + h * k3, j + 2)) / 6
            if old is not None and abs(x - old) < mp.mpf(10) ** -14: break
            old = x
        out.append((float(min(path)) ** 2, float(max(path)) ** 2))
    return label, out[0], max(abs(u / v - 1) for u, v in zip(*out))


def main():
    rad = {r["e"]: r for r in csv.DictReader(open(os.path.join(HERE, "series_convergence_radius.csv"), newline="")) if r["case"] == "cos"}
    with get_context("spawn").Pool(6) as pool: cones = pool.map(cone, list(rad), chunksize=1)
    rows, bad = [], 0
    for e, (lo, hi), miss in cones:
        p, q = map(int, e.split("/")); v, n = p / q, int(rad[e]["N"]); read = float(rad[e]["R_l1"]) * 2 / v; fl = flat(v, n) * 2 / v; ratio = read / fl; ok = lo - 0.01 <= ratio <= hi + 0.01 and miss < 1e-3; bad += not ok
        rows.append(dict(zip(COLS, [e, f"{2 + 1 / v:g}", n, f"{read:.5f}", f"{fl:.5f}", f"{ratio:.4f}", f"{lo:.4f}", f"{hi:.4f}", f"{miss:.0e}"]))); print(f"  [{'ok' if ok else 'FAIL'}] D {2 + 1 / v:g}: read {read:.4f}, without gravity {fl:.4f}, ratio {ratio:.4f}; light cone {lo:.4f} to {hi:.4f}")
    if "--check" in sys.argv:
        old = list(csv.DictReader(open(CSV, newline=""))); same = len(old) == len(rows) and all(abs(float(o[c]) - float(r[c])) < 2e-4 for o, r in zip(old, rows) for c in COLS[1:8]); bad += not same; print("series_edge.csv:", "same" if same else "FAIL, another table")
    elif not MUT:
        with open(CSV, "w", newline="") as fh: w = csv.DictWriter(fh, COLS, lineterminator="\n"); w.writeheader(); w.writerows(rows)
    print("pass" if not bad else f"{bad} FAILED"); return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main())
