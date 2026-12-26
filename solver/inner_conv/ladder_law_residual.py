#!/usr/bin/env python3
"""The residual of a solved state in the equations of conv_v.py at D = infinity, with 250 bits (needs python-flint).

conv_v.py works in double precision, and from solution 70 on its rounding passes 1e-12.  This evaluates the same
truncated equations from all digits of the state, by products of polynomials in v:
    (1 + 2 d + w d_theta) Y = c Z,   (2 + 2 d + w d_theta) Z = c [2 (1 - v)^2 Y_v/a + E Y],   E = Y^2/2,
    2 (1 - v)^2 c_v = a c E,   c(0) = 1,   d = v (1 - v) d/dv,   Y_(J+1) = 0,
each row divided by its largest factor as there.  It shares no code with the solver and none with conv_v.py.

    residual OUT n ...            data/ladder_law_residual.csv: the largest residual of each OUT/nN.txt
    check OUT n [--mutate=plant|sign]
        the state with one number moved by 1e-6 of itself must give conv_v.py's residual to 1e-9, and the state itself
        one below 1e-20; exit 1 when one fails.  plant moves that number of the state by 1e-11, sign turns a sign in the
        equations
"""

import csv
import os
import sys

from flint import acb, acb_poly, arb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = f"{HERE}/data/ladder_law_residual.csv"
OPT = dict(a[2:].partition("=")[::2] for a in sys.argv if a.startswith("--"))
BASE = 24
conj = lambda p: acb_poly([z.conjugate() for z in p.coeffs()])
mid = lambda z: acb(z.real.mid(), z.imag.mid())


def product(A, B, rows, L, n):
    """rows of A B; A and B map a harmonic to its polynomial, truncated to |harmonic| <= L and to n powers"""
    out = {}
    for r in rows:
        t = acb_poly()
        for q, b in B.items():
            if abs(r - q) <= L and r - q in A:
                t += A[r - q] * b
        out[r] = acb_poly(t.coeffs()[:n])
    return out


def length(E, a, L, J):
    """c from 2 (1 - v)^2 c_v = a c E: the powers k <= J in halves, each half fed by the products of those before it"""
    rows = range(0, L + 1, 2)
    e = {m: (p.coeffs() + [acb(0)] * (J + 1))[: J + 1] for m, p in E.items()}
    c = {m: [acb(0)] * (J + 2) for m in range(-L, L + 1, 2)}
    f = {m: [acb(0)] * (J + 1) for m in rows}
    c[0][0] = acb(1)

    def solve(lo, hi):
        if hi - lo > BASE:
            m = (lo + hi) // 2
            solve(lo, m)
            C = {q: acb_poly(x[lo:m]) for q, x in c.items()}
            D = {q: acb_poly(x[: hi - lo]) for q, x in e.items()}
            for r, p in product(D, C, rows, L, hi - lo).items():
                x = p.coeffs()
                for k in range(m - lo, min(hi - lo, len(x))):
                    f[r][lo + k] += x[k]
            solve(m, hi)
            return
        for k in range(lo, hi):
            for r in rows:
                g = f[r][k]
                for q, x in c.items():
                    if abs(r - q) <= L:
                        y = e[r - q]
                        for i in range(lo, k + 1):
                            g += y[k - i] * x[i]
                z = a * g / 2 + 2 * k * c[r][k] - ((k - 1) * c[r][k - 1] if k > 1 else 0)
                z = mid(z / (k + 1))
                c[r][k + 1], c[-r][k + 1] = (z, z.conjugate()) if r else (acb(z.real), acb(z.real))

    solve(0, J + 1)
    return {m: acb_poly(x[: J + 1]) for m, x in c.items()}


def load(path):
    t = open(path).read().split()
    M, J, K = int(t[0]), int(t[1]), (int(t[0]) + 1) // 2
    at = lambda j, part, i: acb(arb(t[4 + 2 * (((j * 2) + part) * K + i)]), arb(t[5 + 2 * (((j * 2) + part) * K + i)]))
    F = [{2 * i + 1: [at(j, part, i) for j in range(J + 1)] for i in range(K)} for part in (0, 1)]
    return M, J, arb(float(t[2])), arb(t[3]), F[0], F[1]


def residual(M, J, a, w, y, z, sign=1):
    """the rows of both equations at the state, as in ConvV.res"""
    L, rows = M + 1, range(1, M + 1, 2)
    both = lambda F: {s * m: (p if s > 0 else conj(p)) for m, p in F.items() for s in (1, -1)}
    Y, Z = both({m: acb_poly(x) for m, x in y.items()}), both({m: acb_poly(x) for m, x in z.items()})
    half = acb(0.5)
    E = both({m: p * half for m, p in product(Y, Y, range(0, L + 1, 2), L, J + 1).items() if m})
    E[0] = product(Y, Y, [0], L, J + 1)[0] * half
    c = length(E, a, L, J)
    B = product(E, Y, rows, L, J + 1)
    one = acb_poly([1, -1]) * acb_poly([1, -1])
    for m in rows:
        B[m] = acb_poly((B[m] + one * Y[m].derivative() * acb(sign * 2 / a)).coeffs()[: J + 1])
    R = []
    for part, (A, F) in enumerate(((Y, both({m: Z[m] for m in rows})), (Z, both(B)))):
        G = product(c, F, rows, L, J + 1)
        for m in rows:
            x, g = (p.coeffs() + [acb(0)] * (J + 1) for p in (A[m], G[m]))
            for k in range(J + 1):
                la = acb(part + 1 + 2 * k, m * w)
                R.append((la * x[k] - g[k] - (2 * (k - 1) * x[k - 1] if k else 0)) / la)
    return max(float(abs(r).mid()) for r in R)


def main(v):
    ctx.prec = 250
    if v[:1] == ["residual"]:
        T = {int(r["solution"]): r for r in csv.DictReader(open(TABLE))} if os.path.exists(TABLE) else {}
        for n in map(int, v[2:]):
            s = load(f"{v[1]}/n{n}.txt")
            T[n] = dict(solution=n, M=s[0], J=s[1], omega=f"{float(s[3]):.15g}", residual=f"{residual(*s):.1e}")
            print(*T[n].values(), flush=True)
            with open(TABLE, "w", newline="") as f:
                o = csv.DictWriter(f, T[n], lineterminator="\n")
                o.writeheader()
                o.writerows(T[m] for m in sorted(T))
    elif v[:1] == ["check"]:
        import numpy as np

        from conv_v import ConvV

        mut, s = OPT.get("mutate"), load(f"{v[1]}/n{v[2]}.txt")
        sign = -1 if mut == "sign" else 1

        def moved(by):
            y = {m: list(x) for m, x in s[4].items()}
            y[1][10] *= 1 + arb(by)
            return *s[:4], y, s[5]

        t = moved("1e-6")
        M, J, a, w, y, z = t
        Y, Z = (np.array([[complex(F[m][j]) for m in sorted(F)] for j in range(J + 1)]) for F in (y, z))
        o = ConvV(M, J, float(a), 0.0)
        r = o.res(o.pack(Y, Z, float(w)))[:-1]
        old, new = float(np.abs(r[::2] + 1j * r[1::2]).max()), residual(*t, sign=sign)
        own = residual(*(moved("1e-11") if mut == "plant" else s), sign=sign)
        print(f"moved by 1e-6: conv_v.py {old:.10e}, here {new:.10e}; the state itself {own:.1e}")
        sys.exit(not (abs(old - new) < 1e-9 * max(old, 1e-3) and own < 1e-20))
    else:
        print(__doc__)


if __name__ == "__main__":
    main([a for a in sys.argv[1:] if not a.startswith("--")])
