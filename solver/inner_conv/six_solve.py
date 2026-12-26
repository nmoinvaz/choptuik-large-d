#!/usr/bin/env python3
"""six_solve.py: one solve of ladder_newton_n for the solution-6 scripts six_walk.py and six_nodes.py (#1326).

    six_solve.py OUT D M J a START.txt     solve at D (as written: a decimal or inf) from START, re-expanded to this a; OUT/states gets the state
OUT/bin/ladder_newton_dd447 is the solver, ladder_newton_n.cpp of commit 447108a46 built with -DDDNUM (down to D 13: ae7351cab,
before D 19: e6704cab8, FL 4, IL 2).  Each solve is appended to OUT/solver.log with its exit code, seconds and peak memory."""
import math
import os
import re
import subprocess
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction

import numpy as np

import ladder_n as L

THREADS = 2


def x_of(D):
    return 0.0 if D == "inf" else 1 / (float(D) - 2)


def revar_exact(path, J, a, b):
    """(Y, Z) of the state at path, written in u/(u + a), as series in u/(u + b) up to power J.  With q = b/a, v_a = q v_b/(1 - (1 - q) v_b), so the
    new power i is q ((1 - q) + q E)^(i-1) F_1, E the shift of the old powers F: one two-term step per power.  The sums cancel by many tens of
    decades, so they are taken in integers from all the digits of the state.  The state's own error grows with the power, so every power above J/3
    past the smallest new coefficient is set to zero."""
    with open(path) as f: t = f.read().split()
    K, J0 = (int(t[0]) + 1) // 2, int(t[1])
    W, top = 4 * K, min(J, J0)
    q = Fraction(f"{b:.12g}") / Fraction(f"{a:.12g}")
    n, d = q.numerator, q.denominator
    grow = max(0.0, math.log2(float(q + abs(1 - q))))  # bits per power by which a floor's error can grow, 0 for b <= a
    E = 400 + (math.ceil(top * grow) + 40 if grow else 0)
    with localcontext() as c:
        c.prec = 120 + math.ceil((E - 400) * 0.31)
        F = [[int(Decimal(s) * (1 << E)) for s in t[4 + j * W: 4 + (j + 1) * W]] for j in range(top + 1)]
    out, V = [F[0]], np.array(F[1:], dtype=object)
    for i in range(1, top + 1):
        out.append((n * V[0] // d).tolist())
        V = ((d - n) * V[:-1] + n * V[1:]) // d
    sizes = [max(map(abs, row)) for row in out]
    cut = min(range(top // 3, top + 1), key=sizes.__getitem__)
    x = np.zeros((J + 1, W))
    x[:cut + 1] = [[v / (1 << E) for v in row] for row in out[:cut + 1]]
    x = x.reshape(J + 1, 2, K, 2)
    return x[:, 0, :, 0] + 1j * x[:, 0, :, 1], x[:, 1, :, 0] + 1j * x[:, 1, :, 1]


def load(path, M, J, a):
    """the state at path as (w, Y, Z) at this M, J and a"""
    M0, J0, a0, w, Y, Z = L.read(path)
    if a != a0: Y, Z = revar_exact(path, J, a0, a)
    return w, L.fit(Y, M, J), L.fit(Z, M, J)


def omega(path):
    """omega with all its digits"""
    with open(path) as f: return Decimal(f.read(4000).split()[3])


def solve(out, D, M, J, a, guess, tag=""):
    """the record of one solve; path is None when it did not converge"""
    os.makedirs(f"{out}/states", exist_ok=True)
    dst = f"{out}/states/s6_D{D}_M{M}_J{J}_a{a:.6g}{tag}.txt"
    L.write(dst + ".in", M, J, a, guess[0], guess[1], guess[2])
    n = "0" if D == "inf" else str(Decimal(D) - 2)
    t = time.time()
    r = subprocess.run(["/usr/bin/time", "-l", "nice", "-n", "12", f"{out}/bin/ladder_newton_dd447", dst + ".in", dst + ".part", n, "0", str(THREADS), "20", "1e-6"],
                       capture_output=True, text=True)
    sec = time.time() - t
    os.remove(dst + ".in")
    mem = re.search(r"(\d+)\s+maximum resident set size", r.stderr)
    mem = int(mem[1]) / 2**30 if mem else float("nan")
    with open(f"{out}/solver.log", "a") as f:
        f.write(f"== D {D} M {M} J {J} a {a!r}{tag}: exit {r.returncode}, {sec:.0f} s, {mem:.2f} GB\n{r.stdout}")
    rec = dict(D=D, M=M, J=J, a=a, seconds=round(sec, 1), GB=round(mem, 2), steps=len(re.findall(r"^it ", r.stdout, re.M)), exit=r.returncode, path=None)
    if r.returncode:
        if os.path.exists(dst + ".part"): os.remove(dst + ".part")
        return rec
    os.replace(dst + ".part", dst)
    _, _, _, w, Y, _ = L.read(dst)
    rec.update(path=dst, omega=w, Delta=2 * math.pi / w, A=abs(complex(Y[0, 0])))
    return rec


if __name__ == "__main__":
    out, D, M, J, a, start = sys.argv[1:7]
    M, J, a = int(M), int(J), float(a)
    rec = solve(os.path.abspath(out), D, M, J, a, load(start, M, J, a))
    print(rec)
    sys.exit(rec["exit"])
