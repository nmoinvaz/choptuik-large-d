#!/usr/bin/env python3
"""six_solve.py: one solve of ladder_newton_n for the solution-6 scripts six_walk.py and six_nodes.py (#1326).

    six_solve.py OUT D M J a START.txt     solve at D (as written: a decimal or inf) from START, re-expanded to this a; OUT/states gets the state
OUT/bin/ladder_newton_e is the solver (FL 4, IL 2).  Each solve is appended to OUT/solver.log with its exit code, seconds and peak memory."""
import math
import os
import re
import subprocess
import sys
import time
from decimal import Decimal

import ladder_n as L
from conv_v import revar

THREADS = 2


def x_of(D):
    return 0.0 if D == "inf" else 1 / (float(D) - 2)


def load(path, M, J, a):
    """the state at path as (w, Y, Z) at this M, J and a"""
    M0, J0, a0, w, Y, Z = L.read(path)
    if a != a0: Y, Z = revar(Y, a0, a, J), revar(Z, a0, a, J)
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
    r = subprocess.run(["/usr/bin/time", "-l", "nice", "-n", "12", f"{out}/bin/ladder_newton_e", dst + ".in", dst + ".part", n, "0", str(THREADS), "20"],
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
