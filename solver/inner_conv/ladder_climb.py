#!/usr/bin/env python3
"""ladder_climb.py: climb the list of echoing solutions at D = infinity, each one started from those below it (#1326).

Every coefficient of a state (Y/omega and Z/omega^2 in v = u/(u + a), a = 4 s0 of the separable solution) is continued in 1/sqrt(n + 1) through the
last solutions, and ladder_newton (ladder_newton.cpp) solves from there.  Nothing of ladder_law.py's two conditions enters a start or a solve.

    ladder_climb.py seed RAW OUT M J [n ...]          states OUT/nN.txt from s1..s4.json and s5..s7.npz of RAW (floating point, then solved)
    ladder_climb.py climb OUT n0 n1 M J [--from=5] [--threads=1]     solve n0..n1 in turn; J may be J0+dJ*n
    ladder_climb.py again OUT n M J TAG [--a=1.1]     the solved state n once more at other M, J or a (times 4 s0), as OUT/nN_TAG.txt
    ladder_climb.py table OUT [--write=CSV]           omega, A, <F^2>/2, k, gR, gI of every state in OUT"""
import cmath
import csv
import glob
import json
import os
import re
import subprocess
import sys
import time
from fractions import Fraction

import numpy as np

import ladder_law as law
from conv_v import ConvV, revar

HERE = os.path.dirname(os.path.abspath(__file__)); OPT = law.OPT; EXE = OPT.get("exe", os.path.expanduser("~/Source/out-1326law/ladder_newton"))


def write(p, M, J, a, w, Y, Z):
    x = np.stack([Y, Z], 1); x = np.stack([x.real, x.imag], -1).ravel()
    with open(p, "w") as f: f.write(f"{M} {J} {float(a)!r}\n{float(w)!r}\n" + "\n".join(map(repr, x.tolist())) + "\n")


def read(p):
    t = open(p).read().split(); M, J, a = int(t[0]), int(t[1]), float(t[2]); K = (M + 1) // 2; x = np.array(t[4:], float).reshape(J + 1, 2, K, 2)
    return M, J, a, float(t[3]), x[:, 0, :, 0] + 1j * x[:, 0, :, 1], x[:, 1, :, 0] + 1j * x[:, 1, :, 1]


def quantities(w, y):
    L = float((np.abs(y) ** 2).sum() / 2); k = law.brentq(lambda k: law.power(k) - L / w**2, 1e-4, 0.8); a, B = law.shape(k); s0 = float(law.mp.atanh(B / a) / (2 * B)) / w**2
    return L, k, s0


def fit(F, M, J): P = np.zeros((J + 1, (M + 1) // 2), complex); j, k = min(J + 1, len(F)), min(P.shape[1], F.shape[1]); P[:j, :k] = F[:j, :k]; return P


def solve(src, dst, hold=0):
    t = time.time(); r = subprocess.run(["nice", "-n", "10", EXE, src, dst + ".part", str(hold), OPT.get("threads", "1"), "14"], capture_output=True, text=True)
    out = r.stdout.strip().splitlines(); print("\n".join("   " + s for s in out[-4 if r.returncode == 0 else -14:]), f"\n   {len(out)} steps, {time.time() - t:.0f} s, exit {r.returncode}", flush=True)
    if r.returncode == 0: os.replace(dst + ".part", dst)
    return r.returncode == 0


def seed(raw, out, M, J, ns):
    for n in ns:
        if n <= 4:
            sys.path.insert(0, os.path.join(HERE, "..", "newmath")); from center import Center
            c = Center(f"{raw}/s{n}.json", N=512, J=30); w = c.w; Y0, Z0 = ((c.co(F) * c.rho ** -np.arange(c.J + 1.0)[:, None])[:26, 1:c.N // 3:2] for F in (c.Y, c.Z)); ao = np.inf
        else:
            z = np.load(f"{raw}/s{n}.npz"); s = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); Y, Z, w = s.unpack(z["x"]); Y0, Z0, ao = Y[:, s.o[s.p]], Z[:, s.o[s.p]], s.a
        q = cmath.phase(Y0[0, 0]); Y0, Z0 = (F * np.exp(-1j * q * (2 * np.arange(F.shape[1]) + 1)) for F in (Y0, Z0)); a = 4 * quantities(w, Y0[0])[2]
        Y, Z = (fit(revar(F, ao, a, 24 if n <= 4 else J), M, J) for F in (Y0, Z0)); print(f"solution {n}: M {M} J {J} a {a:.6f}", flush=True)
        for j in ([40, 60, J] if n <= 4 else [J]):                 # a short series in u starts a short one in v, which is then lengthened
            write(f"{out}/start{n}.txt", M, j, a, w, fit(Y, M, j), fit(Z, M, j))
            if not solve(f"{out}/start{n}.txt", f"{out}/n{n}.txt"): sys.exit(1)
            _, _, a, w, Y, Z = read(f"{out}/n{n}.txt")


def climb(out, n0, n1, M, Js, q):
    for n in range(n0, n1 + 1):
        J = int(eval(Js, {"n": n})); ns = list(range(n - q, n)); S = [read(f"{out}/n{m}.txt") for m in ns]; x = np.array([(m + 1) ** -0.5 for m in ns]); X = (n + 1) ** -0.5
        c = np.array([np.prod([(X - x[j]) / (x[i] - x[j]) for j in range(q) if j != i]) for i in range(q)])        # Lagrange weights
        w = float(np.sqrt(sum(ci * s[3] ** 2 * xi**2 for ci, s, xi in zip(c, S, x)) / X**2)); a = float(np.exp(sum(ci * np.log(s[2] * s[3] ** 2) for ci, s in zip(c, S))) / w**2)
        Y, Z = (sum(ci * fit(s[i], M, J) / s[3] ** p for ci, s in zip(c, S)) * w**p for i, p in ((4, 1), (5, 2)))
        print(f"solution {n} from {ns[0]}..{ns[-1]}: M {M} J {J} a {a:.6f}, start omega {w:.6f} A {abs(Y[0, 0]):.6f}", flush=True); write(f"{out}/start{n}.txt", M, J, a, w, Y, Z)
        if not solve(f"{out}/start{n}.txt", f"{out}/n{n}.txt"): sys.exit(1)


def again(out, n, M, J, tag):
    m, j, a, w, Y, Z = read(f"{out}/n{n}.txt"); b = a * float(OPT.get("a", 1)); Y, Z = (fit(F if b == a else revar(F, a, b, J), M, J) for F in (Y, Z)); write(f"{out}/start{n}_{tag}.txt", M, J, b, w, Y, Z)
    print(f"solution {n}: M {m} -> {M}, J {j} -> {J}, a {a:.6f} -> {b:.6f}", flush=True); sys.exit(not solve(f"{out}/start{n}_{tag}.txt", f"{out}/n{n}_{tag}.txt"))


def table(out):
    rows = []
    for p in sorted(glob.glob(f"{out}/n*.txt"), key=lambda p: (int(re.search(r"/n(\d+)", p)[1]), p)):
        n = int(re.search(r"/n(\d+)", p)[1]); M, J, a, w, Y, Z = read(p); y = Y[0]; L, k, s0 = quantities(w, y); g = law.conditions(k, w) - [0, 2 * np.pi * n]; h = law.harmonics(k)
        rows.append([n, M, J, f"{a:.8f}", f"{w:.12f}", f"{2 * np.pi / w:.12f}", f"{y[0].real:.12f}", f"{L:.9f}", f"{abs(y[1] / y[0]):.8f}", f"{cmath.phase(y[1] / y[0]) % (2 * np.pi):.8f}", f"{abs(y[2] / y[0]):.8f}", f"{k:.8f}", f"{g[0]:.6f}", f"{g[1]:.6f}", f"{np.abs(Y[-1]).max() / np.abs(Y[0]).max():.1e}", f"{np.abs(Y[:, -1]).max() / np.abs(Y[0]).max():.1e}", os.path.basename(p)])
        print(*rows[-1])
    if "write" in OPT:
        with open(OPT["write"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([["solution", "M", "J", "a", "omega", "Delta", "A", "mean_F2_half", "h3_over_A", "h3_phase", "h5_over_A", "k", "gR", "gI", "tail_J", "tail_M", "state"]] + rows)


if __name__ == "__main__":
    np.seterr(all="ignore"); v = [a for a in sys.argv[1:] if not a.startswith("--")]
    if v[:1] == ["seed"]: seed(v[1], v[2], int(v[3]), int(v[4]), [int(q) for q in v[5:]] or range(1, 8))
    elif v[:1] == ["climb"]: climb(v[1], int(v[2]), int(v[3]), int(v[4]), v[5], int(OPT.get("from", 5)))
    elif v[:1] == ["again"]: again(v[1], int(v[2]), int(v[3]), int(v[4]), v[5])
    elif v[:1] == ["table"]: table(v[1])
    else: print(__doc__)
