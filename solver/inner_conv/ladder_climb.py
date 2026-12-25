#!/usr/bin/env python3
"""ladder_climb.py: climb the list of echoing solutions at D = infinity, each one started from those below it (#1326).

Every coefficient of a state (Y/omega and Z/omega^2 in v = u/(u + a), a = 4 s0 of the separable solution) is continued in 1/sqrt(n + 1) through the
last solutions, and ladder_newton (ladder_newton.cpp) solves from there.  Nothing of ladder_law.py's two conditions enters a start or a solve.

    ladder_climb.py seed RAW OUT M J [n ...]          states OUT/nN.txt from s1..s4.json and s5..s7.npz of RAW (floating point, then solved)
    ladder_climb.py climb OUT n0 n1 M J [--from=5] [--threads=1] [--start=m]     solve n0..n1 in turn, refusing a root that is already in OUT (--start=m starts from m, a test of that); J may be J0+dJ*n, but never above the J of the states below
    ladder_climb.py ladder OUT n M1,M2,... J          the solved state n at each M in turn, as OUT/nN_Mm.txt, and the last one as OUT/nN.txt
    ladder_climb.py verify OUT n ...                  the solved state n at J + 30 and at J + 30 with 0.8 a, and its residual by conv_v.py: one row of OUT/verify.csv
    ladder_climb.py again OUT n M J TAG [--a=1.1]     the solved state n once more at other M, J or a (times 4 s0), as OUT/nN_TAG.txt
    ladder_climb.py residual OUT                      each state in the equations of conv_v.py, which shares no code with ladder_newton (its phase: Re Y_(0,1) = 0); exit 1 above 1e-10
    ladder_climb.py count OUT n0 n1 M J [--width=3] [--points=10]     the zeros of g(A, omega) in a loop around solutions n0..n1, by its winding number
    ladder_climb.py table OUT [--write=CSV]           omega, A, <F^2>/2, k, gR, gI of every state in OUT"""
import cmath
import csv
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time
from fractions import Fraction

import numpy as np

import ladder_law as law
from conv_v import ConvV, revar

HERE = os.path.dirname(os.path.abspath(__file__)); OPT = law.OPT; EXE = os.path.abspath(OPT.get("exe", os.path.expanduser("~/Source/out-1326law/ladder_newton")))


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
    t = time.time(); r = subprocess.run(["nice", "-n", "10", EXE, src, dst + ".part", str(hold), OPT.get("threads", "1"), "24"], capture_output=True, text=True)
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
        q = cmath.phase(Y0[0, 0]); Y0, Z0 = (F * np.exp(-1j * q * (2 * np.arange(F.shape[1]) + 1)) for F in (Y0, Z0)); a = 4 * float(OPT.get("a", 0.65)) * quantities(w, Y0[0])[2]
        Y, Z = (fit(revar(F, ao, a, 24 if n <= 4 else J), M, J) for F in (Y0, Z0)); print(f"solution {n}: M {M} J {J} a {a:.6f}", flush=True)
        for j in ([40, 60, J] if n <= 4 else [J]):                 # a short series in u starts a short one in v, which is then lengthened
            write(f"{out}/start{n}.txt", M, j, a, w, fit(Y, M, j), fit(Z, M, j))
            if not solve(f"{out}/start{n}.txt", f"{out}/n{n}.txt"): sys.exit(1)
            _, _, a, w, Y, Z = read(f"{out}/n{n}.txt")


def climb(out, n0, n1, M, Js, q):
    for n in range(n0, n1 + 1):
        J = int(eval(Js, {"n": n})); ns = list(range(n - q, n)); S = [read(f"{out}/n{m}.txt") for m in ns]; J = min([J] + [s[1] for s in S]); x = np.array([(m + 1) ** -0.5 for m in ns]); X = (n + 1) ** -0.5
        c = np.array([np.prod([(X - x[j]) / (x[i] - x[j]) for j in range(q) if j != i]) for i in range(q)])        # Lagrange weights
        w = float(np.sqrt(sum(ci * s[3] ** 2 * xi**2 for ci, s, xi in zip(c, S, x)) / X**2)); a = float(np.exp(sum(ci * np.log(s[2] * s[3] ** 2) for ci, s in zip(c, S))) / w**2)
        Y, Z = (sum(ci * fit(s[i], M, J) / s[3] ** p for ci, s in zip(c, S)) * w**p for i, p in ((4, 1), (5, 2)))
        if "start" in OPT: _, _, a, w, Y, Z = read(f"{out}/n{OPT['start']}.txt"); Y, Z = fit(Y, M, J), fit(Z, M, J)
        print(f"solution {n} from {ns[0]}..{ns[-1]}: M {M} J {J} a {a:.6f}, start omega {w:.6f} A {abs(Y[0, 0]):.6f}", flush=True); write(f"{out}/start{n}.txt", M, J, a, w, Y, Z)
        if not solve(f"{out}/start{n}.txt", f"{out}/free{n}.txt"): sys.exit(1)
        _, _, _, wg, Yg, _ = read(f"{out}/free{n}.txt"); dw, dA = S[-1][3] - S[-2][3], abs(S[-1][4][0, 0]) - abs(S[-2][4][0, 0])
        for p in glob.glob(f"{out}/n*.txt"):                       # the same root under a new number
            o = read(p)
            if os.path.basename(p) != f"n{n}.txt" and np.hypot((wg - o[3]) / dw, (abs(Yg[0, 0]) - abs(o[4][0, 0])) / dA) < 0.1: sys.exit(f"REFUSED: solution {n} came out as {os.path.basename(p)}, omega {wg:.9f}")
        if abs(wg - w) > 0.1 * dw: sys.exit(f"REFUSED: solution {n}: omega {wg:.6f} is not the root near {w:.6f}")
        os.replace(f"{out}/free{n}.txt", f"{out}/n{n}.txt")


def ladder(out, n, Ms, J):
    _, _, a, w, Y, Z = read(f"{out}/n{n}.txt"); last = None
    for M in map(int, Ms.split(",")):
        p = f"{out}/n{n}_M{M}.txt"; print(f"solution {n}: M {M} J {J} a {a:.6f}", flush=True); write(f"{out}/start{n}.txt", M, J, a, w, fit(Y, M, J), fit(Z, M, J))
        if not solve(f"{out}/start{n}.txt", p): sys.exit(1)
        _, _, a, w, Y, Z = read(p); D = 2 * np.pi / w; print(f"solution {n}  M {M}  J {J}  Delta {D:.15f}  A {Y[0, 0].real:.13f}  change {D - last if last else np.nan:+.2e}", flush=True); last = D
    shutil.copy(p, f"{out}/n{n}.txt")


CERTIFIED = {1: "1.643893745125357513722869", 2: "1.49602278100773744865"}     # proof/A_all.md; proof/A_all_second_nk.md


def delta(p): mp = law.mp; mp.mp.dps = 45; w = mp.mpf(open(p).read(4000).split()[3]); d = 2 * mp.pi / w; mp.mp.dps = 15; return d


def reside(p, s=1.0): M, J, a, w, Y, Z = read(p); c = ConvV(M, J, a, 0.0); q = 1j ** np.arange(1, M + 1, 2); return float(np.abs(c.res(c.pack(Y * q * s, Z * q, w))).max())


def verify(out, n):
    p = f"{out}/n{n}.txt"; M, J, a, w, Y, Z = read(p); d = delta(p); got = []; mp = law.mp
    for tag, j, b in (("J", J + 30, a), ("a", J + 30, 0.8 * a)):
        Y1, Z1 = (fit(F if b == a else revar(F, a, b, j), M, j) for F in (Y, Z)); q = f"{out}/v{n}_{tag}.txt"; print(f"solution {n}: M {M} J {j} a {b:.6f}", flush=True); write(f"{out}/start{n}.txt", M, j, b, w, Y1, Z1)
        if not solve(f"{out}/start{n}.txt", q): sys.exit(1)
        got.append(delta(q) - d)
    lad = sorted((read_M(f), f) for f in glob.glob(f"{out}/n{n}_M*.txt")); steps = [(m, delta(f)) for m, f in lad]; mp.mp.dps = 30
    ch = " ".join(f"{m1}:{mp.nstr(d1 - d0, 3)}" for (m0, d0), (m1, d1) in zip(steps, steps[1:])); L, k, s0 = quantities(w, Y[0])
    row = [n, M, J, f"{a:.8f}", mp.nstr(d, 26), f"{Y[0, 0].real:.14f}", ch, mp.nstr(got[0], 3), mp.nstr(got[1], 3), f"{reside(p):.1e}", mp.nstr(d - mp.mpf(CERTIFIED[n]), 3) if n in CERTIFIED else "", f"{np.abs(Y[:, -1]).max() / np.abs(Y[0]).max():.1e}"]; mp.mp.dps = 15
    new = not os.path.exists(f"{out}/verify.csv")
    with open(f"{out}/verify.csv", "a", newline="") as f:
        c = csv.writer(f, lineterminator="\n")
        if new: c.writerow(["solution", "M", "J", "a", "Delta", "A", "Delta_change_at_each_M", "change_J_plus_30", "change_J_plus_30_a_times_0.8", "residual_by_conv_v", "minus_certified", "last_harmonic_over_first"])
        c.writerow(row)
    print(*row, flush=True)


def read_M(p): return int(open(p).readline().split()[0])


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


def residual(out):
    bad = 0
    for p in sorted(glob.glob(f"{out}/n*.txt")):
        r = reside(p); bad += not r < 1e-10; print(f"{os.path.basename(p):24s} largest residual by conv_v.py {r:.1e}   (with Y off by 1e-6: {reside(p, 1 + 1e-6):.1e})", flush=True)
    sys.exit(bad > 0)


def count(out, n0, n1, M, J):
    """The solutions are the zeros of g(A, omega).  The loop is a rectangle in the two conditions of ladder_law_tail.py, half a step of the
    phase beyond n0 and n1 and +-W in the size; g comes from held solves, each started from the last one."""
    from scipy.optimize import fsolve
    import ladder_law_tail as tail
    S = {n: read(f"{out}/n{n}.txt") for n in range(n0, n1 + 1)}; q = {}
    for n, s in S.items(): L, k, _ = quantities(s[3], s[4][0]); q[n] = (k, s[3], tail.conditions(k, s[3]), abs(s[4][0, 0]) ** 2 / L)
    W, N = float(OPT.get("width", 3)), int(OPT.get("points", 12)); lo, hi = q[n0][2][0] - 1, q[n1][2][0] + 1; sz = lambda p: np.interp(p, [q[n][2][0] for n in q], [q[n][2][1] for n in q]); ra = lambda p: np.interp(p, [q[n][2][0] for n in q], [q[n][3] for n in q])
    cs = [(lo, -W), (hi, -W), (hi, W), (lo, W), (lo, -W)]; P = []
    for (p0, w0), (p1, w1) in zip(cs, cs[1:]): c = int(np.ceil(N * max(abs(p1 - p0) / 2, abs(w1 - w0) / 6))); P += [(p0 + (p1 - p0) * i / c, w0 + (w1 - w0) * i / c) for i in range(c)]
    P.append(P[0]); _, _, a, wl, Y, Z = S[n0]; a *= float(OPT.get("a", 1)); Y, Z = (fit(revar(F, S[n0][2], a, J) if a != S[n0][2] else F, M, J) for F in (Y, Z)); st = np.array(q[n0][:2]); arg, tot, big = None, 0.0, 0.0
    path = [(q[n0][2][0] - j / 4, -W * j / 4) for j in range(1, 4)] + P; moves = 3
    for i, (p, r) in enumerate(path):
        st = fsolve(lambda z: tail.conditions(*z) - [p, sz(p) + r], st); k, w = map(float, st); A = np.sqrt(ra(p) * law.power(k)) * w; Y = Y * (A / abs(Y[0, 0]))
        if i > 0:                                                  # a new map keeps g small; it changes g by a factor without zeros, and the last point has the first one's map
            b = a0 if i == len(path) - 1 else a * float(np.clip((0.1 / size) ** (1 / (J + 1)), 0.93, 1.07)); Y, Z = (fit(revar(F, a, b, J), M, J) for F in (Y, Z)); a = b
        write(f"{out}/loop.in", M, J, a, w, Y, Z)
        r_ = subprocess.run(["nice", "-n", "10", EXE, f"{out}/loop.in", f"{out}/loop.out", "1", OPT.get("threads", "1"), "40"], capture_output=True, text=True)
        if r_.returncode: print(r_.stdout[-600:]); sys.exit("a held solve failed")
        _, _, _, _, Y, Z = read(f"{out}/loop.out"); g = [complex(*map(float, x.split()[1:])) for x in r_.stdout.splitlines() if x.startswith("g ")][-1]; b1 = cmath.phase(g)
        size = abs(g); a0 = a if i == moves else (a0 if i > moves else a)
        if i > moves: d = (b1 - arg + np.pi) % (2 * np.pi) - np.pi; tot += d; big = max(big, abs(d)); print(f"  {i - moves:3d}  phase {p:+.3f}  size {r:+.2f}  A {A:.5f} omega {w:.5f}  |g| {abs(g):.3e}  arg {b1:+.3f}  step {d:+.3f}", flush=True)
        arg = b1
    print(f"solutions {n0} to {n1}: winding number of g {tot / 2 / np.pi:+.4f} (largest step of the argument {big:.2f}), {n1 - n0 + 1} known zeros inside")


if __name__ == "__main__":
    np.seterr(all="ignore"); v = [a for a in sys.argv[1:] if not a.startswith("--")]
    if v[:1] == ["seed"]: seed(v[1], v[2], int(v[3]), int(v[4]), [int(q) for q in v[5:]] or range(1, 8))
    elif v[:1] == ["climb"]: climb(v[1], int(v[2]), int(v[3]), int(v[4]), v[5], int(OPT.get("from", 5)))
    elif v[:1] == ["again"]: again(v[1], int(v[2]), int(v[3]), int(v[4]), v[5])
    elif v[:1] == ["ladder"]: ladder(v[1], int(v[2]), v[3], int(v[4]))
    elif v[:1] == ["verify"]: [verify(v[1], int(n)) for n in v[2:]]
    elif v[:1] == ["residual"]: residual(v[1])
    elif v[:1] == ["count"]: count(v[1], *map(int, v[2:6]))
    elif v[:1] == ["table"]: table(v[1])
    else: print(__doc__)
