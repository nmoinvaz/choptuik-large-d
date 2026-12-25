#!/usr/bin/env python3
"""ladder_low.py: states of ladder_newton_n followed in D, down from D = infinity, at one M, J and a (#1326).

    ladder_low.py walk OUT SOL M J A D... --from=STATE.txt   solve at each D in turn; STATE is a D = infinity state, or earlier states A,B,C of this walk
Each solve starts from the polynomial in x = 1/(D - 2) through the last four states, coefficient by coefficient.  A solve that fails is retried from half
way.  OUT/sSOL_DD_MM_JJ_aA.txt holds each state, and OUT/walk.csv gets solution,D,Delta,M,J,a,decades,steps,seconds (D = inf is written as inf)."""
import os
import re
import sys

import numpy as np

import ladder_n as L
from conv_v import revar

EXE = os.path.expanduser("~/Source/out-1326n9/bin/ladder_newton_e")


def x_of(D):
    return 0.0 if D == "inf" else 1 / (float(D) - 2)


def D_of(x):
    return "inf" if x == 0 else f"{2 + 1 / x:.6g}"


def load(p):
    M, J, a, w, Y, Z = L.read(p); return dict(M=M, J=J, a=a, w=w, Y=Y, Z=Z)


def shape(s, M, J, a):
    Y, Z = s["Y"], s["Z"]
    if a != s["a"]: Y, Z = revar(Y, s["a"], a, J), revar(Z, s["a"], a, J)
    return dict(M=M, J=J, a=a, w=s["w"], Y=L.fit(Y, M, J), Z=L.fit(Z, M, J))


def guess(done, x):
    """the polynomial through the last four (x, state), at x"""
    last = done[-4:]; X = [u for u, _ in last]
    c = [np.prod([(x - X[j]) / (X[i] - X[j]) for j in range(len(X)) if j != i]) for i in range(len(X))]
    return {**last[-1][1], **{k: sum(ci * s[k] for ci, (_, s) in zip(c, last)) for k in ("w", "Y", "Z")}}


def solve(out, sol, x, start):
    M, J, a, D = start["M"], start["J"], start["a"], D_of(x); base = f"{out}/s{sol}_D{D}_M{M}_J{J}_a{a:g}"
    L.write(base + ".in", M, J, a, start["w"], start["Y"], start["Z"]); rc, line, sec = L.solve(base + ".in", base + ".npz", D, EXE)
    if rc: print(f"solution {sol} D {D} M {M} J {J} a {a:g}: no solve, exit {rc}, {sec:.0f} s: {line.splitlines()[-2:]}", flush=True); return None
    s = load(base + ".txt"); delta = 2 * np.pi / s["w"]; dec = L.growth(line); steps = int(line.split()[0])
    with open(f"{out}/walk.csv", "a") as f: f.write(f"{sol},{D},{delta:.12f},{M},{J},{a:g},{dec:.0f},{steps},{sec:.0f}\n")
    print(f"solution {sol} D {D} M {M} J {J} a {a:g}: Delta {delta:.12f}  {dec:.0f} decades  {steps} steps  {sec:.0f} s", flush=True)
    os.remove(base + ".in"); return s


def walk(out, sol, M, J, a, Ds, start):
    done = []
    for p in start:
        s = load(p); m = re.search(r"_D([0-9.]+|inf)_M", p); done.append((x_of(m[1]) if m else 0.0, shape(s, M, J, a)))
    if len(done) == 1 and done[0][0] == 0:
        s = solve(out, sol, 0.0, done[0][1])
        if s is None: return
        done = [(0.0, s)]
    for D in Ds:
        todo = [x_of(D)]; tries = 0
        while todo:
            x = todo[-1]; g = guess(done, x); s = solve(out, sol, x, g)
            if s is not None and abs(s["w"] - g["w"]) > 0.08 * s["w"] and len(done) > 1: print(f"   D {D_of(x)}: omega far from the predicted one, not taken", flush=True); s = None
            if s is None:
                tries += 1
                if tries > 4: print(f"solution {sol}: stopped before D {D_of(x)}", flush=True); return
                todo.append((done[-1][0] + x) / 2); continue
            done.append((x, s)); todo.pop()


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if a[0] == "walk": os.makedirs(a[1], exist_ok=True); walk(a[1], a[2], int(a[3]), int(a[4]), float(a[5]), a[6:], kw["from"].split(","))
