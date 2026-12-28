#!/usr/bin/env python3
"""ladder_low.py: states of the series solver ladder/ followed in D, down from D = infinity, at one M, J and a (#1326).

    ladder_low.py walk OUT SOL M J A D... --from=STATE.txt [--dx=0.00025] [--exe=PATH]  solve at each D in turn; STATE is a D = infinity state, or earlier states A,B,C
    ladder_low.py refine OUT SOL STATE.txt:M:J ... [--exe=PATH]  a stored state solved again at its D with another M and J, and the change of Delta
Each solve starts from the polynomial in x = 1/(D - 2) through the last four states, coefficient by coefficient.  The step in x adapts: a solve that fails,
or whose omega or first coefficient miss the prediction by more than 0.4% (1% for the first two), is not taken and the step is halved, so that the walk
does not pass to another solution.  The exit code is 2 when the solver binary is missing, and 1 when a walk stops before its last D or a first or refined solve fails.  OUT/sSOL_DD_MM_JJ_aA.txt holds each state, and OUT/walk.csv gets solution,D,Delta,M,J,a,decades,steps,seconds (D = inf is written as inf)."""
import os
import re
import sys
from decimal import Decimal, getcontext

import numpy as np

import ladder_n as L
from conv_v import revar

getcontext().prec = 60
EXE = L.EXE


def x_of(D):
    return 0.0 if D == "inf" else 1 / (float(D) - 2)


def D_of(x):
    return "inf" if x == 0 else f"{2 + 1 / x:.6g}"


def load(p):
    M, J, a, w, Y, Z = L.read(p)
    with open(p) as f: wd = Decimal(f.read(4000).split()[3])                        # omega with all its digits, for steps below a double's
    return dict(M=M, J=J, a=a, w=w, wd=wd, Y=Y, Z=Z)


def shape(s, M, J, a):
    Y, Z = s["Y"], s["Z"]
    if a != s["a"]: Y, Z = revar(Y, s["a"], a, J), revar(Z, s["a"], a, J)
    return dict(M=M, J=J, a=a, w=s["w"], Y=L.fit(Y, M, J), Z=L.fit(Z, M, J))


def guess(done, x):
    """the polynomial through the last four (x, state), at x"""
    last = done[-4:]; X = [u for u, _ in last]
    c = [np.prod([(x - X[j]) / (X[i] - X[j]) for j in range(len(X)) if j != i]) for i in range(len(X))]
    return {**last[-1][1], **{k: sum(ci * s[k] for ci, (_, s) in zip(c, last)) for k in ("w", "Y", "Z")}}


def solve(out, sol, x, start, exe=EXE):
    M, J, a, D = start["M"], start["J"], start["a"], D_of(x); base = f"{out}/s{sol}_D{D}_M{M}_J{J}_a{a:g}"
    L.write(base + ".in", M, J, a, start["w"], start["Y"], start["Z"]); rc, line, sec = L.solve(base + ".in", base + ".npz", D, exe)
    if rc: print(f"solution {sol} D {D} M {M} J {J} a {a:g}: no solve, exit {rc}, {sec:.0f} s: {line.splitlines()[-2:]}", flush=True); return None
    s = load(base + ".txt"); delta = 2 * np.pi / s["w"]; dec = L.growth(line); steps = int(line.split()[0])
    with open(f"{out}/walk.csv", "a") as f: f.write(f"{sol},{D},{delta:.12f},{M},{J},{a:g},{dec:.0f},{steps},{sec:.0f}\n")
    print(f"solution {sol} D {D} M {M} J {J} a {a:g}: Delta {delta:.12f}  {dec:.0f} decades  {steps} steps  {sec:.0f} s", flush=True)
    os.remove(base + ".in"); s["base"] = base; return s


def refine(out, sol, jobs, exe=EXE):
    ok = True
    for job in jobs:
        p, M, J = job.rsplit(":", 2); s = load(p); m = re.search(r"_D([0-9.]+|inf)_M", p); t = solve(out, sol, x_of(m[1]), shape(s, int(M), int(J), s["a"]), exe); ok &= t is not None
        if t is not None: a, b = (2 * np.pi / v["w"] for v in (s, t)); print(f"refined {sol} D {m[1]}: M {s['M']} J {s['J']} {a:.12f} -> M {M} J {J} {b:.12f}, change {b - a:+.2e}", flush=True)
    return ok


def walk(out, sol, M, J, a, Ds, start, dx=0.00025, exe=EXE):
    done = []
    for p in start:
        s = load(p); m = re.search(r"_D([0-9.]+|inf)_M", p); done.append((x_of(m[1]) if m else 0.0, shape(s, M, J, a)))
    if len(done) == 1 and done[0][0] == 0:
        s = solve(out, sol, 0.0, done[0][1], exe)
        if s is None: return False
        done = [(0.0, s)]
    for D in Ds:
        xt = x_of(D)
        while done[-1][0] < xt - 1e-12:
            x0 = done[-1][0]; x = xt if x0 + 1.3 * dx >= xt else x0 + dx; g = guess(done, x); s = solve(out, sol, x, g, exe)
            tol = 0.004 if len(done) > 2 else 0.01
            miss = None if s is None else max(abs(s["w"] - g["w"]) / s["w"], abs(abs(s["Y"][0, 0]) - abs(g["Y"][0, 0])) / abs(s["Y"][0, 0]))
            if miss is None or miss > tol:
                if miss is not None:
                    print(f"   D {D_of(x)}: {miss:.1e} from the prediction, not taken", flush=True)
                    for e in ("txt", "npz"): os.replace(f"{s['base']}.{e}", f"{s['base']}.rejected.{e}")
                dx = (x - x0) / 2
                if dx < 2e-6: print(f"solution {sol}: stopped before D {D_of(x)}", flush=True); return False
                continue
            done.append((x, s)); dx = (x - x0) * min(2.0, max(0.6, (tol / 4 / max(miss, 1e-12)) ** (1 / 3)))
    return True


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--")); exe = kw.get("exe", EXE)
    if not a or a[0] not in ("walk", "refine"): sys.exit(__doc__)
    if not (os.path.isfile(exe) and os.access(exe, os.X_OK)): print(f"ladder_low.py: the solver binary {exe} is missing; build it with cd ladder && RUSTFLAGS=\"-C target-cpu=native\" cargo build --release --locked", file=sys.stderr); sys.exit(2)
    os.makedirs(a[1], exist_ok=True)
    if a[0] == "walk": ok = walk(a[1], a[2], int(a[3]), int(a[4]), float(a[5]), a[6:], kw["from"].split(","), float(kw.get("dx", 0.00025)), exe)
    else: ok = refine(a[1], a[2], a[3:], exe)
    sys.exit(0 if ok else 1)
