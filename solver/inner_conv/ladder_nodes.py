#!/usr/bin/env python3
"""ladder_nodes.py: one solution at the nodes of its polynomial in x = 1/(D - 2), from the states of ladder_low.py's walk (#1326).

    ladder_nodes.py SOL D_LOW WALKDIR OUT [--M=25,33] [--J=160,200] [--nodes=20] [--held=300,50,16] [--part=0/1]
The nodes are D_j = 2 + 2 (D_LOW - 2)/(1 + cos(pi j/(nodes - 1))), of which the last is D = infinity, then the held-out D.  Each is solved at (M1, J1),
(M2, J1) and (M2, J2) (J 130 and 170 from D = 100 up), starting from the walk's four nearest states.  OUT/nodes.csv gets solution,D,kind,Delta,M,J,a,M_step,J_step,seconds; Delta is that
of (M2, J2), and each step is the change of Delta.  A D already there is skipped."""
import glob
import math
import os
import time
from decimal import Decimal
import re
import sys

import numpy as np

import ladder_low as W


def nodes(Dlow, n):
    out = []
    for j in range(n):
        c = 1 + math.cos(math.pi * j / (n - 1))
        out.append("inf" if c < 1e-12 else f"{2 + 2 * (Dlow - 2) / c:.6g}")        # the string the solver, the file and the row share
    return out


def run(sol, Dlow, walk, out, Ms, Js, n, held, part):
    files = {}
    for p in glob.glob(f"{walk}/s{sol}_D*_M*_J*.txt"):
        m = re.search(r"_D([0-9.]+|inf)_M\d+_J\d+_a([0-9.]+)\.txt$", p)
        if m: files.setdefault(float(m[2]), {})[W.x_of(m[1])] = p
    a = max(files, key=lambda k: len(files[k])); known = files[a]
    done = {l.split(",")[1] for p in glob.glob(f"{os.path.dirname(out)}/s{sol}*/nodes.csv") for l in open(p)}          # this solution's other parts too
    todo = [(D, "node") for D in nodes(Dlow, n)][::-1] + [(D, "held") for D in held]
    for D, kind in todo[part[0]::part[1]]:
        if D in done: continue
        x = W.x_of(D); near = sorted(sorted(known, key=lambda u: abs(u - x))[:4]); g = W.guess([(u, W.shape(W.load(known[u]), Ms[0], Js[0], a)) for u in near], x)          # walk states may differ in M and J
        got, ws, sec = [], [], 0.0
        J1, J2 = (130, 170) if x <= 1 / 98 else Js                                                    # D = 100 and up needs fewer powers
        for M, J in ((Ms[0], J1), (Ms[1], J1), (Ms[1], J2)):
            t = time.time(); s = W.solve(out, sol, x, W.shape(g, M, J, a)); sec += time.time() - t
            if s is None: break
            g = s; got.append(2 * np.pi / s["w"]); ws.append(s["wd"])
        if len(got) < 3: print(f"solution {sol} D {D}: no node", flush=True); continue
        dM, dJ = (float(Decimal(got[2]) * (ws[i] - ws[i + 1]) / ws[2]) for i in (0, 1))                   # changes of Delta = 2 pi/omega
        with open(f"{out}/nodes.csv", "a") as f: f.write(f"{sol},{D},{kind},{got[2]:.12f},{Ms[1]},{J2},{a:g},{abs(dM):.1e},{abs(dJ):.1e},{sec:.0f}\n")
        print(f"solution {sol} D {D}: Delta {got[2]:.12f}  M step {dM:+.1e}  J step {dJ:+.1e}  {sec:.0f} s", flush=True)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    os.makedirs(a[3], exist_ok=True)
    run(a[0], float(a[1]), a[2], a[3], [int(v) for v in kw.get("M", "25,33").split(",")], [int(v) for v in kw.get("J", "160,200").split(",")], int(kw.get("nodes", 20)), kw.get("held", "300,50,16").split(","), [int(v) for v in kw.get("part", "0/1").split("/")])
