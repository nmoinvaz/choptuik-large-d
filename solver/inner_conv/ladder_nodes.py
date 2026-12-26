#!/usr/bin/env python3
"""ladder_nodes.py: one solution at the nodes of its polynomial in x = 1/(D - 2), from the states of ladder_low.py's walk (#1326).

    ladder_nodes.py SOL D_LOW WALKDIR OUT [--M=25,33] [--J=160,200] [--nodes=20] [--held=300,50,16] [--part=0/1] [--Jlow=250,300] [--da=0.002]
The nodes are D_j = 2 + 2 (D_LOW - 2)/(1 + cos(pi j/(nodes - 1))), of which the last is D = infinity, then the held-out D.  Each is solved at (M1, J1),
(M2, J1) and (M2, J2) (J 130 and 170 from D = 112 up, --Jlow from D = 68 down; --da adds OUT/a.csv: the change of Delta at a + da), starting from the walk's four nearest states.  OUT/nodes.csv gets solution,D,kind,Delta,M,J,a,M_step,J_step,seconds; Delta is that
of (M2, J2), and each step is the change of Delta.  A D already there is skipped.

    ladder_nodes.py SOL WALKDIR --rows=NODES.csv      the same test on stored rows; exit 1 if one is refused
A node off the walk's interpolation there by more than 2e-3 of the walk's range of Delta is refused: it is another solution."""
import csv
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


def walk_states(sol, walk):
    """the walk's states of the second a that has most of them, as {a: {x: file}}'s largest entry"""
    files = {}
    for p in sorted(glob.glob(f"{walk}/s{sol}_D*_M*_J*.txt")):
        m = re.search(r"_D([0-9.]+|inf)_M\d+_J\d+_a([0-9.]+)\.txt$", p)
        if m: files.setdefault(float(m[2]), {})[W.x_of(m[1])] = p
    a = max(files, key=lambda k: len(files[k])); return a, files[a]


def band_of(known):
    curve = [2 * np.pi / W.load(p)["w"] for p in known.values()]; return 2e-3 * (max(curve) - min(curve))                                             # an M 17 walk is itself off by up to 1e-3 of the range


def rows(sol, walk, table):
    """the rows of a nodes.csv against the walk's interpolation at their D; returns the number refused"""
    a, known = walk_states(sol, walk); band = band_of(known); bad = 0
    for r in csv.reader(open(table)):
        if r[0] != str(sol) or r[1] == "inf": continue
        x = W.x_of(r[1]); near = sorted(sorted(known, key=lambda u: abs(u - x))[:4]); was = 2 * np.pi / W.guess([(u, W.shape(W.load(known[u]), 25, 210, a)) for u in near], x)["w"]
        off = float(r[3]) - was; bad += abs(off) > band
        print(f"solution {sol} D {r[1]}: {'refused' if abs(off) > band else 'taken'}, Delta {float(r[3]):.10f} is {off:+.1e} from the walk's {was:.10f} (limit {band:.1e})", flush=True)
    return bad


def run(sol, Dlow, walk, out, Ms, Js, n, held, part, Jlow=None, da=0.0):
    a, known = walk_states(sol, walk)
    done = {l.split(",")[1] for p in glob.glob(f"{os.path.dirname(out)}/s{sol}*/nodes.csv") for l in open(p)}          # this solution's other parts too
    todo = [(D, "node") for D in nodes(Dlow, n)][::-1] + [(D, "held") for D in held]
    band = band_of(known)
    for D, kind in todo[part[0]::part[1]]:
        if D in done: continue
        x = W.x_of(D); near = sorted(sorted(known, key=lambda u: abs(u - x))[:4]); g = start = W.guess([(u, W.shape(W.load(known[u]), Ms[0], Js[0], a)) for u in near], x)          # walk states may differ in M and J
        got, ws, sec = [], [], 0.0
        J1, J2 = (130, 170) if x <= 1 / 110 else Jlow if Jlow and x >= 1 / 66 else Js                 # fewer powers above D = 112, Jlow from D = 68 down
        for M, J in ((Ms[0], J1), (Ms[1], J1), (Ms[1], J2)):
            t = time.time(); s = W.solve(out, sol, x, W.shape(g, M, J, a)); sec += time.time() - t
            if s is None: break
            g = s; got.append(2 * np.pi / s["w"]); ws.append(s["wd"])
        if len(got) < 3: print(f"solution {sol} D {D}: no node", flush=True); continue
        dM, dJ = (float(Decimal(got[2]) * (ws[i] - ws[i + 1]) / ws[2]) for i in (0, 1))                   # changes of Delta = 2 pi/omega
        was = 2 * np.pi / start["w"]
        if abs(got[2] - was) > band:                                                                  # another solution solves the same equations
            print(f"solution {sol} D {D}: refused, Delta {got[2]:.10f} is {got[2] - was:+.1e} from the walk's {was:.10f} (limit {band:.1e})", flush=True); continue
        with open(f"{out}/nodes.csv", "a") as f: f.write(f"{sol},{D},{kind},{got[2]:.12f},{Ms[1]},{J2},{a:g},{abs(dM):.1e},{abs(dJ):.1e},{sec:.0f}\n")
        print(f"solution {sol} D {D}: Delta {got[2]:.12f}  M step {dM:+.1e}  J step {dJ:+.1e}  {sec:.0f} s", flush=True)
        if not da: continue
        t = time.time(); s = W.solve(out, sol, x, W.shape(g, Ms[1], J2, a + da))                             # the same M and J at a second a
        if s is None: print(f"solution {sol} D {D}: no solve at a {a + da:g}", flush=True); continue
        d = float(Decimal(got[2]) * (ws[2] - s["wd"]) / s["wd"])
        with open(f"{out}/a.csv", "a") as f: f.write(f"{sol},{D},{Ms[1]},{J2},{a:g},{a + da:g},{d:+.1e},{time.time() - t:.0f}\n")
        print(f"solution {sol} D {D}: a {a:g} to {a + da:g} moves Delta {d:+.1e}", flush=True)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if "rows" in kw: sys.exit(int(rows(a[0], a[1], kw["rows"]) > 0))
    os.makedirs(a[3], exist_ok=True)
    run(a[0], float(a[1]), a[2], a[3], [int(v) for v in kw.get("M", "25,33").split(",")], [int(v) for v in kw.get("J", "160,200").split(",")], int(kw.get("nodes", 20)), kw.get("held", "300,50,16").split(","), [int(v) for v in kw.get("part", "0/1").split("/")], [int(v) for v in kw["Jlow"].split(",")] if "Jlow" in kw else None, float(kw.get("da", 0)))
