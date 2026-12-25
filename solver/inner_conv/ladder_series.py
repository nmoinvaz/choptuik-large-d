#!/usr/bin/env python3
"""ladder_series.py: points of hp/data/points_series.csv by ladder_newton_n, at each D solves at two M and two J (#1326).

    ladder_series.py climb DIR SOLUTION D START.npz J M...   solve at each M in turn until Delta moves by less than 1e-9
    ladder_series.py walk DIR SOLUTION J M D... --from=A.npz[,B.npz,...]   walk in D; the start is the polynomial in e = 1/(D - 2) through
                                                             the last states (up to 5); stops at the first D that does not solve
                                                             --single: at M only; --points=2: a line in e
    ladder_series.py high DIR SOLUTION J D... --states=DIR2   at each D climb M = 17, 25, 33 (--Ms=) from DIR2's state of M 17
    ladder_series.py jrow OUT SOLUTION D... --from=DIR,DIR2  the table's row at each D: the state of the largest M in the DIRs, solved once more
                                                             at J + 40 (--dJ=), again until the growing part there reaches --grow=1e75;
                                                             --dJ=-20: once at J - 20, which must itself reach it, else as with +40
    ladder_series.py rows OUT... [--write=CSV]               the rows of every OUT/jrows.csv, the largest M of each solution and D
Columns: solution, D, Delta (at the last M and the larger J), form, M, J, a, error (the larger of the last step in M and J_step), J_step (the
change of Delta from the next smaller J, at the same M), constraint (the largest residual of conv_v.py's equations), seconds (of the last solve).
A state solved at a J too small for it satisfies its equations as well as any other, so the residual does not show it: a J step is required,
and the last solve must have a homogeneous part of at least 1e75. At D = 74 and M 17, a homogeneous part of 7e63 left Delta off by 5e-6,
5e71 by 4e-9 and 5e75 by less than 1e-12."""
import csv
import glob
import os
import re
import sys

import numpy as np

import ladder_n as L
from conv_v import ConvV

HEAD = ["solution", "D", "Delta", "form", "M", "J", "a", "error", "J_step", "constraint", "seconds"]
EXE = os.path.expanduser("~/Source/out-1326n9/bin/ladder_newton_e")


def one(start, dst, D, M, J):
    """solve at (M, J) from a state; returns Delta, residual, seconds, or None"""
    L.start(start, dst[:-4] + ".in", M, J); rc, line, sec = L.solve(dst[:-4] + ".in", dst, D, EXE); print(f"   D {D} M {M} J {J}: {line}  {sec:.0f} s, exit {rc}", flush=True)
    if rc: return None
    s, x, r = L.residual(dst); h = s.report(x); print(f"{os.path.basename(dst)}  Delta {h['Delta']:.12f}  A {h['A']:.9f}  residual {r:.1e}", flush=True)
    return h["Delta"], r, sec


def row(d, sol, D, M, new, old):
    with open(f"{d}/rows.csv", "a") as f: f.write(f"{sol},{D},{new[0]:.12f},series,{M},{abs(new[0] - old[0]):.1e},{new[1]:.1e},{new[2]:.0f}\n")


def states(dirs, sol, D):
    """the states of one solution at one D as {(M, J): path}"""
    out = {}
    for d in dirs:
        for p in glob.glob(f"{d}/s{sol}_D{D}_M*_J*.npz"):
            m = re.search(r"_M(\d+)_J(\d+)\.npz$", p)
            if m: out[int(m[1]), int(m[2])] = p
    return out


def delta(p):
    z = np.load(p); return ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])).report(z["x"])["Delta"]


def jrow(out, sol, D, dirs, dJ, need):
    S = states(dirs, sol, D)
    if not S: print(f"solution {sol} D {D}: no state"); return
    M = max(m for m, _ in S); J = min(j for m, j in S if m == M); below = [m for m, _ in S if m < M]
    if not below: print(f"solution {sol} D {D}: one M only"); return
    lower = max(below); p = S[M, J]; Dm = delta(p); Ml = abs(Dm - delta(S.get((lower, J), S[lower, min(j for m, j in S if m == lower)])))
    prev, start = Dm, p
    for k in (1, 2, 3):
        dst = f"{out}/s{sol}_D{D}_M{M}_J{J + k * dJ}.npz"; L.start(start, dst[:-4] + ".in", M, J + k * dJ); rc, line, sec = L.solve(dst[:-4] + ".in", dst, D, EXE); print(f"   D {D} M {M} J {J + k * dJ}: {line}  {sec:.0f} s, exit {rc}", flush=True)
        if rc: return
        t, x, res = L.residual(dst); new = t.report(x)["Delta"]
        if dJ < 0:                                                   # the check is the smaller J, and the row stays at J
            grow = float(re.search(r"grow ([0-9.e+]+)", line)[1])
            if grow < need: print(f"solution {sol} D {D}: refused: homogeneous part {grow:.1e} at J {J + dJ} below {need:.0e}", flush=True); jrow(out, sol, D, dirs, 40, need); return
            _, _, res = L.residual(p); step = Dm - new
            with open(f"{out}/jrows.csv", "a") as f: f.write(f"{sol},{D},{Dm:.12f},series,{M},{J},{t.a:.10g},{max(abs(step), Ml):.1e},{abs(step):.1e},{res:.1e},{sec:.0f}\n")
            print(f"solution {sol} D {D}: M step {Ml:.1e}, J step {step:+.1e}", flush=True); return
        step, grow = new - prev, float(re.search(r"grow ([0-9.e+]+)", line)[1])
        if grow >= need:
            with open(f"{out}/jrows.csv", "a") as f: f.write(f"{sol},{D},{new:.12f},series,{M},{J + k * dJ},{t.a:.10g},{max(abs(step), Ml):.1e},{abs(step):.1e},{res:.1e},{sec:.0f}\n")
            print(f"solution {sol} D {D}: M step {Ml:.1e}, J step {step:+.1e}", flush=True); return
        print(f"solution {sol} D {D}: refused at J {J + k * dJ}: homogeneous part {grow:.1e} below {need:.0e}", flush=True); prev, start = new, dst


def climb(d, sol, D, start, J, Ms):
    old = None
    for M in Ms:
        dst = f"{d}/s{sol}_D{D}_M{M}_J{J}.npz"; new = one(start, dst, D, M, J)
        if new is None: sys.exit(1)
        if old: print(f"solution {sol} D {D}: M {M} step {new[0] - old[0]:+.2e}", flush=True); row(d, sol, D, M, new, old)
        if old and abs(new[0] - old[0]) < 1e-9: return
        old, start = new, dst


PTS = 5                                                              # --points=K: states in the prediction


def predict(states, D, dst):
    """the polynomial in e through the last states, written as a state"""
    Z = [np.load(p) for p in states]; Z = [z for z in Z if (z["M"], z["J"], z["a"]) == (Z[-1]["M"], Z[-1]["J"], Z[-1]["a"])][-PTS:]; e = [float(z["e"]) for z in Z]; E = 0.0 if D == "inf" else 1 / (float(D) - 2)
    c = [np.prod([(E - e[j]) / (e[i] - e[j]) for j in range(len(e)) if j != i]) for i in range(len(e))]
    np.savez(dst, M=Z[-1]["M"], J=Z[-1]["J"], a=Z[-1]["a"], e=E, x=sum(ci * z["x"] for ci, z in zip(c, Z)))


def walk(d, sol, J, M, Ds, start, single=False):
    done = {M: list(start)}; lo = M - 8; done[lo] = []
    for D in Ds:
        out = {}
        for m in ((M,) if single else (lo, M)):
            src = done[M][-1]
            if len(done[m]) > 1: src = f"{d}/pred.npz"; predict(done[m], D, src)
            elif done[m]: src = done[m][-1]
            dst = f"{d}/s{sol}_D{D}_M{m}_J{J}.npz"; out[m] = one(src, dst, D, m, J)
            if out[m] is None: print(f"solution {sol}: stopped at D {D}, M {m}", flush=True); sys.exit(1)
            done[m].append(dst)
        if not single: row(d, sol, D, M, out[M], out[lo])


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    PTS = int(kw.get("points", PTS))
    if a[0] == "climb": os.makedirs(a[1], exist_ok=True); climb(a[1], int(a[2]), a[3], a[4], int(a[5]), [int(m) for m in a[6:]])
    elif a[0] == "walk": os.makedirs(a[1], exist_ok=True); walk(a[1], int(a[2]), int(a[3]), int(a[4]), a[5:], kw["from"].split(","), "single" in kw)
    elif a[0] == "high":
        os.makedirs(a[1], exist_ok=True)
        for D in a[4:]: climb(a[1], int(a[2]), D, f"{kw['states']}/s{a[2]}_D{D}_M17_J{a[3]}.npz", int(a[3]), [int(m) for m in kw.get("Ms", "17,25,33").split(",")])
    elif a[0] == "jrow":
        os.makedirs(a[1], exist_ok=True)
        for D in a[3:]: jrow(a[1], int(a[2]), D, kw["from"].split(","), int(kw.get("dJ", 40)), float(kw.get("grow", 1e75)))
    elif a[0] == "rows":
        best = {}
        for d in a[1:]:
            for r in csv.reader(open(f"{d}/jrows.csv") if os.path.exists(f"{d}/jrows.csv") else []):
                if (r[0], r[1]) not in best or int(r[4]) >= int(best[r[0], r[1]][4]): best[r[0], r[1]] = r
        low = dict(v.split(":") for v in kw.get("min", "").split(",") if v)           # --min=9:33,5:25: leave out rows below this M
        out = [best[k] for k in sorted(best, key=lambda k: (int(k[0]), float(k[1]))) if int(best[k][4]) >= int(low.get(k[0], 0))]
        for r in out: print(*r)
        if "write" in kw:
            with open(kw["write"], "w", newline="") as f: csv.writer(f, lineterminator="\n").writerows([HEAD] + out)
