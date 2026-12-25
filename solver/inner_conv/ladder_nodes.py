#!/usr/bin/env python3
"""ladder_nodes.py: the nodes of the period's polynomial in x = 1/(D - 2) for solutions 7 and 8, by the fast ladder_newton_n (#1326).

    ladder_nodes.py walk DIR SOLUTION J M D... --from=INF.npz [--dJ=30] [--keep=0]
        D = inf (e = 0) state --from; each D is solved at M - 8 and M with the same J and a, from the polynomial in e through the last states
        (up to 5) of the same M, then at (M, J + dJ) from the M state with omega moved by 1e-4, which the solve must undo.
        Row of DIR/rows.csv: solution,D,Delta,form,M,J,a,error,J_step,constraint,seconds; error is the larger of the M step and the J step.
        --a=A: the series parameter of every state (re-expanded from --from); --a2=A2: one more solve at A2, its change is in the error
        --keep=0: the states are not added to the polynomial's (held-out points)
Stops at the first D that does not solve."""
import os
import sys

import numpy as np

import ladder_n as L
import ladder_series as S


def solve(src, dst, D, M, J, shift=0.0, a=None):
    inp = dst[:-4] + ".in"; L.start(src, inp, M, J, a=a)
    if shift:
        lines = open(inp).read().split("\n"); lines[1] = repr(float(lines[1]) + shift); open(inp, "w").write("\n".join(lines))
    rc, line, sec = L.solve(inp, dst, D, S.EXE, int(os.environ.get("LADDER_THREADS", 4))); print(f"   D {D} M {M} J {J}: {line}  {sec:.0f} s, exit {rc}", flush=True)
    if rc: return None
    s, x, r = L.residual(dst); h = s.report(x); return h["Delta"], r, sec, s.a


def walk(d, sol, J, M, Ds, start, dJ, keep, a, a2):
    lo = M - 8; done = {M: [start], lo: [start]}
    for D in Ds:
        out = {}
        for m in (lo, M):
            src = done[m][-1]
            same = [f for f in done[m] if f == done[m][-1] or tuple(int(S.np.load(f)[k]) for k in "MJ") == tuple(int(S.np.load(done[m][-1])[k]) for k in "MJ")]
            if len(same) > 1: src = f"{d}/pred_M{m}.npz"; S.predict(same, D, src)
            dst = f"{d}/s{sol}_D{D}_M{m}_J{J}.npz"; out[m] = solve(src, dst, D, m, J, 0.0, a)
            if out[m] is None: print(f"solution {sol}: stopped at D {D}, M {m}", flush=True); sys.exit(1)
            if keep: done[m].append(dst)
        dst = f"{d}/s{sol}_D{D}_M{M}_J{J + dJ}.npz"; jn = solve(f"{d}/s{sol}_D{D}_M{M}_J{J}.npz", dst, D, M, J + dJ, 1e-4, a)
        if jn is None: print(f"solution {sol}: J step stopped at D {D}", flush=True); sys.exit(1)
        ms, js = abs(out[M][0] - out[lo][0]), abs(jn[0] - out[M][0]); asp = 0.0
        if a2:
            an = solve(f"{d}/s{sol}_D{D}_M{M}_J{J}.npz", f"{d}/s{sol}_D{D}_M{M}_J{J}_a{a2}.npz", D, M, J, 1e-4, a2)
            if an is None: print(f"solution {sol}: a step stopped at D {D}", flush=True); sys.exit(1)
            asp = abs(an[0] - out[M][0])
        with open(f"{d}/rows.csv", "a") as f: f.write(f"{sol},{D},{out[M][0]:.12f},series,{M},{J},{out[M][3]:.10g},{max(ms, js, asp):.1e},{js:.1e},{out[M][1]:.1e},{out[M][2]:.0f}\n")
        print(f"solution {sol} D {D}: Delta {out[M][0]:.12f}  M step {ms:.1e}  J step {js:.1e}  a step {asp:.1e}", flush=True)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    S.EXE = kw.get("exe", S.EXE)
    if a[0] == "walk":
        os.makedirs(a[1], exist_ok=True); walk(a[1], int(a[2]), int(a[3]), int(a[4]), a[5:], kw["from"], int(kw.get("dJ", 30)), kw.get("keep", "1") != "0", float(kw["a"]) if "a" in kw else None, float(kw["a2"]) if "a2" in kw else None)
