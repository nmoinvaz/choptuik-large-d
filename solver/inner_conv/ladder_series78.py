#!/usr/bin/env python3
"""ladder_series78.py: solutions 7 and 8 over D by ladder_newton_n, one chain of D per process (#1326).

    ladder_series78.py chain DIR SOLUTION J D... --from=A.npz [--Ms=41,49,57] [--slow=1800] [--exe=PATH]

At each D the start is the polynomial in e = 1/(D - 2) through the last states of the first M (up to 5), the --from state at the first D. It is solved at each M of --Ms in turn,
each from the one before, until Delta moves by less than 1e-9, or by less than 1e-7 after a solve of more than --slow seconds. The row is
the last M's: error is the last step in M, constraint the largest residual of conv_v.py's equations, seconds those of the last solve.
Rows go to DIR/rows.csv, which `ladder_series.py rows DIR... --write=CSV` collects. Stops at the first D that does not solve."""
import os
import sys

import numpy as np

import ladder_series as S


def chain(d, sol, J, Ds, start, Ms, slow):
    first = []
    for D in Ds:
        src = start[-1] if not first else first[-1]
        if len(first) > 1:
            src = f"{d}/pred_D{D}.npz"; S.predict(first, D, src)
        old, row = None, None
        for M in Ms:
            dst = f"{d}/s{sol}_D{D}_M{M}_J{J}.npz"; new = S.one(src, dst, D, M, J)
            if new is None:
                print(f"solution {sol}: stopped at D {D}, M {M}", flush=True); sys.exit(1)
            if M == Ms[0]: first.append(dst)
            if old:
                step = abs(new[0] - old[0]); print(f"solution {sol} D {D}: M {M} step {step:.2e}", flush=True); row = (M, new, old)
                if step < 1e-9 or (step < 1e-7 and new[2] > slow): break
            old, src = new, dst
        if row is None:
            print(f"solution {sol}: D {D} has one M only", flush=True); sys.exit(1)
        S.row(d, sol, D, row[0], row[1], row[2])


def jstep(d, sol, D, M, J, dJ):
    """Delta at (M, J) against (M, J + dJ), the second solved from the first; appended to DIR/jsteps.csv"""
    src = f"{d}/s{sol}_D{D}_M{M}_J{J}.npz"; dst = f"{d}/s{sol}_D{D}_M{M}_J{J + dJ}.npz"; new = S.one(src, dst, D, M, J + dJ)
    if new is None: print(f"solution {sol}: J step stopped at D {D}", flush=True); sys.exit(1)
    z = np.load(src); h = S.ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])).report(z["x"])["Delta"]
    with open(f"{d}/jsteps.csv", "a") as f: f.write(f"{sol},{D},{M},{J},{J + dJ},{h:.12f},{new[0]:.12f},{abs(new[0] - h):.1e},{new[2]:.0f}\n")
    print(f"solution {sol} D {D}: M {M} J {J} -> {J + dJ} step {abs(new[0] - h):.2e}", flush=True)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    if "exe" in kw: S.EXE = kw["exe"]
    if a[0] == "jstep": jstep(a[1], int(a[2]), a[3], int(a[4]), int(a[5]), int(a[6]))
    if a[0] == "chain":
        os.makedirs(a[1], exist_ok=True)
        chain(a[1], int(a[2]), int(a[3]), a[4:], kw["from"].split(","), [int(m) for m in kw.get("Ms", "41,49,57").split(",")], float(kw.get("slow", 1800)))
