#!/usr/bin/env python3
"""ladder_restep.py: one more Newton step at every node of hp/data/all_D_nodes.csv, and how far Delta moves (#1326).

    ladder_restep.py NODES.csv STATESDIR OUT [--sols=2,3,4] [--part=0/1]
STATESDIR holds ladder_nodes.py's folders.  OUT/restep.csv gets solution,D,kind,M,J,Delta,move,steps,seconds; exit 1 if a move passes --tol=1e-10."""
import csv
import glob
import os
import sys
from decimal import Decimal

import numpy as np

import ladder_low as W
import ladder_n as L


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    sols = kw.get("sols", "2,3,4").split(","); i, n = (int(v) for v in kw.get("part", "0/1").split("/")); os.makedirs(a[2], exist_ok=True); bad = 0
    for r in [r for r in csv.DictReader(open(a[0])) if r["solution"] in sols and r["kind"] == "node"][i::n]:
        sol, D, M, J, A = r["solution"], r["D"], int(r["M"]), int(r["J"]), float(r["a"])
        state = glob.glob(f"{a[1]}/s{sol}*/s{sol}_D{D}_M{M}_J{J}_a{A:g}.txt")[0]; old = W.load(state); Dold = 2 * np.pi / old["w"]
        dst = f"{a[2]}/s{sol}_D{D}_M{M}_J{J}.npz"; rc, line, sec = L.solve(state, dst, "inf" if D == "inf" else D, W.EXE)          # the stored digits, all of them
        if rc: print(f"solution {sol} D {D}: NO SOLVE: {line.splitlines()[-2:]}", flush=True); bad += 1; continue
        new = W.load(dst[:-4] + ".txt")
        move = float(Decimal(Dold) * (old["wd"] - new["wd"]) / old["wd"]); bad += not abs(move) <= float(kw.get("tol", 1e-10))
        with open(f"{a[2]}/restep.csv", "a") as f: f.write(f"{sol},{D},{r['kind']},{M},{J},{Dold:.12f},{move:+.2e},{int(line.split()[0])},{sec:.0f}\n")
        print(f"solution {sol} D {D}: Delta moves {move:+.2e}", flush=True)
    print(f"DONE, {bad} beyond the tolerance", flush=True); sys.exit(bad > 0)
