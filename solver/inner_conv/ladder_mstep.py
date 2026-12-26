#!/usr/bin/env python3
"""ladder_mstep.py: nodes of ladder_nodes.py solved again at more harmonics, same J and a, from their own states (#1326).

    ladder_mstep.py SOL M NODESDIR OUT D... [--part=0/1]
Each D takes the solved node nearest to it in NODESDIR/sSOL*.  OUT/nodes.csv gets the node's row at the new M, with M_step the change of Delta from the old
M and J_step the old row's; OUT/msteps.csv gets solution,D,M_from,M_to,J,Delta_from,Delta_to,step,seconds."""
import csv
import glob
import os
import sys
from decimal import Decimal

import numpy as np

import ladder_low as W


def run(sol, M, nodes, out, Ds, part):
    have = {}
    for d in glob.glob(f"{nodes}/s{sol}*"):
        if os.path.abspath(d) == os.path.abspath(out) or not os.path.exists(f"{d}/nodes.csv"): continue
        for r in csv.reader(open(f"{d}/nodes.csv")):
            if int(r[4]) < M and (r[1] not in have or int(r[4]) > int(have[r[1]][0][4])): have[r[1]] = (r, d)
    picks = [min(have, key=lambda q: abs(W.x_of(q) - W.x_of(D))) for D in Ds]
    for D in picks[part[0]::part[1]]:
        r, d = have[D]; state = f"{d}/s{sol}_D{D}_M{r[4]}_J{r[5]}_a{r[6]}.txt"; old = W.load(state); Dold = 2 * np.pi / old["w"]
        new = W.solve(out, sol, W.x_of(D), W.shape(old, M, int(r[5]), float(r[6])))
        if new is None: print(f"solution {sol} D {D}: no solve at M {M}", flush=True); continue
        Dnew = 2 * np.pi / new["w"]; step = float(Decimal(Dnew) * (old["wd"] - new["wd"]) / old["wd"])
        with open(f"{out}/nodes.csv", "a") as f: f.write(f"{sol},{D},{r[2]},{Dnew:.12f},{M},{r[5]},{r[6]},{abs(step):.1e},{r[8]},{r[9]}\n")
        with open(f"{out}/msteps.csv", "a") as f: f.write(f"{sol},{D},{r[4]},{M},{r[5]},{Dold:.12f},{Dnew:.12f},{step:+.2e},{r[9]}\n")
        print(f"solution {sol} D {D}: M {r[4]} to {M} step {step:+.2e}", flush=True)


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict((v[2:].split("=", 1) + [""])[:2] for v in sys.argv[1:] if v.startswith("--"))
    os.makedirs(a[3], exist_ok=True); run(a[0], int(a[1]), a[2], a[3], a[4:], [int(v) for v in kw.get("part", "0/1").split("/")])
