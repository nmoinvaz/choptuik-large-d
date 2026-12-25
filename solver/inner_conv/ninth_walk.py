#!/usr/bin/env python3
"""ninth_walk.py [PREV.npz,...,]STATE.npz DIR D,D,...|inf [--size=M:J] [--mutate=dropR]: a solution with two weak directions carried in D, each point solved by weak2.py's reduction, since
conv_walk.py's Newton stalls there (#1326).

Each point starts from the polynomial in e = 1/(D - 2) through up to five solved states before it. It is taken only when |R| < 1e-12 and Delta is within 0.02 of the
predictor's; else the point halfway in e is solved first. With --size the states given are lifted to M harmonics and J powers, and the walk is made at that size; the first goal may be the D of the last state.
Each state goes to DIR/D<D>.npz and one line to DIR/walk.csv, with weak2.py's jstep.
--mutate=dropR: the Newton step on the two weak directions is skipped, so no point after the first may be taken: exit 1."""
import csv
import os
import sys
import time

import numpy as np

import weak2
from conv_fast import ConvF
from weak2 import jstep, solve


def load(path):
    z = np.load(path); return ConvF(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])), z["x"]


def main():
    weak2.ConvV = ConvF
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; drop = "--mutate=dropR" in sys.argv; prior = [load(p) for p in a[0].split(",")]; s0, x0 = prior[-1]; size = [v[7:] for v in sys.argv[1:] if v.startswith("--size=")]; M, J, A = *((int(v) for v in size[0].split(":")) if size else (s0.M, s0.J)), s0.a
    prior = [(s, ConvF(M, J, A, s.e).lift(s, x)) for s, x in prior]; out = a[1]; os.makedirs(out, exist_ok=True)
    goals = [0.0 if v == "inf" else 1 / (float(v) - 2) for v in a[2].split(",")]
    new = not os.path.exists(f"{out}/walk.csv"); f = open(f"{out}/walk.csv", "a", newline=""); wr = csv.writer(f)
    if new: wr.writerow(["D", "e", "M", "J", "a", "R", "Delta", "A", "omega", "h3_over_A", "h5_over_h3", "jstep", "predictor_miss_Delta", "seconds"])
    hist = [(s.e, x) for s, x in prior]; cuts = 0
    while goals:
        t0 = time.time(); e = hist[-1][0]; en = goals[0]; s = ConvF(M, J, A, en)
        near = [h for h in hist if abs(h[0] - en) > 1e-12][-5:] if len(hist) > 1 else hist; xp = sum(np.prod([(en - eb) / (ea - eb) for eb, _ in near if eb != ea]) * xa for ea, xa in near)
        same = [h for h in hist if abs(h[0] - en) <= 1e-12]; xp = same[-1][1] if same else xp
        x, g = solve(s, xp, outer=not drop, say=lambda t, x=None: print("   ", t, flush=True))
        R = np.linalg.norm(s.res(x)); Delta = 2 * np.pi / x[s.n]; miss = Delta - 2 * np.pi / xp[s.n]; D = "inf" if en == 0 else f"{2 + 1 / en:.10g}"
        if not (R < 1e-12 and abs(miss) < 0.02):
            cuts += 1; print(f"D {D}: |R| {R:.1e}, Delta missed by {miss:+.1e}: not taken", flush=True)
            if cuts > 3: print("stopped after 4 refused points"); return 1
            goals.insert(0, (e + en) / 2); continue
        Y = s.unpack(x)[0][0, s.o[s.p]]; j = jstep(s, x)
        row = [D, f"{en:.10e}", M, J, A, f"{R:.1e}", f"{Delta:.10f}", f"{abs(Y[0]):.7f}", f"{x[s.n]:.9f}", f"{abs(Y[1] / Y[0]):.5f}", f"{abs(Y[2] / Y[1]):.5f}", f"{j:+.1e}", f"{miss:+.1e}", f"{time.time() - t0:.0f}"]
        wr.writerow(row); f.flush(); np.savez(f"{out}/D{D}.npz", M=M, J=J, a=A, e=en, x=x); print("ROW", ",".join(map(str, row)), flush=True); hist = [h for h in hist if abs(h[0] - en) > 1e-12] + [(en, x)]; goals.pop(0)
    return 0


if __name__ == "__main__": sys.exit(main())
