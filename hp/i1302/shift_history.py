#!/usr/bin/env python3
"""#1302: the states of earlier walk points on another M', as predictor states for walk_s3.py --history_states.

    python3 i1302/shift_history.py SOLVED.npz RESAMPLED.npz STATE.npz OUT.npz [--check TRUE.npz] [--mutate=sign]

SOLVED is one point solved at the new M', RESAMPLED the same point's state at the old M' resampled to the new one
(i1153/resample_tilted.py), STATE another point's resampled state. OUT = STATE + (SOLVED - RESAMPLED), with STATE's meta: the
change that solving at the new M' makes varies slowly from point to point, so OUT is closer to the solution there than STATE is.
OUT is a predictor's input and not a solution. --check TRUE.npz (STATE's point solved at the new M') prints the largest error of
STATE and of OUT over each field block's largest value and exits 1 unless OUT's is the smaller; --mutate=sign subtracts the change
and must exit 1.
"""
import argparse
import os
import sys

import numpy as np

HP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HP)
from hpkernel.driver import load, save  # noqa: E402


def worst(z, ref, M):
    n = (len(ref) - 1) // M
    d = [np.abs(z[i * M:(i + 1) * M] - ref[i * M:(i + 1) * M]).max() / np.abs(ref[i * M:(i + 1) * M]).max() for i in range(n)]
    return max(d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("solved")
    ap.add_argument("resampled")
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--check", default=None)
    ap.add_argument("--mutate", default="", choices=["", "sign"])
    a = ap.parse_args()
    (s, sl, ms), (r, rl, mr), (z, zl, mz) = load(a.solved), load(a.resampled), load(a.state)
    for m, what in ((mr, a.resampled), (mz, a.state)):
        if m["M"] != ms["M"] or list(m["nodes"]) != list(ms["nodes"]):
            raise SystemExit(f"{what} is not on {a.solved}'s M and nodes")
    if mr["D"] != ms["D"]:
        raise SystemExit("SOLVED and RESAMPLED are not at the same D")
    sg = -1.0 if a.mutate else 1.0
    out = z + sg * ((s - r) + (sl - rl))
    save(a.out, out, np.zeros_like(out), mz)
    print(f"wrote {a.out}: D {mz['D']}, M {mz['M']}, largest change {np.abs(out - z).max():.3e}")
    if not a.check:
        return 0
    t, _, mt = load(a.check)
    if mt["D"] != mz["D"] or mt["M"] != mz["M"]:
        raise SystemExit("--check is not STATE's point at the new M'")
    e0, e1 = worst(z, t, ms["M"]), worst(out, t, ms["M"])
    print(f"largest block error: resampled {e0:.3e}, shifted {e1:.3e}: {'ok' if e1 < e0 else 'FAIL'}")
    return 0 if e1 < e0 else 1


if __name__ == "__main__":
    sys.exit(main())
