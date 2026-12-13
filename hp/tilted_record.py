#!/usr/bin/env python3
"""A result record, as export_tilted_lowD.py reads one, for a tilted state that hp/i1274/rii.py re-solved on a fresh
plan (--newton K --save STATE): D, M, Delta as a 50-digit string (the exact sum of the state's two parts), |F| after
the last Newton step on that plan, converged when it is at most export_tilted_lowD.FLOOR_F, and "replaces", the records
of the solves on the old plan (the one it started from and any other start there), whose row it then takes.

    python3 tilted_record.py STATE.npz OUT.json --replaces=FOLDER/STEM.json [--replaces=FOLDER/STEM.json ...]

OUT.json must be named <tag>_D<D>_M<M>.json in a folder of data/raw_sources.csv read by export_tilted_lowD.
"""
import argparse
import hashlib
import json
import os
import sys
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from export_tilted_lowD import FLOOR_F  # noqa: E402

getcontext().prec = 60


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("state")
    ap.add_argument("out")
    ap.add_argument("--replaces", required=True, action="append", help="a record it replaces; repeat for each")
    a = ap.parse_args()
    d = np.load(a.state)
    meta = json.loads(str(d["meta"]))
    rii = meta.get("rii")
    if not rii or not rii.get("F_newton"):
        sys.exit(f"{a.state}: no rii.py Newton steps in its meta")
    hi, lo = float(d["zh"][-1]), float(d["zl"][-1])
    F = float(rii["F_newton"][-1])
    rec = dict(D=meta["D"], M=meta["M"], Delta_str=format(Decimal(hi) + Decimal(lo), ".50g"), F=F,
               converged=F <= FLOOR_F, mutate="none", replaces=a.replaces, plan=rii.get("plan"), hmax=rii.get("hmax"),
               match_node=rii.get("match_node"), F_newton=rii["F_newton"], dDelta=rii.get("dDelta"),
               source_state=rii.get("source"), state=os.path.basename(a.state),
               state_sha256=hashlib.sha256(open(a.state, "rb").read()).hexdigest())
    with open(a.out, "w") as fh:
        json.dump(rec, fh, indent=1)
    print(f"{a.out}: D {rec['D']} M {rec['M']} Delta {rec['Delta_str'][:24]} |F| {F:.3e} converged {rec['converged']} "
          f"replaces {', '.join(a.replaces)}")


if __name__ == "__main__":
    main()
