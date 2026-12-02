#!/usr/bin/env python3
"""Collect every double-double point below D = 8.25 (the low-D runs, cloud and local) into hp/data/delta_dd_lowD.csv, one
row per (D, M). The best value at each D (the largest clean M) also goes into delta_dd.csv with the continuation runs'
points (hp/export_dd.py, run name lowD-M<M>, or lowD-M<M>-unresolved).

Input: data/lowD_dd.jsonl, data/lowD_dd_local*.jsonl, data/lowD_highM/*points*.jsonl if present (records of
hp/lowD_dd.py and the larger-M runs), the *points*.jsonl of the task folders RAW_TASKS in the raw-data repository
(the continuation below D = 3.05, which writes its records there; AGENTS.md), the relayout.py states m64_D*.npz of the
folders RELAYOUT_TASKS (an M 48 state re-solved at M 64: Delta from the last entries of zh and zl, D, M and |F| from its
meta), and data/lowD_gamma*.jsonl for gamma.
One row per (D, M); where several runs have the same (D, M), the one with the smaller |F| is kept. Columns:
  D, M, Delta_hi, Delta_lo   Delta as hi + lo (double-double), at tau resolution M
  F                          the final residual |F|
  tail_c, tail_h             the centre and horizon series tails at that solution
  change_from_lower_M        Delta(M) - Delta(next lower M at the same D), empty if none
  best                       1 for the largest M at that D (the value to use)
  resolved                   1 if the best value's change from the next lower M is at most 1e-8, or if it has M = 80
                             alone at D >= 3.7 (where M 80 -> 96 is 1.2e-9); otherwise 0 (converged, not yet resolved)
  gamma                      gamma at that (D, M) if computed (exact growth-mode matrix, hp/lowD_gamma.py)
  status                     "clean", or "polluted: ..." for converged solutions with content along the near-null
                             directions (POLLUTED below); those are listed but never used as a value
  source                     the file the record came from (a raw-data task folder's files as <folder>/<file>)

A best row with no lower M at its D has no change_from_lower_M. Its error estimate for delta_dd.csv (neighbour_err,
#764) is the same M's departure from the best value, |Delta(M) - Delta(largest M)|, at the nearest D below and above
where that M and a larger one were both solved cleanly, the larger of the two (err_kind "dM neighbours"). Where only one
side has such a D, that side's term is the estimate (err_kind "dM neighbours one-sided"). Either is an estimate, not a
bound.
The term falls with D in every bracket (M 48: 2.6e-7 at D 4, 8.7e-12 at 5, 3.0e-14 at 6, 9.5e-21 at 8; M 80: 1.3e-9 at
3.7, 1.3e-11 at 4; notes/LOW_D.md 10), so the larger term is the one below. Since #766's and #775's M 64 relayouts, every
D from 4.25 to 8.2 has M 64, and its err is the measured change from M 48 (#775 found the one-sided term short of it
at 8.059375, 8.1375 and 8.2 by 1.7 to 2.3 times).

    cd hp && python3 export_lowD.py [--raw ROOT]

ROOT is a clone of https://github.com/nmoinvaz/choptuik-large-d-raw, by default beside this checkout
(git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../choptuik-large-d-raw); the script stops when a
folder of RAW_TASKS is missing there, so that no row is dropped silently.
"""
import csv
import glob
import json
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
RESOLVED = 1e-8
# task folders of the raw-data repository whose *points*.jsonl are read, with the commit the CSV was last built from:
# T82-win, the continuation below D = 3.05 at steps of 0.0025 (lowD_highM.py from T45's states, the Windows machine),
# 83e99d6 (2026-10-31, D 3.045 at M 320/384); I343-win2, the leg from D 3.04375 in steps of at most 0.00035 (#343),
# 4ffbf3c9 (2026-11-17, D 3.04355 and 3.04335 at M 320/384; it stopped above the sonic closing, notes/LOW_D.md 17);
# I945-win2/leg, the restart of that leg's stall at D 3.04315 (#945), e32ba4a4 (2026-11-19, D 3.04315 at M 320/384)
RAW_ROOT = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
RAW_TASKS = ("T82-win", "T100-win2", "T105-win2", "I343-win2", "I945-win2/leg")
# single record files of other task folders: I1149-macm3, the point D 6.875 at M 48/64/80 on main's hp (#1149, raw
# 4728eb09)
RAW_FILES = (("I1149-macm3", "d6875.jsonl"),)
# relayout.py's M 64 states from T79-win's M 48 states (#766 at D 7.0 and 8.2, raw 7b58975a; #775 at the other 16 D of
# 4.25 to 8.1375, raw ceefdbe8)
RELAYOUT_TASKS = ("I766-win", "I775-win")
# converged solutions that picked up content along the near-null directions (centre-series tail 1e-9 to 1e-10 where
# clean neighbours have 1e-50; an M 96 solve from them does not converge); the local machine's report in comms.txt,
# 2026-10-23 05:51 PDT. Keyed by (D, M, source file): another run's solve at the same D and M can be clean (the cloud
# pilot's D 3.4, M 128, 15 nodes: centre tail 4e-76). Kept as rows with status "polluted", never used as a value.
POLLUTED = {(3.4, 128, "data/lowD_dd_local_t41.jsonl"): "centre tail 1.2e-9",
            (3.3875, 128, "data/lowD_dd_local_t41.jsonl"): "centre tail 2.8e-10; stepped from the polluted 3.40"}


def records(pattern, base=None):
    """the records of the files matching pattern under base (default data/), with _src their path relative to base's
    parent (data/... or <task folder>/...)"""
    base = base or os.path.join(HERE, "data")
    for f in sorted(glob.glob(os.path.join(base, pattern))):
        for line in open(f):
            if line.strip():
                r = json.loads(line)
                r["_src"] = os.path.relpath(f, os.path.dirname(base))
                yield r


def raw_records(raw_root=RAW_ROOT):
    """the *points*.jsonl records of every RAW_TASKS folder; a missing folder stops the export"""
    out = []
    for task in RAW_TASKS:
        folder = os.path.join(raw_root, task)
        if not os.path.isdir(folder):
            sys.exit(f"export_lowD: {folder} is missing; clone https://github.com/nmoinvaz/choptuik-large-d-raw "
                     f"beside the checkout or pass --raw ROOT")
        for r in records("*points*.jsonl", folder):
            r["_src"] = f"{task}/{os.path.basename(r['_src'])}"      # the task folder's path, also for a subfolder
            out.append(r)
    for task, name in RAW_FILES:
        folder = os.path.join(raw_root, task)
        if not os.path.isfile(os.path.join(folder, name)):
            sys.exit(f"export_lowD: {task}/{name} is missing under {raw_root}")
        for r in records(name, folder):
            r["_src"] = f"{task}/{name}"
            out.append(r)
    return out


def relayout_records(raw_root=RAW_ROOT):
    """records of the relayout states m64_D*.npz of every RELAYOUT_TASKS folder; a missing folder stops the export"""
    import numpy as np
    out = []
    for task in RELAYOUT_TASKS:
        folder = os.path.join(raw_root, task)
        if not os.path.isdir(folder):
            sys.exit(f"export_lowD: {folder} is missing; clone https://github.com/nmoinvaz/choptuik-large-d-raw "
                     f"beside the checkout or pass --raw ROOT")
        for f in sorted(glob.glob(os.path.join(folder, "m64_D*.npz"))):
            d = np.load(f, allow_pickle=False)
            m = json.loads(str(d["meta"]))
            out.append(dict(D=m["D"], M=m["M"], Delta=[float(d["zh"][-1]), float(d["zl"][-1])], F=m["F"], converged=True,
                            _src=f"{task}/{os.path.basename(f)}"))
    return out


FLOOR_F = 1e-20          # lowD_dd.py --accept, the floor rule's acceptance level (#945)
FLOOR_DDELTA = 1e-15     # Delta's own Newton correction allowed for a record accepted at the floor


def floor_ok(r):
    """a record that lowD_dd.py's floor rule accepted above |F| 1e-25 (#945) counts when |F| is at most FLOOR_F and
    Delta's own Newton correction dDelta_est is at most FLOOR_DDELTA, so that its Delta error is far below the M changes
    the table quotes (D 3.04315: -1.0e-17 at M 320 and -2.9e-22 at M 384, against a change of -1.0e-10)"""
    e = r.get("dDelta_est")
    return r.get("F") is not None and r["F"] <= FLOOR_F and e is not None and abs(e) <= FLOOR_DDELTA


def build(raw_root=RAW_ROOT):
    """the rows of delta_dd_lowD.csv (dicts), sorted by D and M"""
    best, polluted = {}, {}
    for r in list(records("lowD_dd*.jsonl")) + list(records("lowD_highM/*points*.jsonl")) + raw_records(raw_root) \
            + relayout_records(raw_root):
        if r.get("converged") is False or r.get("Delta") is None or r.get("D", 99) >= 8.25:
            continue
        if r.get("F") is not None and r["F"] > 1e-25 and not floor_ok(r):
            continue
        key = (round(r["D"], 6), int(r["M"]))
        d = r["Delta"]
        hi, lo = (d[0], d[1]) if isinstance(d, (list, tuple)) else (d, r.get("Delta_lo", 0.0))
        sens = r.get("sens_max", max(r["sens"]) if r.get("sens") else None)
        row = dict(D=key[0], M=key[1], Delta_hi=hi, Delta_lo=lo, F=r.get("F"), tail_c=r.get("tail_c"),
                   tail_h=r.get("tail_h"), sens_max=sens, dDelta_est=r.get("dDelta_est"), source=r["_src"],
                   seconds=r.get("seconds"))
        # a clean solve is used over a polluted one at the same (D, M) whatever their |F|; among equals, the smaller |F|
        pol = POLLUTED.get(key + (r["_src"].replace(os.sep, "/"),))
        row["status"] = "polluted: " + pol if pol else "clean"
        store = polluted if pol else best
        if key not in store or (row["F"] or 1) < (store[key]["F"] or 1):
            store[key] = row
    gam = {(round(r["D"], 6), int(r["M"])): r["gamma"] for r in records("lowD_gamma*.jsonl") if r.get("gamma") is not None}
    rows = []
    for D in sorted({k[0] for k in best} | {k[0] for k in polluted}):
        Ms = sorted(m for d, m in best if d == D)
        for key in sorted(k for k in polluted if k[0] == D):
            rows.append(dict(polluted[key], change_from_lower_M=None, best=0, resolved=0, gamma=gam.get(key)))
        for i, M in enumerate(Ms):
            row = dict(best[(D, M)])
            ch = None
            if i > 0:
                # in double-double: the hi parts first (often equal at the largest M), then the lo parts
                lower = best[(D, Ms[i - 1])]
                ch = (row["Delta_hi"] - lower["Delta_hi"]) + (row["Delta_lo"] - lower["Delta_lo"])
            row["change_from_lower_M"] = ch
            row["best"] = int(M == Ms[-1])
            row["resolved"] = int(M == Ms[-1] and ((ch is not None and abs(ch) <= RESOLVED)
                                                   or (ch is None and M == 80 and D >= 3.7)))
            row["gamma"] = gam.get((D, M))
            rows.append(row)
    rows.sort(key=lambda r: (r["D"], r["M"]))
    return rows


def neighbour_err(rows):
    """{D: (|term|, err_kind)} for each D whose clean rows have one M (see the docstring), from the rows of build()
    or of delta_dd_lowD.csv (strings); the term is in double-double as change_from_lower_M, the hi parts first"""
    by = defaultdict(dict)
    for r in rows:
        if r["status"] == "clean":
            by[float(r["D"])][int(r["M"])] = (float(r["Delta_hi"]), float(r["Delta_lo"] or 0))

    def dev(D, M):
        (h, lo), (bh, blo) = by[D][M], by[D][max(by[D])]
        return abs((h - bh) + (lo - blo))
    out = {}
    for D in sorted(by):
        if len(by[D]) != 1:
            continue
        M = next(iter(by[D]))
        both = [d for d in sorted(by) if M in by[d] and max(by[d]) > M]
        terms = [dev(d, M) for d in [d for d in both if d < D][-1:] + [d for d in both if d > D][:1]]
        if terms:
            out[D] = (max(terms), "dM neighbours" + (" one-sided" if len(terms) == 1 else ""))
    return out


def main():
    args = sys.argv[1:]
    raw_root = args[args.index("--raw") + 1] if "--raw" in args else RAW_ROOT
    rows = build(raw_root)
    out = os.path.join(HERE, "data", "delta_dd_lowD.csv")
    cols = ["D", "M", "Delta_hi", "Delta_lo", "F", "tail_c", "tail_h", "change_from_lower_M", "best", "resolved", "gamma",
            "status", "source", "seconds"]
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow(["" if r[c] is None else (repr(r[c]) if isinstance(r[c], float) else r[c]) for c in cols])
    nb = sum(r["best"] for r in rows)
    print(f"wrote {out}: {len(rows)} rows, {nb} values of D from {rows[0]['D']} to {rows[-1]['D']}, "
          f"{sum(r['resolved'] for r in rows)} resolved")


if __name__ == "__main__":
    main()
