#!/usr/bin/env python3
"""Collect every double-double point below D = 8.25 (the low-D runs, cloud and local) into hp/data/delta_dd_lowD.csv, one
row per (D, M). The best value at each D (the largest clean M) also goes into delta_dd.csv with the continuation runs'
points (hp/export_dd.py, run name lowD-M<M>, or lowD-M<M>-unresolved).

Input: data/lowD_dd.jsonl, data/lowD_dd_local*.jsonl, data/lowD_highM/*points*.jsonl if present (records of
hp/lowD_dd.py and the larger-M runs), the *points*.jsonl of the task folders RAW_TASKS in the raw-data repository
(the continuation below D = 3.05, which writes its records there; AGENTS.md) and the record files RAW_FILES, the lifts of
the folders LIFT_TASKS (#1231:
out/lift_D*_points.jsonl, pass 2 only, lift_records), the tilted-chart solves of the folders TILT_TASKS (out/pilot_D*_M*.json
with their series tails, tilted_records), the relayout.py states m64_D*.npz of the
folders RELAYOUT_TASKS (an M 48 state re-solved at M 64: Delta from the last entries of zh and zl, D, M and |F| from its
meta), and data/lowD_gamma*.jsonl for gamma.
One row per (D, M); where several runs have the same (D, M), the one with the smaller |F| is kept, unless a series tail
of it is above TAIL_MAX: that record is a polluted row, whatever its |F| (#1178 E2). Columns:
  D, M, Delta_hi, Delta_lo   Delta as hi + lo (double-double), at tau resolution M
  F                          the final residual |F|
  tail_c, tail_h             the centre and horizon series tails at that solution
  change_from_lower_M        Delta(M) - Delta(next lower M at the same D), empty if none
  best                       1 for the largest M at that D (the value to use)
  resolved                   1 if the best value's change from the next lower M is at most 1e-8, or if it has M = 80
                             alone at D >= 3.7 (where M 80 -> 96 is 1.2e-9); otherwise 0 (converged, not yet resolved)
  gamma                      gamma at that (D, M) if computed (exact growth-mode matrix, hp/lowD_gamma.py)
  status                     "clean", or "polluted: ..." for converged solutions with content along the near-null
                             directions (POLLUTED below), or "provisional: ..." for a lift whose pass 2 did not
                             converge (LIFT_TASKS below); those are listed but never used as a value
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

The tau-mapped grid (#1033's arctan map) has its own table, data/gamma_tau_lowD.csv, because its rows are not (D, M)
rows of the uniform grid: at D 3.044375 the uniform rows are M 320 and 384, while gamma there is the root of the matched
mode determinant (#1083) on the mapped states of #1072, at M' 96, 128 and 160 (map L 0.4, s0 1.9635; RAW_TAU,
RAW_TAU_DELTA). Columns:
  D, Mp, map_s0, map_L       D, the mapped grid's M' and its map
  Delta_hi, Delta_lo         Delta of the mapped state at that M', as hi + lo
  F                          |F| of that state (the root run's F_out)
  lam, gamma                 the determinant's root, and gamma = 1/lam
  gamma_change_from_lower_Mp, Delta_change_from_lower_Mp
                             the value minus that at the next lower M', empty at the lowest; the change in gamma is the
                             ladder's estimate of the error in gamma, not a bound
  best, resolved             1 for the largest M'; 1 if that row's change in gamma is at most GAMMA_RESOLVED
  source, Delta_source       the raw records of the root and of Delta
#1072's gamma at M' 96 and 128 (raw I1072-dh370) is the root of the unmatched determinant, whose sign #1078 found
unresolved at this D, and is not read (hp/export_lowD_tau_check.py prints it beside the matched roots). A root record is
read only when tau_reject accepts it; otherwise the export stops.

    cd hp && python3 export_lowD.py [--raw ROOT]
    cd hp && python3 export_lowD.py [--raw ROOT] --verify [--mutate=tau_gamma|signchanges]
    cd hp && python3 export_lowD.py --verify_tilted [--mutate=tilt]

--verify rebuilds the tau table from the raw records and compares it cell by cell with the file (exit 1 on a
difference); --mutate=tau_gamma shifts the best row's gamma by 1e-9 before the comparison and --mutate=signchanges
gives the first root record a second sign change before tau_reject reads it: each is a control and must exit 1.

ROOT is a clone of https://github.com/nmoinvaz/choptuik-large-d-raw, by default beside this checkout
(git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../choptuik-large-d-raw); the script stops when a
folder of RAW_TASKS is missing there, so that no row is dropped silently. RAW_TASKS, RAW_FILES, RELAYOUT_TASKS and
LIFT_TASKS are the rows of data/raw_sources.csv for this script (roles raw_tasks, raw_files, relayout and lifts, in the
file's order), where each folder's issue and raw commit are noted; a new folder goes in with raw_sources.py add.
"""
import csv
import glob
import json
import os
import sys
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction

from raw_sources import paths as raw_paths

HERE = os.path.dirname(os.path.abspath(__file__))
RESOLVED = 1e-8
# a series tail above this (tail_c or tail_h): the node set is too short for M, the solve's |F| does not see the series' truncation, and
# the Delta is off by about the tail (notes/LOW_D.md 3: "the node set has to follow M"; D 3.7, M 64 on the 0.01..0.7 nodes: tails 5e-7 and
# 4e-6, 4.1e-8 off). Clean tails are 1e-17 or less. Such a record is kept as a row with status "polluted", never used as a value
TAIL_MAX = 1e-12
RAW_ROOT = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
# the raw-data folders read, from data/raw_sources.csv: the task folders whose *points*.jsonl are read, single record
# files of other folders (as folder, file name), relayout.py's M 64 states, and the lifts of #1231 (highm_check.py lift:
# a stored state re-solved at a larger M in two passes, out/lift_D<D>_points.jsonl read by lift_records)
RAW_TASKS = tuple(raw_paths("export_lowD", "raw_tasks"))
RAW_FILES = tuple((p.rpartition("/")[0], p.rpartition("/")[2]) for p in raw_paths("export_lowD", "raw_files"))
RELAYOUT_TASKS = tuple(raw_paths("export_lowD", "relayout"))
LIFT_TASKS = tuple(raw_paths("export_lowD", "lifts"))
TILT_TASKS = tuple(raw_paths("export_lowD", "tilted"))
# converged solutions that picked up content along the near-null directions (centre-series tail 1e-9 to 1e-10 where
# clean neighbours have 1e-50; an M 96 solve from them does not converge); the local machine's report in comms.txt,
# 2026-10-23 05:51 PDT. Keyed by (D, M, source file): another run's solve at the same D and M can be clean (the cloud
# pilot's D 3.4, M 128, 15 nodes: centre tail 4e-76). Kept as rows with status "polluted", never used as a value.
POLLUTED = {(3.4, 128, "data/lowD_dd_local_t41.jsonl"): "centre tail 1.2e-9",
            (3.3875, 128, "data/lowD_dd_local_t41.jsonl"): "centre tail 2.8e-10; stepped from the polluted 3.40"}
# gamma on the tau-mapped grid at D 3.044375, one root record per M': M' 96 (hmax 0.05) and 128 from #1078's win2 runs
# (I1078-win2, f011583b, 2026-11-24), M' 160 from dh370's (I1078-dh370/m160_root, e66a4244, 2026-11-25); the CSV was
# built from raw e095a329. The roots come from hp/mode_matched.py (as at 7c6177e1) and
# hp/mode_matched_bracket.py (as at 2d476f48)
RAW_TAU = (("I1078-win2", "4_root_m96_6.25_6.50.jsonl"), ("I1078-win2", "root_m128.jsonl"),
           ("I1078-dh370", "m160_root/root_M160.jsonl"))
# Delta of the M' 96 and 128 states, from the converged solves of #1072's step 3 (matched by state name); the M' 160
# state is #1033's, whose own Delta is read from the npz beside its root record
RAW_TAU_DELTA = ("I1072-dh370", "solve_step3.jsonl")
TAU_CSV = "gamma_tau_lowD.csv"
TAU_COLS = ["D", "Mp", "map_s0", "map_L", "Delta_hi", "Delta_lo", "F", "lam", "gamma", "gamma_change_from_lower_Mp",
            "Delta_change_from_lower_Mp", "best", "resolved", "source", "Delta_source"]
TAU_F = 1e-27            # #1072's bar on |F| of a mapped state
TAU_PIVOT = 1e-20        # #1078's bar on the smallest pivot ratio over a root's determinants (root_check.sh)
GAMMA_RESOLVED = 1e-8    # #1078's bar on the change in gamma from the next lower M'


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


def lift_folders(raw_root=RAW_ROOT):
    """the LIFT_TASKS folders (a task folder or one of its subfolders); a folder without out/ stops the export"""
    for task in LIFT_TASKS:
        if not os.path.isdir(os.path.join(raw_root, task, "out")):
            sys.exit(f"export_lowD: {os.path.join(raw_root, task, 'out')} is missing; clone "
                     f"https://github.com/nmoinvaz/choptuik-large-d-raw beside the checkout or pass --raw ROOT")
    return LIFT_TASKS


def lift_records(raw_root=RAW_ROOT, rule=True):
    """the records of the lifts of every LIFT_TASKS folder (out/lift_D*_points.jsonl, pass 1 then pass 2 for each M). The value of
    a lift is its pass 2, whose Delta and |F| are the ones of the state the next M starts from. A (D, M) whose pass 2 did not
    converge has only its pass 1, which comes with _provisional (a listed row, never a value): pass 1 solves to a looser tolerance
    on the resampled start's own node plan. The seconds of a value are those of both passes. rule=False hands the records over as
    they are (the control of verify_lifts). A missing folder stops the export"""
    out = []
    for task in lift_folders(raw_root):
        folder = os.path.join(raw_root, task, "out")
        for f in sorted(glob.glob(os.path.join(folder, "lift_D*_points.jsonl"))):
            by = defaultdict(list)
            for line in open(f):
                if line.strip():
                    r = json.loads(line)
                    r["_src"] = f"{task}/out/{os.path.basename(f)}"
                    by[(round(r["D"], 6), int(r["M"]))].append(r)
            for rs in by.values():
                p2 = [r for r in rs if r["source"].startswith("pass 2")]
                p1 = [r for r in rs if not r["source"].startswith("pass 2")]
                if not rule:
                    out += rs
                elif any(r["converged"] for r in p2):
                    for r in p2:
                        r["seconds"] = sum(q["seconds"] for q in p1[-1:]) + r["seconds"]
                    out += p2
                else:
                    out += p2        # not converged: build() leaves it out
                    out += [dict(r, _provisional="pass 1 only, pass 2 did not converge") for r in p1]
    return out


def tilted_records(raw_root=RAW_ROOT):
    """the converged solves of hp/i1153/pilot.py on the tilted chart in every TILT_TASKS folder (out/pilot_D*_M*.json), each
    with its series tails from out/tails_D<D>_M<M>.json (lowD_dd.tails on the state's own chart): values at an M that the
    plain chart's Newton does not reach (D 3.04315 and 3.04335 at M 512, where its Jacobian is near-singular). build() takes
    their change from the lower M against the plain chart's value there, so it includes the difference of the two charts.
    A missing folder, a result without its tails, or tails of another (D, M) stops the export"""
    out = []
    for task in TILT_TASKS:
        folder = os.path.join(raw_root, task, "out")
        if not os.path.isdir(folder):
            sys.exit(f"export_lowD: {folder} is missing")
        for f in sorted(glob.glob(os.path.join(folder, "pilot_D*_M*.json"))):
            r = json.load(open(f))
            if not r.get("converged"):
                continue
            name = f"tails_D{r['D']:.6f}_M{r['M']}.json"
            if not os.path.isfile(os.path.join(folder, name)):
                sys.exit(f"export_lowD: {task}/out/{name} is missing: a tilted value needs its series tails")
            t = json.load(open(os.path.join(folder, name)))
            if (round(t["D"], 6), int(t["M"])) != (round(r["D"], 6), int(r["M"])):
                sys.exit(f"export_lowD: {task}/out/{name} holds D {t['D']} M {t['M']}, not its solve's")
            hi = r["Delta"]
            lo = float(Fraction(Decimal(r["Delta_str"])) - Fraction(hi))
            out.append(dict(D=r["D"], M=r["M"], Delta=hi, Delta_lo=lo, F=r["F"], tail_c=t["tail_c"], tail_h=t["tail_h"],
                            converged=True, seconds=r.get("wall_s"), _src=f"{task}/out/{os.path.basename(f)}"))
    return out


FLOOR_F = 1e-20          # lowD_dd.py --accept, the floor rule's acceptance level (#945)
FLOOR_DDELTA = 1e-15     # Delta's own Newton correction allowed for a record accepted at the floor


def floor_ok(r):
    """a record that lowD_dd.py's floor rule accepted above |F| 1e-25 (#945) counts when |F| is at most FLOOR_F and
    Delta's own Newton correction dDelta_est is at most FLOOR_DDELTA, so that its Delta error is far below the M changes
    the table quotes (D 3.04315: -1.0e-17 at M 320 and -2.9e-22 at M 384, against a change of -1.0e-10)"""
    e = r.get("dDelta_est")
    return r.get("F") is not None and r["F"] <= FLOOR_F and e is not None and abs(e) <= FLOOR_DDELTA


def build(raw_root=RAW_ROOT, tail_rule=True, lift_rule=True):
    """the rows of delta_dd_lowD.csv (dicts), sorted by D and M; tail_rule=False keeps a record whose series tail is above TAIL_MAX
    when its |F| is the smallest at its (D, M) (the control of verify_picks); lift_rule=False reads the lifts' records as they are
    (the control of verify_lifts)"""
    best, polluted = {}, {}
    for r in list(records("lowD_dd*.jsonl")) + list(records("lowD_highM/*points*.jsonl")) + raw_records(raw_root) \
            + relayout_records(raw_root) + lift_records(raw_root, lift_rule) + tilted_records(raw_root):
        if r.get("converged") is False or r.get("Delta") is None or r.get("D", 99) >= 8.25:
            continue
        if r.get("F") is not None and r["F"] > 1e-25 and not floor_ok(r):
            continue
        key = (round(r["D"], 6), int(r["M"]))
        d = r["Delta"]
        hi, lo = (d[0], d[1]) if isinstance(d, (list, tuple)) else (d, r.get("Delta_lo", 0.0))
        sens = r.get("sens_max", max(r["sens"]) if r.get("sens") else None)
        row = dict(D=key[0], M=key[1], Delta_hi=hi, Delta_lo=lo, F=r.get("F"), tail_c=r.get("tail_c"),
                   tail_h=r.get("tail_h"), sens_max=sens, dDelta_est=r.get("dDelta_est"), source=r["_src"].replace(os.sep, "/"),
                   seconds=r.get("seconds"))
        # a clean solve is used over a polluted one at the same (D, M) whatever their |F|, a series tail above TAIL_MAX making one
        # polluted; among equals, the smaller |F|
        pol = POLLUTED.get(key + (r["_src"].replace(os.sep, "/"),))
        tails = [t for t in (r.get("tail_c"), r.get("tail_h")) if t is not None]
        if not pol and tail_rule and tails and max(tails) > TAIL_MAX:
            pol = f"series tail {max(tails):.1e} above {TAIL_MAX:g}"
        prov = r.get("_provisional")
        row["status"] = "provisional: " + prov if prov else "polluted: " + pol if pol else "clean"
        store = polluted if pol or prov else best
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


def verify_picks(raw_root, mutate=""):
    """(problems, values): no row used as a value (status clean) has a series tail above TAIL_MAX. mutate == "pick" builds the rows
    without the tail rule, which keeps the smaller |F| whatever the node layout: D 3.7, M 64 then takes the 0.01..0.7 nodes' record"""
    rows = build(raw_root, tail_rule=mutate != "pick")
    bad = [r for r in rows if r["status"] == "clean" and any(t is not None and t > TAIL_MAX for t in (r["tail_c"], r["tail_h"]))]
    for r in bad:
        print(f"  D {r['D']}, M {r['M']}: tails {r['tail_c']:.1e}, {r['tail_h']:.1e} above {TAIL_MAX:g}, source {r['source']}")
    return len(bad), sum(1 for r in rows if r["status"] == "clean")


def verify_lifts(raw_root, mutate=""):
    """(problems, values): every clean row of a LIFT_TASKS folder is the pass 2 record of its (D, M), converged, with the row's
    Delta, |F| and file. mutate == "lift" builds the rows with the lifts' records as they are, where a point with a pass 1 only
    (D 3.125, M 384 of I1231-dh170) is a value"""
    rows = build(raw_root, lift_rule=mutate != "lift")
    mine = [r for r in rows if r["status"] == "clean" and r["source"].split("/")[0] in {t.split("/")[0] for t in LIFT_TASKS}]
    p2 = {}
    for r in lift_records(raw_root, rule=False):
        if r["source"].startswith("pass 2") and r["converged"]:
            d = r["Delta"]
            p2.setdefault((round(r["D"], 6), int(r["M"])), []).append((d, r.get("Delta_lo", 0.0), r["F"], r["_src"]))
    bad = [r for r in mine if not any((r["Delta_hi"], r["Delta_lo"], r["F"], r["source"]) == q for q in p2.get((r["D"], r["M"]), []))]
    for r in bad:
        print(f"  D {r['D']}, M {r['M']}: no converged pass 2 record of {r['source']} has its Delta and |F|")
    return len(bad), len(mine)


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


def cell(v):
    """a CSV cell as the writers format it"""
    return "" if v is None else (repr(v) if isinstance(v, float) else v)


def tau_reject(r):
    """why a matched-determinant root record is not a value, or None: one sign change in the first bracket, a bracket
    that passed (a verdict's `passed`, no `error`), |F| at most TAU_F, the smallest pivot ratio above TAU_PIVOT where
    the record has it, and gamma equal to 1/lam"""
    n = r.get("n_signchanges")
    if n != 1:
        return f"{n} sign changes in the first bracket, not 1"
    if r.get("passed") is False or r.get("error") is not None:
        return f"the record did not pass ({r.get('error')})"
    if r.get("F_out") is None or not r["F_out"] <= TAU_F:
        return f"|F| {r.get('F_out')} is not at most {TAU_F:g}"
    p = r.get("min_pivot_ratio")
    if p is not None and not p > TAU_PIVOT:
        return f"smallest pivot ratio {p:g} is not above {TAU_PIVOT:g}"
    if not abs(r["gamma"] * r["lam"] - 1) <= 1e-15:
        return f"gamma {r['gamma']!r} is not 1/lam {r['lam']!r}"
    return None


def tau_records(raw_root=RAW_ROOT, mutate=""):
    """[(record, source, folder)], the root record of each RAW_TAU file: the verdict of a bracket search, or the `root`
    record of the M' 160 run, whose root_check.txt must also end in PASS. A missing file or a record tau_reject refuses
    stops the export. mutate="signchanges" gives the first record a second sign change (the control)."""
    out = []
    for i, (task, name) in enumerate(RAW_TAU):
        path = os.path.join(raw_root, task, name)
        if not os.path.isfile(path):
            sys.exit(f"export_lowD: {task}/{name} is missing under {raw_root}")
        with open(path) as fh:
            recs = [json.loads(line) for line in fh if line.strip()]
        roots = [r for r in recs if r.get("kind") == "root"
                 or (r.get("kind") == "verdict" and r.get("test") == "bracket_root")]
        if len(roots) != 1:
            sys.exit(f"export_lowD: {task}/{name} has {len(roots)} root records, not 1")
        r = dict(roots[0])
        if mutate == "signchanges" and i == 0:
            r["n_signchanges"] = 2
        why = tau_reject(r)
        if why:
            sys.exit(f"export_lowD: {task}/{name}: {why}")
        folder = os.path.dirname(path)
        if r["kind"] == "root":
            chk = os.path.join(folder, "root_check.txt")
            if not os.path.isfile(chk):
                sys.exit(f"export_lowD: {task}/{os.path.dirname(name)}/root_check.txt is missing")
            with open(chk) as fh:
                passed = fh.read().strip().endswith(": PASS")
            if not passed:
                sys.exit(f"export_lowD: {task}/{os.path.dirname(name)}/root_check.txt does not end in PASS")
        out.append((r, f"{task}/{name}", folder))
    return out


def tau_rows(raw_root=RAW_ROOT, mutate=""):
    """the rows of gamma_tau_lowD.csv (dicts), by M'"""
    import numpy as np
    task, name = RAW_TAU_DELTA
    path = os.path.join(raw_root, task, name)
    if not os.path.isfile(path):
        sys.exit(f"export_lowD: {task}/{name} is missing under {raw_root}")
    with open(path) as fh:
        solves = {r["tag"] + ".npz": r for r in map(json.loads, filter(str.strip, fh)) if r.get("converged")}
    rows = []
    for r, src, folder in tau_records(raw_root, mutate):
        st = r["state"]
        if st in solves:
            s = solves[st]
            if (s["D"], s["Mp"]) != (r["D"], r["M"]):
                sys.exit(f"export_lowD: {src}'s state {st} is D {r['D']} M' {r['M']}, its solve in {task}/{name} "
                         f"D {s['D']} M' {s['Mp']}")
            delta, dsrc, (s0, L) = [s["Delta"], s["Delta_lo"]], f"{task}/{name}", (s["s0"], s["L"])
        else:
            f = os.path.join(folder, "in", st)
            if not os.path.isfile(f):
                sys.exit(f"export_lowD: the state {st} of {src} is in no solve of {task}/{name} and not at {f}")
            d = np.load(f, allow_pickle=False)
            m = json.loads(str(d["meta"]))
            if (m["D"], m["M"]) != (r["D"], r["M"]):
                sys.exit(f"export_lowD: {f} is D {m['D']} M' {m['M']}, its root record D {r['D']} M' {r['M']}")
            delta, (s0, L) = [float(d["zh"][-1]), float(d["zl"][-1])], m["map"]
            dsrc = os.path.relpath(f, raw_root).replace(os.sep, "/")
        rows.append(dict(D=r["D"], Mp=r["M"], map_s0=s0, map_L=L, Delta_hi=delta[0], Delta_lo=delta[1], F=r["F_out"],
                         lam=r["lam"], gamma=r["gamma"], source=src, Delta_source=dsrc))
    rows.sort(key=lambda r: r["Mp"])
    if len({r["Mp"] for r in rows}) != len(rows) or len({(r["D"], r["map_s0"], r["map_L"]) for r in rows}) != 1:
        sys.exit("export_lowD: the tau roots repeat an M' or do not share one D and map")
    for i, r in enumerate(rows):
        lo = rows[i - 1] if i else None
        r["gamma_change_from_lower_Mp"] = r["gamma"] - lo["gamma"] if lo else None
        # double-double, the hi parts first, as change_from_lower_M
        r["Delta_change_from_lower_Mp"] = ((r["Delta_hi"] - lo["Delta_hi"]) + (r["Delta_lo"] - lo["Delta_lo"])
                                           if lo else None)
        r["best"] = int(i == len(rows) - 1)
        r["resolved"] = int(bool(r["best"] and lo and abs(r["gamma_change_from_lower_Mp"]) <= GAMMA_RESOLVED))
    return rows


def verify_tilted(mutate=""):
    """(problems, cases): tilted_records on a planted folder in a temporary directory. A converged solve with its tails
    loads as one record whose Delta_lo is the decimal's remainder; one without its tails stops the export. mutate == "tilt"
    plants the tails file for the second solve too, so that the refusal does not happen"""
    import tempfile
    global TILT_TASKS
    keep, bad = TILT_TASKS, 0
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "I0-t", "out")
        os.makedirs(out)
        for D, tails in ((3.0, True), (3.5, mutate == "tilt")):
            json.dump(dict(D=D, M=8, converged=True, Delta=2.0, Delta_str="2.0000000000000000001", F=1e-28, wall_s=1.0),
                      open(os.path.join(out, f"pilot_D{D:.6f}_M8.json"), "w"))
            if tails:
                json.dump(dict(D=D, M=8, tail_c=1e-40, tail_h=1e-41), open(os.path.join(out, f"tails_D{D:.6f}_M8.json"), "w"))
        TILT_TASKS = ("I0-t",)
        try:
            tilted_records(tmp)
            print("FAIL a tilted solve without its tails was taken")
            bad += 1
        except SystemExit as e:
            print(f"ok   a tilted solve without its tails stops the export ({e})")
        os.remove(os.path.join(out, "pilot_D3.500000_M8.json"))
        rs = tilted_records(tmp)
        good = len(rs) == 1 and rs[0]["tail_h"] == 1e-41 and abs(rs[0]["Delta_lo"] - 1e-19) < 1e-34
        print(f"{'ok  ' if good else 'FAIL'} a solve with its tails loads: {len(rs)} record, Delta_lo "
              f"{rs[0]['Delta_lo'] if rs else None}")
        bad += not good
        TILT_TASKS = keep
    return bad, 2


def verify_tau(raw_root=RAW_ROOT, mutate=""):
    """gamma_tau_lowD.csv against the rows rebuilt from the raw records, cell by cell as the writer formats them.
    Returns (cells that differ, cells) and prints a DIFFERS line for each. mutate="tau_gamma" shifts the best row's
    gamma by 1e-9 first (the control, which must differ)."""
    want = [{c: cell(r[c]) for c in TAU_COLS} for r in tau_rows(raw_root, mutate)]
    have = list(csv.DictReader(open(os.path.join(HERE, "data", TAU_CSV))))
    if mutate == "tau_gamma":
        have[-1]["gamma"] = repr(float(have[-1]["gamma"]) + 1e-9)
        print(f"mutated: the gamma of the M' {have[-1]['Mp']} row of {TAU_CSV} shifted by 1e-9")
    bad = abs(len(want) - len(have))
    for w, h in zip(want, have):
        for c in TAU_COLS:
            if str(w[c]) != h[c]:
                bad += 1
                print(f"DIFFERS: tau-mapped gamma at M' {w['Mp']}: {c} {h[c]!r} against its source's {w[c]!r}")
    n = len(have) * len(TAU_COLS)
    print(f"  tau-mapped gamma: {len(have)} rows of {TAU_CSV}, {bad} of {n} cells differ from their sources")
    return bad, n


def main():
    args = sys.argv[1:]
    raw_root = args[args.index("--raw") + 1] if "--raw" in args else RAW_ROOT
    mutate = next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), "")
    known = ("pick", "lift", "tilt", "tau_gamma", "signchanges")
    if mutate and mutate not in known:
        print(f"unknown --mutate={mutate}; one of {', '.join(known)}", file=sys.stderr)
        sys.exit(2)
    if "--verify_picks" in args or mutate == "pick":
        bad, n = verify_picks(raw_root, mutate)
        print(f"verify: {n - bad} of {n} clean rows have both series tails at most {TAIL_MAX:g}")
        sys.exit(1 if bad else 0)
    if "--verify_lifts" in args or mutate == "lift":
        bad, n = verify_lifts(raw_root, mutate)
        print(f"verify: {n - bad} of {n} clean lift rows are a converged pass 2 record")
        sys.exit(1 if bad else 0)
    if "--verify_tilted" in args or mutate == "tilt":
        bad, n = verify_tilted(mutate)
        print(f"verify: {n - bad} of {n} planted tilted cases as required")
        sys.exit(1 if bad else 0)
    if "--verify" in args or mutate:
        bad, n = verify_tau(raw_root, mutate)
        print(f"verify: {n - bad} of {n} cells of {TAU_CSV} equal their sources")
        sys.exit(1 if bad else 0)
    rows = build(raw_root)
    out = os.path.join(HERE, "data", "delta_dd_lowD.csv")
    cols = ["D", "M", "Delta_hi", "Delta_lo", "F", "tail_c", "tail_h", "change_from_lower_M", "best", "resolved", "gamma",
            "status", "source", "seconds"]
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for r in rows:
            w.writerow([cell(r[c]) for c in cols])
    nb = sum(r["best"] for r in rows)
    print(f"wrote {out}: {len(rows)} rows, {nb} values of D from {rows[0]['D']} to {rows[-1]['D']}, "
          f"{sum(r['resolved'] for r in rows)} resolved")
    trows = tau_rows(raw_root)
    out = os.path.join(HERE, "data", TAU_CSV)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(TAU_COLS)
        for r in trows:
            w.writerow([cell(r[c]) for c in TAU_COLS])
    print(f"wrote {out}: {len(trows)} rows at D {trows[0]['D']}, M' {trows[0]['Mp']} to {trows[-1]['Mp']}, "
          f"{sum(r['resolved'] for r in trows)} resolved")


if __name__ == "__main__":
    main()
