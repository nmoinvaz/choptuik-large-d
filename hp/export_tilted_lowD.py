#!/usr/bin/env python3
"""The tilted-chart points below D = 3.04315 as data/delta_tilted_lowD.csv (#1234): the rows the six low-D figures add
to data/delta_dd_lowD.csv, whose lowest D is 3.04315. The two tables stay apart because the fits read delta_dd_lowD.csv.

A row is the best converged solve of hp's tilted-chart march (#1153) at one (D, chart, M). Read under RAW (the clone of
choptuik-large-d-raw, default ../../choptuik-large-d-raw), one result JSON per solve (`<tag>_D<D>_M<M>.json`, its Delta
as a 50-digit string) and its jsonl for the size of Newton's last shift. The folders, FOLDERS, are the rows of
data/raw_sources.csv whose reader is export_tilted_lowD, in the file's order. The row's role is the chart (pilot,
re-noded or half-node) and its note says which D and M the folder holds. `raw_sources.py add` puts in a new folder, and
`raw_sources.py check` lists a folder that a reader would take but the file does not name.
The half-node chart is the re-noded chart with a node at x0/2. Its solves carry no error from the centre series at x0
(findings F509, about 0.02-0.03 of the residual that series leaves at x0), and a half-node row replaces the re-noded
row at its (D, M).
The horizon-node chart is the half-node chart with one more node, halfway from the last node to the horizon
(hp/i1153/node_half.py --side horizon). Its solves carry no error from the horizon series at the last node, which near
D 3.011 is summed at its radius of convergence, and a horizon-node row replaces the half-node and re-noded rows at its
(D, M).
A solve is a row when it converged, is no probe, start-only or mutated control, lies below D 3.04315, and has |F| at most
1e-25 (the floor) or a shift of Delta from one more Newton call (delta_csv.err_of) at most NEWTON_MAX. The row at a
(D, chart, M) is the one with the smallest |F|; `spread` is how far the other accepted solves there (a replan, a second
start) lie from it. A state re-solved on a fresh plan replaces the solve it started from: a record of hp/tilted_record.py
names those in "replaces", and a pilot.py --replan --replan_all record names its start state in "state", whose own record
(the same stem, D, chart and M) is then dropped, and so on back along the chain of start states. The change from the next lower M is taken within one chart only. `best` marks the row at the largest M of
its D (the horizon-node chart first, then the half-node and the re-noded one, where charts share an M), `resolved` a best row whose change is at most 1e-8
(export_lowD.RESOLVED); a single M has no change and is not resolved. D is the double each solve was made at.
`walk_chart` numbers the charts of the 22-node walk (its points R1fin, F, W, W2, ... under I1153-mm5/frontier/h22, and a
point's re-solve on a replanned valley, W65_r5; WALK):
1 for the chart of the walk's highest D, then 2, 3, ... for each new chart met going down in D, empty off the walk. A row's chart is read from its
state's npz beside the json, the fields of chart_same.py --no_segs (M, the nodes, the valley, kt, kc, ks, h and h', bit for
bit; the plans may differ by lane). A chart renewal (raw I1153-mac/renew_h22) re-solves points on a new chart, and the
walk's Delta moves by about 4.5e-9 between two charts, so a difference across two walk_chart values carries that offset
(data/chart_offsets_lowD.csv, i1153/chart2_offsets.py).

    cd hp && python3 export_tilted_lowD.py [--raw ROOT]            writes data/delta_tilted_lowD.csv
    cd hp && python3 export_tilted_lowD.py --verify [--raw ROOT]   rebuilds it and compares cell by cell (exit 1 on a difference)
    cd hp && python3 export_tilted_lowD.py --mutate=accept|dtop|nohalf   the controls: each must differ, so --verify fails
      accept  every converged-or-not solve is a row (the unconverged 3.02 floor_cut solve enters)
      dtop    rows at D >= 3.04315 are kept, which the dd table already holds
      nohalf  the re-noded rows that a half-node row replaces are kept
      nohorizon  the half-node and re-noded rows that a horizon-node row replaces are kept
      noreplace  the solves that a re-solved record replaces (its "replaces", or a replanned pilot's start) are kept; it
                 also compares the rows beneath the horizon-node rows with and without the replacement, since a
                 horizon-node row can hide every solve it acts on
      walkchart  the lowest walk row's h[0] is moved by one ulp before its chart is read, so that row is on a chart of
                 its own
The raw commit read for the committed table is in notes/LOWD_FIGURES.md.
"""
import ast
import csv
import glob
import hashlib
import json
import math
import os
import re
import sys
import zipfile
from collections import defaultdict
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "i1153"))
from delta_csv import err_of  # noqa: E402
from export_lowD import RESOLVED  # noqa: E402
from raw_sources import pairs  # noqa: E402

RAW_ROOT = os.path.join(HERE, "..", "..", "choptuik-large-d-raw")
FOLDERS = tuple(pairs("export_tilted_lowD"))      # (folder, chart); a folder with * stands for its matching subfolders
CHART_RANK = {"pilot": 0, "re-noded": 1, "half-node": 2, "horizon-node": 3}   # which chart's row is best where charts share an M
D_TOP = 3.04315           # the dd table's lowest D
FLOOR_F = 1e-25           # a solve at the floor needs no shift estimate
NEWTON_MAX = 1e-13        # a feeder's shift of Delta: 1e-3 of the smallest M change measured (1.0e-10 at D 3.04315)
CSV = os.path.join(HERE, "data", "delta_tilted_lowD.csv")
COLS = ["D", "M", "chart", "walk_chart", "Delta_hi", "Delta_lo", "F", "newton_shift", "change_from_lower_M", "best", "resolved", "status",
        "spread", "source", "wall_s"]
SKIP = re.compile(r"(probe|startonly)|_nochart_")
# the walk's points (hp/i1153 lane_tools numbering: 0 R1fin, 1 F, 2 W, K >= 3 W<K-1>); C, the null test at D 3.016, is not one
WALK = re.compile(r"^I1153-mm5/frontier/h22/(R1fin|F|W\d*(?:_r\d+)?)/")   # W65_r5: W65 re-solved on a replanned valley
CHART_FIELDS = ("M", "nodes", "valley", "kt", "kc", "ks", "h", "hp")   # chart_same.py --no_segs


def npz_meta(path):
    """the json meta of a state npz, read with the standard library: its meta.npy is one 0-d unicode array"""
    with zipfile.ZipFile(path) as z:
        b = z.read("meta.npy")
    if b[:6] != b"\x93NUMPY":
        sys.exit(f"export_tilted_lowD: {path}: meta.npy is not an npy array")
    n = 10 if b[6] == 1 else 12          # the header's length takes 2 bytes in format 1, 4 in formats 2 and 3
    end = n + int.from_bytes(b[8:n], "little")
    head = ast.literal_eval(b[n:end].decode("latin1"))
    if not head["descr"].startswith("<U") or head["shape"] != ():
        sys.exit(f"export_tilted_lowD: {path}: meta.npy is {head['descr']} of shape {head['shape']}, not one unicode string")
    return json.loads(b[end:].decode("utf-32-le").rstrip("\x00"))


def chart_id(path, nudge=False):
    """chart_same.py's fingerprint of a state's chart without its plans; nudge moves h[0] by one ulp (the control)"""
    meta = npz_meta(path)
    if "h" not in meta:
        sys.exit(f"export_tilted_lowD: {path}: not a state of a designed chart (no h in its meta)")
    c = {k: meta.get(k) for k in CHART_FIELDS}
    if nudge:
        c["h"] = [math.nextafter(c["h"][0], math.inf)] + list(c["h"][1:])
    return hashlib.sha256(json.dumps(c, sort_keys=True).encode()).hexdigest()[:16]


def parts(text):
    """Delta's string as (hi, lo): the nearest double and the double of the remainder, as the dd rows store a value"""
    x = Decimal(text)
    hi = float(x)
    return hi, float(x - Decimal(hi))


def solves(raw, mutate="", replaced=None):
    """every accepted solve of FOLDERS as a dict, unsorted; replaced, a list, gets (D, M, chart, new source, old source,
    new Delta minus old) for each solve a re-solve drops"""
    out = []
    for folder, chart in FOLDERS:
        # a folder with a * stands for its matching subfolders (the march below D 3.018 keeps one per D)
        paths = sorted(glob.glob(os.path.join(raw, folder))) if "*" in folder else [os.path.join(raw, folder)]
        if not paths or not all(os.path.isdir(q) for q in paths):
            sys.exit(f"export_tilted_lowD: {os.path.join(raw, folder)} is missing; clone "
                     f"https://github.com/nmoinvaz/choptuik-large-d-raw beside the checkout or pass --raw ROOT")
        for p in sorted(q for path in paths for q in glob.glob(os.path.join(path, "*_D*_M*.json"))):
            stem = os.path.basename(p)[:-len(".json")]
            r = json.load(open(p))
            if SKIP.search(stem) or r.get("mutate", "none") != "none" or "Delta_str" not in r:
                continue
            if not r.get("converged") and mutate != "accept":
                continue
            if r["D"] >= D_TOP - 1e-9 and mutate != "dtop":
                continue
            jl = p[:-len(".json")] + ".jsonl"
            shift = err_of(jl) if os.path.exists(jl) else None
            if mutate != "accept" and not (r["F"] <= FLOOR_F or (shift is not None and shift <= NEWTON_MAX)):
                continue
            hi, lo = parts(r["Delta_str"])
            out.append(dict(D=float(r["D"]), M=int(r["M"]), chart=chart, Delta_hi=hi, Delta_lo=lo, F=r["F"],
                            newton_shift=None if shift is None else float(shift), status="clean",
                            source=f"{os.path.relpath(os.path.dirname(p), raw)}/{stem}.json", wall_s=r.get("wall_s"),
                            _x=Decimal(r["Delta_str"]), _replaces=r.get("replaces"), _start=r.get("state"),
                            _fresh=bool(r.get("replan") and r.get("replan_all"))))
    # a state re-solved on a fresh plan (hp/tilted_record.py) replaces the solve it started from
    gone = {g for s in out if s["_replaces"] for g in ([s["_replaces"]] if isinstance(s["_replaces"], str) else s["_replaces"])}
    if replaced is not None:
        src = {s["source"]: s for s in out}
        for s in out:
            for g in ([s["_replaces"]] if isinstance(s["_replaces"], str) else s["_replaces"] or []):
                if g in src:
                    replaced.append((s["D"], s["M"], s["chart"], s["source"], g, float(s["_x"] - src[g]["_x"])))
    # so does a pilot.py --replan --replan_all solve, and that solve's own start, back along the chain of start states
    by_stem = {(s["D"], s["M"], s["chart"], os.path.basename(s["source"])[:-len(".json")]): s for s in out}
    for s in out:
        cur, seen = s if s["_fresh"] else None, {s["source"]}
        while cur and cur["_start"]:
            cur = by_stem.get((s["D"], s["M"], s["chart"], os.path.splitext(cur["_start"])[0]))
            if cur is None or cur["source"] in seen:
                break
            seen.add(cur["source"])
            gone.add(cur["source"])
            if replaced is not None:
                replaced.append((s["D"], s["M"], s["chart"], s["source"], cur["source"], float(s["_x"] - cur["_x"])))
    gone = gone if "noreplace" not in mutate.split("+") else set()
    return [s for s in out if s["source"] not in gone]


def build(raw, mutate=""):
    """the rows of delta_tilted_lowD.csv (dicts), sorted by D, chart and M"""
    by = defaultdict(list)
    for s in solves(raw, mutate):
        by[(s["D"], s["chart"], s["M"])].append(s)
    rows = {}
    for key, ss in by.items():
        ss.sort(key=lambda s: s["F"])
        rows[key] = dict(ss[0], spread=float(max(abs(s["_x"] - ss[0]["_x"]) for s in ss)) if len(ss) > 1 else None)
    if mutate != "nohalf":
        # a half-node row replaces the re-noded row at its (D, M): that solve carries the centre series' error at x0
        for D, chart, M in [k for k in rows if k[1] == "half-node"]:
            rows.pop((D, "re-noded", M), None)
    if "nohorizon" not in mutate.split("+"):
        # a horizon-node row replaces both: their solves carry the horizon series' error at the last node
        for D, chart, M in [k for k in rows if k[1] == "horizon-node"]:
            rows.pop((D, "half-node", M), None)
            rows.pop((D, "re-noded", M), None)
    for (D, chart, M), r in rows.items():
        lower = [m for (d, c, m) in rows if d == D and c == chart and m < M]
        ch = None
        if lower:
            lo = rows[(D, chart, max(lower))]
            ch = (r["Delta_hi"] - lo["Delta_hi"]) + (r["Delta_lo"] - lo["Delta_lo"])
        r["change_from_lower_M"] = ch
    for D in {k[0] for k in rows}:
        keys = sorted((k for k in rows if k[0] == D), key=lambda k: (k[2], CHART_RANK[k[1]]))
        for k in keys:
            rows[k]["best"] = 0
        top = rows[keys[-1]]
        top["best"] = 1
    # the walk's charts, numbered in the order met going down in D
    walk = sorted((r for r in rows.values() if WALK.match(r["source"])), key=lambda r: (-r["D"], r["M"], r["chart"]))
    ids = {}
    for r in rows.values():
        r["walk_chart"] = None
    for r in walk:
        npz = os.path.join(raw, r["source"][:-len(".json")] + ".npz")
        if not os.path.exists(npz):
            sys.exit(f"export_tilted_lowD: {npz} is missing: a walk row's chart is read from its state")
        cid = chart_id(npz, nudge=mutate == "walkchart" and r is walk[-1])
        r["walk_chart"] = ids.setdefault(cid, len(ids) + 1)
    for r in rows.values():
        ch = r["change_from_lower_M"]
        r["resolved"] = int(bool(r["best"] and ch is not None and abs(ch) <= RESOLVED))
        del r["_x"], r["_replaces"], r["_start"], r["_fresh"]
    return sorted(rows.values(), key=lambda r: (r["D"], r["chart"], r["M"]))


def cell(v):
    return "" if v is None else (repr(v) if isinstance(v, float) else str(v))


def verify(raw, mutate=""):
    """(cells that differ, cells) between the committed table and the one rebuilt from raw; prints each difference"""
    want = [{c: cell(r[c]) for c in COLS} for r in build(raw, mutate)]
    have = list(csv.DictReader(open(CSV)))
    bad = abs(len(want) - len(have))
    if bad:
        print(f"DIFFERS: {len(have)} rows in {os.path.basename(CSV)}, {len(want)} rebuilt")
    for w, h in zip(want, have):
        for c in COLS:
            if w[c] != h[c]:
                bad += 1
                print(f"DIFFERS: D {h['D']} M {h['M']} {h['chart']}: {c} {h[c]!r} in the table, {w[c]!r} from raw")
    if mutate == "noreplace":
        # every solve a re-solve replaces may lie at a D whose horizon-node row hides it, so the control also compares
        # the rows beneath the horizon-node ones, built with the replacement and without it
        a = [{c: cell(r[c]) for c in COLS} for r in build(raw, "nohorizon")]
        b = [{c: cell(r[c]) for c in COLS} for r in build(raw, "nohorizon+noreplace")]
        under = abs(len(a) - len(b)) * len(COLS) + sum(x[c] != y[c] for x, y in zip(a, b) for c in COLS)
        print(f"beneath the horizon-node rows: {under} cells differ without the replacement")
        bad += under
    return bad, len(have) * len(COLS)


def crosscheck(raw):
    """the pilot chart's solves at D 3.04315 (not rows: the dd table holds that D) against the dd table's rows there: the
    tilted solver and hp's own solver, two codes at one (D, M), and the M 320 -> 384 change each gives"""
    dd = {int(r["M"]): (float(r["Delta_hi"]), float(r["Delta_lo"])) for r in
          csv.DictReader(open(os.path.join(HERE, "data", "delta_dd_lowD.csv"))) if r["D"] == repr(D_TOP) and r["status"] == "clean"}
    til = {}
    for p in glob.glob(os.path.join(raw, "I1153-dh610", "pilot", "pilot_D3.043150_M*.json")):
        r = json.load(open(p))
        if r.get("converged") and r["F"] <= FLOOR_F:
            til[int(r["M"])] = Decimal(r["Delta_str"])
    out = []
    for M in sorted(set(dd) & set(til)):
        out.append((M, float(til[M] - Decimal(dd[M][0]) - Decimal(dd[M][1]))))
    chg = None
    if {320, 384} <= set(dd) and {320, 384} <= set(til):
        chg = (float(til[384] - til[320]), (dd[384][0] - dd[320][0]) + (dd[384][1] - dd[320][1]))
    return out, chg


def main():
    args = sys.argv[1:]
    raw = args[args.index("--raw") + 1] if "--raw" in args else RAW_ROOT
    mutate = next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), "")
    if "--verify" in args or mutate:
        bad, n = verify(raw, mutate)
        print(f"verify: {n - bad} of {n} cells of {os.path.basename(CSV)} equal their sources" + (f" (mutate={mutate})" if mutate else ""))
        sys.exit(1 if bad else 0)
    rows = build(raw)
    with open(CSV, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(COLS)
        for r in rows:
            w.writerow([cell(r[c]) for c in COLS])
    print(f"wrote {CSV}: {len(rows)} rows, {sum(r['best'] for r in rows)} values of D from {rows[0]['D']} to {rows[-1]['D']}, "
          f"{sum(r['resolved'] for r in rows)} resolved")
    replaced = []
    solves(raw, replaced=replaced)
    for D, M, chart, new, old, d in sorted(replaced):
        print(f"D {D}, M {M}, {chart}: {new} replaces {old}, Delta {d:+.3e}")
    out, chg = crosscheck(raw)
    for M, d in out:
        print(f"D {D_TOP}, M {M}: tilted solve minus the dd table's row {d:+.2e}")
    if chg:
        print(f"D {D_TOP}, change from M 320 to 384: tilted {chg[0]:+.4e}, dd table {chg[1]:+.4e}")


if __name__ == "__main__":
    main()
