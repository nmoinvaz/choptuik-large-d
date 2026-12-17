#!/usr/bin/env python3
"""The chart offsets of the h22 walk's renewals (#1153) as data/chart_offsets_lowD.csv: one row per anchor that a chart
renewal (raw I1153-mac/renew_h22/renew.sh) re-solved on a new chart, with Delta on the walk's chart and on the new one.

A renewal is a folder of the raw-data repository (default OUT of renew.sh, <walk>/chart2) that data/raw_sources.csv
registers with reader chart_offsets and role renewal. Its chart_map.txt lists the re-solved anchors, one line "K PATH" per
point (PATH relative to the walk's folder, the renewal folder's parent). For each anchor K (walk folder W<K-1>):
  old  the walk's own record, W<K-1>/*_M320.json (the table's row, data/delta_tilted_lowD.csv)
  new  the map's record
  own-plan |F|  the plan check of each state (planchk/point_check.sh, rii.py --check_only --plan own): the walk's in
       <walk>/planchk/W<K-1>_pt_own.log, the renewal's in <renewal>/planchk/W<K-1>_pt_own.log
  offset = Delta_new - Delta_old, in Decimal from the two Delta_str, stored as the nearest double
Delta is stored as the tilted table stores it, the nearest double and the double of the remainder (hi, lo).

The run refuses (exit 1, nothing written) when the renewal's renew.log does not end in "RENEW yes" or it holds
renew_stop.txt; when a record named by the map or the walk's record of an anchor is missing; when a record is not
converged to the walk's tol (converged, reason tol or floor, |F| <= 1e-26) or the two records' D differ; when a plan
check's log is missing or its own-plan |F| is above 1e-20 (point_check.sh's gate); and when the new records are not all on
one chart, the old ones not on one chart, or the two charts are the same (export_tilted_lowD.chart_id, chart_same.py
--no_segs's fingerprint, both stored).

    cd hp && python3 i1153/chart2_offsets.py [--raw ROOT]             writes data/chart_offsets_lowD.csv
    cd hp && python3 i1153/chart2_offsets.py --verify [--raw ROOT]    rebuilds it and compares cell by cell (exit 1 on a difference)
    cd hp && python3 i1153/chart2_offsets.py --verify --mutate=old    the control: the last anchor's new Delta is taken from
                                                                      its old record (offset 0), so --verify must fail
    --renewal FOLDER (relative to ROOT) takes that folder in place of the registry's, and --out PATH writes or verifies PATH
    in place of the table (the planted test, i1153/chart2_take_test.py). ROOT defaults to ../../choptuik-large-d-raw.
"""
import csv
import json
import os
import re
import sys
from decimal import Decimal, getcontext
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
sys.path.insert(0, HERE)
from export_tilted_lowD import chart_id, parts  # noqa: E402
from raw_sources import pairs  # noqa: E402
from walk_refs import folder, own_record, read_map  # noqa: E402

getcontext().prec = 60
RAW_ROOT = os.path.join(HP, "..", "..", "choptuik-large-d-raw")
CSV = os.path.join(HP, "data", "chart_offsets_lowD.csv")
COLS = ["D", "point", "Delta_old_hi", "Delta_old_lo", "Delta_new_hi", "Delta_new_lo", "offset", "F_old", "F_new",
        "own_F_old", "own_F_new", "chart_old", "chart_new", "source_old", "source_new"]
TOL_F = 1e-26      # the walk's tol
OWN_F = 1e-20      # point_check.sh's own-plan gate
OWN = re.compile(r"plan own; \|F\| ([0-9.]+e[+-][0-9]+)")


def converged(j):
    return j.get("converged") is True and j.get("reason") in ("tol", "floor") and j.get("F", 1) <= TOL_F


def own_F(log):
    """the own-plan |F| of a plan-check log (its last such line), or None"""
    if not os.path.exists(log):
        return None
    m = OWN.findall(open(log).read())
    return float(m[-1]) if m else None


def renewal_rows(raw, ren, mutate="", errors=None):
    """the rows of one renewal folder (relative to raw); every refusal is appended to errors"""
    err = errors if errors is not None else []
    R = os.path.join(raw, ren)
    h22 = os.path.dirname(R)
    log = os.path.join(R, "renew.log")
    done = [ln for ln in open(log).read().splitlines() if ln.startswith("RENEW ")] if os.path.exists(log) else []
    if not done or not done[-1].startswith("RENEW yes"):
        err.append(f"{ren}: renew.log does not end in RENEW yes ({done[-1][:80] if done else 'no RENEW line'})")
    if os.path.exists(os.path.join(R, "renew_stop.txt")):
        err.append(f"{ren}: renew_stop.txt is present: {open(os.path.join(R, 'renew_stop.txt')).read().strip()[:120]}")
    mp = os.path.join(R, "chart_map.txt")
    if not os.path.exists(mp):
        err.append(f"{ren}: chart_map.txt is missing")
        return []
    cmap = read_map(mp, h22)
    rows, charts_old, charts_new = [], set(), set()
    for K in sorted(cmap, reverse=True):
        w = folder(K)
        new = cmap[K]
        try:
            old = own_record(h22, K)
        except LookupError as e:
            err.append(f"{ren}: point {K}: the walk's record: {e}")
            continue
        if not os.path.exists(new):
            err.append(f"{ren}: point {K}: {os.path.relpath(new, raw)} is missing")
            continue
        jo, jn = json.load(open(old)), json.load(open(new))
        if mutate == "old" and K == max(cmap):
            jn = dict(jn, Delta_str=jo["Delta_str"])
        for tag, j, p in (("old", jo, old), ("new", jn, new)):
            if not converged(j):
                err.append(f"{ren}: point {K} ({w}) {tag} record {os.path.relpath(p, raw)} not converged to the walk's tol: "
                           f"converged {j.get('converged')} reason {j.get('reason')} F {j.get('F')}")
        if jo["D"] != jn["D"]:
            err.append(f"{ren}: point {K}: D {jo['D']} in the walk's record, {jn['D']} in the renewed one")
        fo = own_F(os.path.join(h22, "planchk", f"{w}_pt_own.log"))
        fn = own_F(os.path.join(R, "planchk", f"{w}_pt_own.log"))
        for tag, f in (("walk's", fo), ("renewal's", fn)):
            if f is None:
                err.append(f"{ren}: point {K} ({w}): no own-plan |F| in the {tag} plan check (planchk/{w}_pt_own.log)")
            elif f > OWN_F:
                err.append(f"{ren}: point {K} ({w}): the {tag} own-plan |F| {f:.3e} is above {OWN_F:g}")
        co, cn = (chart_id(p[:-len(".json")] + ".npz") if os.path.exists(p[:-len(".json")] + ".npz") else None
                  for p in (old, new))
        if co is None or cn is None:
            err.append(f"{ren}: point {K} ({w}): a state npz is missing beside its record")
        charts_old.add(co)
        charts_new.add(cn)
        xo, xn = Decimal(jo["Delta_str"]), Decimal(jn["Delta_str"])
        (oh, ol), (nh, nl) = parts(jo["Delta_str"]), parts(jn["Delta_str"])
        rows.append(dict(D=repr(float(jo["D"])), point=w, Delta_old_hi=repr(oh), Delta_old_lo=repr(ol), Delta_new_hi=repr(nh),
                         Delta_new_lo=repr(nl), offset=repr(float(xn - xo)), F_old=repr(float(jo["F"])),
                         F_new=repr(float(jn["F"])), own_F_old="" if fo is None else repr(fo),
                         own_F_new="" if fn is None else repr(fn), chart_old=co or "", chart_new=cn or "",
                         source_old=os.path.relpath(old, raw), source_new=os.path.relpath(new, raw)))
    if len(charts_new) != 1:
        err.append(f"{ren}: the renewed records are on {len(charts_new)} charts, not one: {sorted(map(str, charts_new))}")
    if len(charts_old) != 1:
        err.append(f"{ren}: the walk's records of the anchors are on {len(charts_old)} charts, not one: {sorted(map(str, charts_old))}")
    if charts_new and charts_new == charts_old:
        err.append(f"{ren}: the renewed records are on the walk's own chart {sorted(charts_new)}")
    return rows


def build(raw, renewals, mutate=""):
    errors, rows = [], []
    for ren in renewals:
        rows += renewal_rows(raw, ren, mutate, errors)
    if not renewals:
        errors.append("no renewal registered (data/raw_sources.csv, reader chart_offsets, role renewal) and no --renewal")
    if errors:
        for e in errors:
            print(f"chart2_offsets: REFUSED {e}")
        sys.exit(1)
    return rows


def main():
    args = sys.argv[1:]

    def opt(name, default=None):
        return args[args.index(name) + 1] if name in args else default

    raw = opt("--raw", RAW_ROOT)
    out = opt("--out", CSV)
    mutate = next((a.split("=", 1)[1] for a in args if a.startswith("--mutate=")), "")
    renewals = [opt("--renewal")] if "--renewal" in args else [p for p, r in pairs("chart_offsets") if r == "renewal"]
    rows = build(raw, renewals, mutate)
    for r in rows:
        print(f"{r['point']} D {r['D']}: offset {float(r['offset']):+.6e}, |F| old {float(r['F_old']):.2e} new "
              f"{float(r['F_new']):.2e}, own-plan old {r['own_F_old']} new {r['own_F_new']}")
    for ren in renewals:
        rr = [r for r in rows if r["source_new"].startswith(ren + "/")]
        off = [float(r["offset"]) for r in rr]   # down in D, so offset(N-1) first
        d5 = sum((-1) ** j * comb(5, j) * x for j, x in enumerate(off)) if len(off) == 6 else float("nan")
        print(f"summary {ren}: {len(rr)} anchors {rr[-1]['point']}-{rr[0]['point']}, offsets {min(off):+.4e} to "
              f"{max(off):+.4e}, fifth difference {d5:+.2e}, own-plan |F| at most "
              f"{max(float(r[c]) for r in rr for c in ('own_F_old', 'own_F_new')):.2e}, chart {rr[0]['chart_old']} -> "
              f"{rr[0]['chart_new']}")
    if "--verify" in args or mutate:
        have = list(csv.DictReader(open(out))) if os.path.exists(out) else []
        bad = abs(len(have) - len(rows)) * len(COLS)
        if len(have) != len(rows):
            print(f"DIFFERS: {len(have)} rows in {os.path.basename(out)}, {len(rows)} rebuilt")
        for w, h in zip(rows, have):
            for c in COLS:
                if w[c] != h.get(c):
                    bad += 1
                    print(f"DIFFERS: {h.get('point')} {c}: {h.get(c)!r} in the table, {w[c]!r} from raw")
        n = len(have) * len(COLS)
        print(f"verify: {n - min(bad, n)} of {n} cells of {os.path.basename(out)} equal their sources"
              + (f" (mutate={mutate})" if mutate else ""))
        sys.exit(1 if bad else 0)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out}: {len(rows)} anchors of {len(renewals)} renewal(s)")


if __name__ == "__main__":
    main()
