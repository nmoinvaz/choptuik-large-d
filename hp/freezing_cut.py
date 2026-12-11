#!/usr/bin/env python3
"""The freezing cut's size by D, hp/data/freezing_cut.csv, and its interpolation for the rows of data/delta_all.csv (#1176).

The qd and pinned rows of D 67.7 to 73.3 are solutions of the full system with the p1 harmonics above 13 pinned to zero
(kfreeze 13). Freeing them moves Delta by c(13) = Delta(kfreeze 13) - Delta(no cut), about 1e-15, which the rows' err
(the kernel gap 2.4e-23, the pins' and dd-qd spreads) does not contain. c(K) is measured at the D where the same state
was polished in quad-double (hp/qd_window.py --mode full) at kfreeze 13, 15, 17, 21 and with every harmonic free.

    cd hp && python3 freezing_cut.py RAWDIR [--verify] [--mutate=point]
    cd hp && python3 freezing_cut.py --selftest

RAWDIR is a clone of the raw-data repository (I1176-dh170/rec_*.jsonl). Without an option it writes data/freezing_cut.csv;
--verify rebuilds every row from the records and exits 1 on any difference from the written file. --mutate=point moves
the first row's c13 by one unit in its last digit before the verification (the control, which must fail).
The no-cut value is the polish chained from the kf 21 polish, which at D 73 is itself chained from the kf 17 polish (a
direct polish does not converge, raw I1176-dh170/BAR.md B6 to B8b); a run counts only when it converged with |F| <= 1e-50.

Columns: D; c13, c15, c17, c21, the exact differences Delta(kfreeze K) - Delta(no cut) to 8 digits (an estimate of the
cut: the no-cut Delta is the chained polish, and Delta(kfreeze 21) is within c21 of it); Delta13 and Delta_none, the exact
sums to 30 digits; source, the records.

at(D) is the piecewise-linear interpolation of c13 through the measured D, continued with the end segments' slopes over
the 0.3 beyond the first and last (the rows reach D 67.74 and 73.27); it raises outside D 67.7 to 73.3. An estimate:
between the measured D the cut is not computed.
"""
import csv
import glob
import json
import os
import sys

import mpmath as mp

DPS = 80   # set under the main guard, so that an import leaves the caller's precision alone

HERE = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(HERE, "data", "freezing_cut.csv")
FOLDER = "I1176-dh170"
LO, HI = 67.7, 73.3
SUFFIX = " + cut"   # appended to a row's err_kind
# the start of each D's run chain: its kfreeze 13 record, and the no-cut record chained from the kf 21 polish
POINTS = [("D68", "kf13_D68", "kfn_D68c"), ("D70", "D70", "kfn_D70c"), ("D73", "kf13_D73", "kfn_D73c")]
KS = (13, 15, 17, 21)
COLS = ["D", "c13", "c15", "c17", "c21", "Delta13", "Delta_none", "source"]


def total(parts):
    return sum((mp.mpf(x) for x in parts), mp.mpf(0))


def measured(raw, tag):
    """the record of a run that converged with |F| <= 1e-50, else None (also when the run was never made)"""
    f = os.path.join(raw, FOLDER, f"rec_{tag}.jsonl")
    if not os.path.exists(f):
        return None
    r = json.loads(open(f).readline())
    return r if r["conv"] and r["F"] <= 1e-50 else None


def record(raw, tag):
    r = measured(raw, tag)
    if r is None:
        sys.exit(f"{os.path.join(raw, FOLDER, f'rec_{tag}.jsonl')}: not a measurement (missing, or no convergence to |F| 1e-50)")
    return r


def rows_from(raw):
    out = []
    for d, tag13, tagn in POINTS:
        r13, rn = record(raw, tag13), record(raw, tagn)
        D = r13["D"]
        if rn["D"] != D:
            sys.exit(f"{d}: D {D} of {tag13} against {rn['D']} of {tagn}")
        dn = total(rn["Delta_q"])
        row = dict(D=repr(D), Delta13=mp.nstr(total(r13["Delta_q"]), 30), Delta_none=mp.nstr(dn, 30),
                   source=f"{FOLDER}/rec_{tag13}.jsonl, rec_{tagn}.jsonl")
        for k in KS:
            rk = r13 if k == 13 else measured(raw, f"kf{k}_{d}")
            if rk is None:
                # a direct release from P that stalls is no measurement; the run chained from the kf 17 polish stands in, labeled
                rk = record(raw, f"kf{k}_{d}c")
                row["source"] += f"; c{k} chained: rec_kf{k}_{d}c.jsonl"
            row[f"c{k}"] = mp.nstr(total(rk["Delta_q"]) - dn, 8)
        out.append(row)
    return out


def write(rows):
    with open(CSV, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        w.writerows(rows)


def load():
    with open(CSV, newline="") as fh:
        return list(csv.DictReader(fh))


def interp(xs, ys, D):
    """piecewise linear through (xs, ys), the end segments continued over 0.3; raises outside LO..HI"""
    if not LO <= D <= HI:
        raise ValueError(f"no freezing cut measured near D {D} (rows of D {LO} to {HI} only)")
    i = min(max(sum(x <= D for x in xs) - 1, 0), len(xs) - 2)
    return ys[i] + (ys[i + 1] - ys[i]) * (D - xs[i]) / (xs[i + 1] - xs[i])


_cache = {}


def _rows(rows=None):
    if rows is None:
        if "rows" not in _cache:
            _cache["rows"] = load()
        rows = _cache["rows"]
    return rows


def at(D, col="c13", rows=None):
    """c(K) at D (a float), from data/freezing_cut.csv or the given rows"""
    rows = _rows(rows)
    return interp([float(r["D"]) for r in rows], [float(r[col]) for r in rows], D)


def nearest(D, col="c21", rows=None):
    """the measured value of the column nearest D, with its D"""
    r = min(_rows(rows), key=lambda r: abs(float(r["D"]) - D))
    return float(r[col]), float(r["D"])


def add(D, err, kind, rows=None):
    """err and err_kind with the cut in: the row's err plus c13(D), labeled; (err string, kind) as the CSV prints them"""
    c = at(D, rows=rows)
    e = float(err) if err not in ("", None) else 0.0
    return f"{e + c:.1e}", f"{kind}{SUFFIX}" if kind else "cut"


def verify(raw, mutate=""):
    want, have = rows_from(raw), load()
    if mutate == "point":
        have = [dict(r) for r in have]
        m, _, e = have[0]["c13"].partition("e")
        have[0]["c13"] = f"{m[:-1]}{(int(m[-1]) + 1) % 10}e{e}"
        print(f"mutated: the c13 of D {have[0]['D']} read as {have[0]['c13']}")
    bad = 0 if len(want) == len(have) else 1
    for w, h in zip(want, have):
        if w != h:
            bad += 1
            print(f"DIFFERS: D {w['D']}: {w} against {h}")
    print(f"verify: {len(have)} rows against {raw}: {'OK' if not bad else f'{bad} differ'}")
    return not bad


def selftest():
    rows = [dict(D="68.0", c13="1.0e-15"), dict(D="70.0", c13="0.8e-15"), dict(D="73.0", c13="0.2e-15")]
    f = lambda D: at(D, rows=rows)
    ok1 = abs(f(68.0) - 1.0e-15) < 1e-30 and abs(f(70.0) - 0.8e-15) < 1e-30 and abs(f(73.0) - 0.2e-15) < 1e-30
    ok2 = abs(f(69.0) - 0.9e-15) < 1e-30 and abs(f(71.5) - 0.5e-15) < 1e-30   # linear between, not held
    ok3 = abs(f(73.3) - (0.2e-15 - 0.6e-15 / 3 * 0.3)) < 1e-30 and abs(f(67.7) - (1.0e-15 + 0.2e-15 / 2 * 0.3)) < 1e-30
    try:
        f(73.5)
        ok4 = False
    except ValueError:
        ok4 = True
    e, k = add(73.0, "2.4e-23", "kernel", rows)
    ok5 = k == "kernel + cut" and abs(float(e) - 0.2e-15) < 1e-17
    print(f"controls: at the points {ok1}; linear between {ok2}; end segments continued {ok3}; outside raises {ok4}; "
          f"add {ok5}")
    return 0 if ok1 and ok2 and ok3 and ok4 and ok5 else 1


if __name__ == "__main__":
    mp.mp.dps = DPS
    a = sys.argv[1:]
    if "--selftest" in a:
        sys.exit(selftest())
    raw = os.path.abspath(a[0])
    mut = next((x.partition("=")[2] for x in a if x.startswith("--mutate=")), "")
    if "--verify" in a or mut:
        sys.exit(0 if verify(raw, mut) else 1)
    rows = rows_from(raw)
    write(rows)
    print(f"{len(rows)} rows -> {CSV}")
    for r in rows:
        print(f"  D {float(r['D']):10.6f} c13 {r['c13']} c15 {r['c15']} c17 {r['c17']} c21 {r['c21']}")
