#!/usr/bin/env python3
"""The Delta table of the #1201 pipeline (raw I1200-sprite scripts/build_tables.py, its rules unchanged), extended below D 3.031.

    python3 build_table.py --sprite I1200-sprite/results/delta_table.csv --series SERIES.npz --pred PREDICTIONS.csv \
        --tilted hp/data/delta_tilted_lowD.csv [--dd hp/data/delta_dd_lowD.csv] --mode added|current --out TABLE.csv

Mode `sprite`: the stored table of the report, copied as is (the control: part2.py on it must give the report's numbers).
Mode `added`: the report's table plus the rows of the tilted table at D the report did not have (3.020 to 3.030 and 3.032),
    the report's rows kept as they were.
Mode `current`: the report's rows replaced by the current best rows (hp/data/delta_dd_lowD.csv above D 3.04315, the highest M of
    hp/data/delta_tilted_lowD.csv below), and every D of both tables.
Error models (the report's section 2.4 and PROTOCOL.md): R = max(|Delta(M hi) - Delta(M lo)|, 1e-10) where both M of a D are in the
table, else 1e-10; C = max(R, 0.01 |Delta - Delta_series|); S = max(R, |Delta - Delta_series|). Delta_series is the M 512 series
(k <= 8, D0 3.0475) from hp/i1153/series_at.py, whose control (five stored sums to 1e-12) must pass; for the report's rows it
reproduces the report's Delta_series column (checked here to 1e-11). `--mutate series` scales the series by 1.001 and the check
must fail.
"""
import argparse
import csv
import os
import re
import subprocess
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
FLOOR = 1e-10
FIELDS = ["D", "side", "M", "Delta", "sigma_R", "sigma_C", "sigma_S", "Delta_series", "source", "notes"]


def series_at(npz, pred, Ds, mutate=False):
    cmd = [sys.executable, "-I", os.path.join(ROOT, "hp", "i1153", "series_at.py"), npz, pred] + [repr(float(d)) for d in Ds]
    if mutate:
        cmd.append("--mutate")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("series_at.py failed its control:\n" + r.stdout + r.stderr)
    out = {}
    for ln in r.stdout.splitlines():
        m = re.match(r"D (\S+)\s+h \S+\s+Delta (\S+)\s+tail_est (\S+)", ln)
        if m:
            out[float(m.group(1))] = float(m.group(2))
    return out


def read(path):
    return list(csv.DictReader(open(path)))


def tilted_rows(path):
    """{D: {M: row}} of the clean tilted rows, one per (D, M); the re-noded row is preferred where a D and M repeat"""
    best = {}
    for r in read(path):
        if r["status"] != "clean" or float(r["F"]) > 1e-12:
            continue
        k = (float(r["D"]), int(r["M"]))
        if k not in best or r["chart"] == "re-noded":
            best[k] = r
    out = {}
    for (D, M), r in best.items():
        out.setdefault(D, {})[M] = r
    return out


def delta(r):
    return float(r["Delta_hi"]) + float(r["Delta_lo"] or 0)


def below_rows(tilted, ser, only=None):
    """the report's rule: the highest M of a D is the row; its R uses the lower M where one exists"""
    rows = []
    for D in sorted(tilted):
        if only is not None and D not in only:
            continue
        Ms = sorted(tilted[D])
        top = tilted[D][Ms[-1]]
        d = delta(top)
        res = abs(d - delta(tilted[D][Ms[0]])) if len(Ms) > 1 else 0.0
        R = max(res, FLOOR)
        diff = abs(d - ser[D])
        note = f"{tilted[D][Ms[-1]]['chart']} chart"
        if len(Ms) > 1:
            note += f"; resolution change M{Ms[-1]}-M{Ms[0]} = {d - delta(tilted[D][Ms[0]]):.3e}"
        note += f"; Delta-series = {d - ser[D]:.3e}"
        rows.append(dict(D=D, side="below", M=Ms[-1], Delta=d, sigma_R=R, sigma_C=max(R, 0.01 * diff), sigma_S=max(R, diff),
                         Delta_series=ser[D], source=top["source"], notes=note))
    return rows


def above_rows(path):
    rows = []
    for r in read(path):
        if r["best"] != "1" or float(r["D"]) > 3.7001:
            continue
        ch = r["change_from_lower_M"]
        R = max(abs(float(ch)) if ch else 0.0, FLOOR)
        rows.append(dict(D=float(r["D"]), side="above", M=int(r["M"]), Delta=float(r["Delta_hi"]) + float(r["Delta_lo"]),
                         sigma_R=R, sigma_C=R, sigma_S=R, Delta_series="", source=f"hp/data/delta_dd_lowD.csv row best M{r['M']}",
                         notes=f"change_from_lower_M={ch}"))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sprite", required=True)
    ap.add_argument("--series", required=True)
    ap.add_argument("--pred", required=True)
    ap.add_argument("--tilted", default=os.path.join(ROOT, "hp", "data", "delta_tilted_lowD.csv"))
    ap.add_argument("--dd", default=os.path.join(ROOT, "hp", "data", "delta_dd_lowD.csv"))
    ap.add_argument("--mode", choices=["sprite", "added", "current"], required=True)
    ap.add_argument("--mutate", choices=["none", "series"], default="none")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    sp = read(a.sprite)
    tilt = tilted_rows(a.tilted)
    Ds = sorted(set(tilt) | {float(r["D"]) for r in sp if r["side"] == "below"})
    ser = series_at(a.series, a.pred, Ds, a.mutate == "series")
    # the series must reproduce the report's Delta_series column
    bad = [(r["D"], float(r["Delta_series"]), ser[float(r["D"])]) for r in sp if r["side"] == "below" and r["Delta_series"]
           and abs(float(r["Delta_series"]) - ser[float(r["D"])]) > 1e-11]
    if bad:
        raise SystemExit(f"series disagrees with the report's Delta_series at {bad}")
    if a.mode == "sprite":
        rows = [dict(r) for r in sp]
    elif a.mode == "added":
        have = {float(r["D"]) for r in sp if r["side"] == "below"}
        rows = [dict(r) for r in sp] + below_rows(tilt, ser, only={D for D in tilt if D not in have})
        # a D the report had at one M and the table has at a higher one: not in this mode (the report's row stays)
    else:
        rows = above_rows(a.dd) + below_rows(tilt, ser)
        # the report's below rows with no tilted-table partner stay out: every D of the tilted table is in
    rows.sort(key=lambda r: float(r["D"]))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    n_below = sum(r["side"] == "below" for r in rows)
    print(f"{a.mode}: {len(rows)} rows ({n_below} below), D {rows[0]['D']} to {rows[-1]['D']}, {a.out}")


if __name__ == "__main__":
    main()
