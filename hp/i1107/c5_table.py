#!/usr/bin/env python3
"""Where each C5 solve of #1107 ended (notes/NEG_N.md 2.9), as rows of negn_c5.csv: n, max|F|, Delta, Delta - #1098's
series, C5's bar, the series' last term and coefficient band at that n, the tails, max|F| at the start and the steps
that lowered it, the exit codes from checks.txt and the code id. A run is AMEND:JSONL:TAG:BAR[:CONTROL_TAG], JSONL
relative to QD (raw I1107-dh610/step3/qd). A run stopped before its result record gives its best accepted step.
    python3 c5_table.py QD 15:c5f/c5f_n39.jsonl:c5f_n39:1.3e-6:c5fctl_n39 ... [-o negn_c5.csv]
"""
import argparse
import csv
import json
import os
import re

import mpmath as mp

from series_err import series_err

mp.mp.dps = 40
COLS = ("amend", "run", "n", "e", "start", "F_start", "steps", "maxF", "Delta", "minus_series", "bar", "series_last",
        "series_band", "tail_h", "tail_r", "tail_o", "exit", "control_exit", "code", "raw")


def last_exit(checks, tag):
    """The last outcome of TAG in checks.txt: an exit code, 1 for a recorded FAIL, or 'stopped'."""
    out = ""
    for line in checks:
        m = re.match(r"(\S+) (exit (\d+)|FAIL|stopped)\b", line)
        if m and m.group(1) == tag:
            out = m.group(3) if m.group(3) is not None else ("1" if m.group(2) == "FAIL" else "stopped")
    return out


def run_row(qd, spec, checks, ser):
    amend, path, tag, bar, ctl = (spec.split(":") + [""])[:5]
    recs = [json.loads(x) for x in open(os.path.join(qd, path)) if x.strip()]
    i0 = max(i for i, r in enumerate(recs) if "start" in r)  # the last run in the file
    st, rest = recs[i0], recs[i0 + 1:]
    e = st["e"]
    res = [r["result"] for r in rest if "result" in r]
    if res:
        r = res[-1]
        F, D, tails = r["F"], mp.mpf(r["Delta"]), (r["tail_h"], r.get("tail_r", ""), r["tail_o"])
    else:  # stopped: the best accepted step, else the start
        steps = [r for r in rest if "F1" in r and r["F1"] < r["F"]]
        if steps:
            best = min(steps, key=lambda r: r["F1"])
            F, D = best["F1"], mp.mpf(best["Delta"])
        else:
            F, D = st["F_start"], mp.mpf(st["Delta_start"])
        tails = ("", "", "")
    val, t_last, _, band = series_err(ser, e)
    n_steps = sum(1 for r in rest if "F1" in r and r["F1"] < r["F"])
    return dict(amend=amend, run=tag, n="%.4f" % (1 / e), e=repr(e), start=os.path.basename(st["start"]),
                F_start="%.3e" % st["F_start"], steps=n_steps, maxF="%.3e" % F, Delta=mp.nstr(D, 20),
                minus_series="%.3e" % float(D - val), bar=bar,
                series_last="%.1e" % float(t_last), series_band="%.1e" % float(band),
                tail_h="%.1e" % tails[0] if tails[0] != "" else "", tail_r="%.1e" % tails[1] if tails[1] != "" else "",
                tail_o="%.1e" % tails[2] if tails[2] != "" else "", exit=last_exit(checks, tag),
                control_exit=last_exit(checks, ctl) if ctl else "", code=st["code"],
                raw="I1107-dh610/step3/qd/" + path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("qd")
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--series", default=None, help="#1098's series (default QD/real_D16x.json)")
    ap.add_argument("-o", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "negn_c5.csv"))
    a = ap.parse_args()
    checks = open(os.path.join(a.qd, "checks.txt")).read().splitlines()
    ser = a.series or os.path.join(a.qd, "real_D16x.json")
    rows = [run_row(a.qd, s, checks, ser) for s in a.runs]
    with open(a.o, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(",".join(str(r[c]) for c in COLS))


if __name__ == "__main__":
    main()
