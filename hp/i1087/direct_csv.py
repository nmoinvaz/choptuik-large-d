#!/usr/bin/env python3
"""#1087: the three full solves' numbers as CSVs, from the raw folder's files.

    cd hp && python3 i1087/direct_csv.py RAW/I1087-mm5 [--out DIR]

Writes (default DIR = RAW/I1087-mm5):
  delta_direct.csv  one row per D: Delta (40 digits), the ladder fit's prediction and bar E, Delta - prediction, the record's
                    error terms (err_resid, err_tail, err_xcheck_M, err_sum), the final od |F|, the k* stage's gain, |F| at
                    h15's release and rc, the record's state blob
  sv.csv            one row per D and kfreeze (sv.py's rows from D<D>/sv/sv.csv and sv_kf3.csv): Delta's gain, the pivots, the
                    4 weakest sigma with their Delta shares and dominant p1 harmonics, converged
Missing sv files are skipped. Every number is read from a file; none is typed here.
"""
import csv
import json
import os
import re
import sys

import mpmath as mp

DS = [("263", "263.0"), ("265.08", "265.08"), ("267", "267.0")]


def last_json(path):
    return [json.loads(line) for line in open(path) if line.strip()][-1]


def main(argv):
    mp.mp.dps = 50
    raw = argv[0]
    out = argv[argv.index("--out") + 1] if "--out" in argv else raw
    pred = {r["D"]: (mp.mpf(r["Delta_pred"]), r["E"]) for r in csv.DictReader(open(os.path.join(raw, "predict", "predict.csv")))}
    rows, svrows = [], []
    for d, k in DS:
        P = os.path.join(raw, f"D{d}")
        r = last_json(os.path.join(P, "record.jsonl"))
        ks = json.load(open(os.path.join(P, "kstar", "kstar.json")))
        rc = re.findall(r"kstar rc (\d+)", open(os.path.join(P, "run.log")).read())
        p, E = pred[k]
        rows.append(dict(D=d, Delta=r["Delta"], Delta_pred=mp.nstr(p, 40), E=E, diff=mp.nstr(mp.mpf(r["Delta"]) - p, 6),
                         err_resid=r["err_resid"], err_tail=r["err_tail"], err_xcheck_M=r["err_xcheck_M"], err_sum=r["err_sum"],
                         F_final_od=r["F_check"], M=r["M"], ks=r["ks"], kc=r["kc"], kstar=r["kstar"], kstar_gain=ks["gain"],
                         kstar_F_before=ks["F_before"], kstar_reconv=ks["reconv"], kstar_shift=ks.get("shift", ""),
                         kstar_rc=rc[-1] if rc else "", state_blob=r["state_blob"]))
        for name in ("sv.csv", "sv_kf3.csv"):
            f = os.path.join(P, "sv", name)
            if os.path.exists(f):
                for s in csv.DictReader(open(f)):
                    svrows.append({"D_point": d, **s})
    for name, rr in (("delta_direct.csv", rows), ("sv.csv", svrows)):
        if rr:
            fields = list(dict.fromkeys(k for x in rr for k in x))
            with open(os.path.join(out, name), "w", newline="") as fh:
                wr = csv.DictWriter(fh, fieldnames=fields)
                wr.writeheader()
                wr.writerows(rr)
            print(f"{name}: {len(rr)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
