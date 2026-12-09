#!/usr/bin/env python3
"""Tables for the verdict-flip controls of #1201 (criteria: raw I1201-mm5/controls2/CRITERIA.md B).

    make_control_tables.py TABLE REAL_C_JSON OUTDIR --truth P|finite --seed N

For each window w, a table of the rows with eps <= w whose Delta is the window's best fit of the class (from the pipeline's own
real_C.json) at the row's eps, plus sigma_C * z (numpy default_rng(1000 seed + window index)).  The sigma columns stay the real
row's.  Writes OUTDIR/table_<w>.csv.
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import part2  # noqa: E402

W = ("0.05", "0.1", "0.2", "0.4", "0.7")


def truth_rec(best, kind):
    if kind == "P":
        return best["P"]
    return min((best[f] for f in ("F", "Q", "L") if f in best), key=lambda r: r["loo"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table")
    ap.add_argument("real_c")
    ap.add_argument("outdir")
    ap.add_argument("--truth", required=True, choices=("P", "finite"))
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--noise", default="C", help="sigma column that scales the noise (control: C)")
    a = ap.parse_args()
    real = json.load(open(a.real_c))
    rows = list(csv.DictReader(open(a.table)))
    os.makedirs(a.outdir, exist_ok=True)
    info = {}
    for iw, w in enumerate(W):
        wf = float(w)
        sel = sorted((r for r in rows if float(r["D"]) - 3.0 <= wf + 1e-12), key=lambda r: float(r["D"]))
        eps = np.array([float(r["D"]) - 3.0 for r in sel])
        rec = truth_rec(real[w]["best"], a.truth)
        yt = part2.predict(rec, eps, wf)
        z = np.random.default_rng(1000 * a.seed + iw).standard_normal(len(eps))
        sg = np.array([float(r["sigma_" + a.noise]) for r in sel])
        y = yt + sg * z
        out = []
        for r, v in zip(sel, y):
            r = dict(r)
            r["Delta"] = repr(float(v))
            out.append(r)
        with open(f"{a.outdir}/table_{w}.csv", "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            wr.writerows(out)
        info[w] = dict(n=len(sel), fam=rec["fam"], K=rec["K"], j=rec.get("j"), theta=rec["theta"], truth_loo=rec["loo"],
                       max_dev_from_real=float(np.max(np.abs(y - np.array([float(r["Delta"]) for r in sel])))),
                       noise_rms_over_sigma=float(np.sqrt(np.mean(z ** 2))))
    json.dump(dict(truth=a.truth, seed=a.seed, windows=info), open(f"{a.outdir}/truth.json", "w"), indent=1)
    for w, v in info.items():
        print(w, v)


if __name__ == "__main__":
    main()
