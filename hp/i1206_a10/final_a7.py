#!/usr/bin/env python3
"""#1206 Amendment 7: the final fit (every row, the seven formerly excluded direct rows included) through formula_cut_refit.main,
with H_d assigned by the registered list (scan_lib) and the data at DATA_COMMIT.

    HP_DIR=<main checkout>/hp python3 final_a7.py --tilted ../step1/tilted_points_a7.csv --data-commit b540c8c9e --ns -18.2 --K 48 --out FILE
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))     # -I drops the script's directory
import scan_lib as S  # noqa: E402

R = S.R
_load = R.load_rows


def load_rows_all(*a, **k):
    rows = _load(*a, **k)
    n = 0
    for r in rows:
        if r.role == "excl":
            r.role = "fit"
            n += 1
    assert n == len(R.EXCLUDED) == 7, n
    R.EXCLUDED = ()                                  # none is excluded now; the JSON's excluded_direct_D reads this
    return rows


R.load_rows = load_rows_all
out = sys.argv[sys.argv.index("--out") + 1]
R.main()
j = json.load(open(out))
j.update(amendment="#1206 Amendment 7 (all rows; H_d by the registered list)",
         produced_by=j["produced_by"] + "; through raw I1206-mac/scripts/final_a7.py",
         command="HP_DIR=<main>/hp python3 final_a7.py " + " ".join(sys.argv[1:]))
json.dump(j, open(out, "w"), indent=1)
