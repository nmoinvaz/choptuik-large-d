"""The err of the quad-double rows and of the continuation double-double rows of hp/data/delta_all.csv (#1106,
notes/ERR_SCATTER.md), shared by export_dd.py, export_delta_all.py and err_scatter.py so that the exporters and the
check read one rule.

qd rows: err is the larger of the kernel gap (delta_qd.csv) and the rows' scatter about a smooth fit, which
hp/err_scatter.py table writes to data/err_scatter.csv (sample "qd"). The scatter is an estimate of the rows' noise,
not a bound.

continuation dd rows (err_kind "check"): err is the larger of the resolution and freezing checks' size and the row's
own unconverged error |dDelta_est|, the first-order Delta change of one more Newton step from its record
(err_kind "unconverged" where that is larger). A row without a record of it keeps the checks' size.
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SCATTER = os.path.join(HERE, "data", "err_scatter.csv")
# README "Accuracy": tau resolution (D = 7-17, 40) and freezing (40-60), not computed at each D
CHECK_BELOW_35, CHECK_FROM_35 = 1e-16, 2e-15


def check_size(D):
    return CHECK_BELOW_35 if D < 35 else CHECK_FROM_35


def dd_err(D, est):
    """(err string, err_kind) of a continuation dd row at D from its dDelta_est as the CSV prints it (two digits, or ""
    where the run recorded none). The estimate is read at the printed digits so that a rebuild from the CSV agrees"""
    c = check_size(D)
    e = abs(float(est)) if est not in ("", None) else 0.0
    if e > c:
        return format(e, ".1e"), "unconverged"
    return format(c, ".0e"), "check"


def scatter(sample="qd"):
    """the scatter (sigma) of a sample of data/err_scatter.csv, as a float"""
    for r in csv.DictReader(open(SCATTER)):
        if r["sample"] == sample:
            return float(r["sigma"])
    raise KeyError(f"{SCATTER}: no sample {sample!r}")
