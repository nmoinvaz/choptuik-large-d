"""The err of the continuation double-double rows of hp/data/delta_all.csv (#1106's proposal, notes/ERR_SCATTER.md; #1178 M4),
read by export_dd.py and checked by hp/err_scatter.py.

A continuation row's err is the resolution and freezing checks' size (err_kind "check"). Where the row's own unconverged
error, the first-order Delta change of one more Newton step (dDelta_est), exceeds that, it is the checks' size plus
|dDelta_est| (err_kind "unconverged"): the rows solved before the freezing (up6, D 26.9-35.2) carry up to 9e-15 of it and
the checks' 1e-16 does not cover it.
"""

# README "Accuracy": tau resolution (D = 7-17, 40) and freezing (40-60), not computed at each D
CHECK_BELOW_35, CHECK_FROM_35 = 1e-16, 2e-15


def check_size(D):
    return CHECK_BELOW_35 if D < 35 else CHECK_FROM_35


def _est(est):
    return abs(float(est)) if est not in ("", None) else 0.0


def dd_err_max(D, est):
    """the rule of the amendment (U3): the larger of the checks' size and |est|, as (err string, err_kind)"""
    c, e = check_size(D), _est(est)
    return (format(e, ".1e"), "unconverged") if e > c else (format(c, ".0e"), "check")


def dd_err(D, est):
    """the proposed rule, after P4: where |est| exceeds the checks' size the row is unconverged and its err is the checks'
    size plus |est|, so that it also covers the noise of est itself; other rows keep the checks' size. est is read as
    the CSV prints it (two digits, or "" where the run recorded none), so that a rebuild from the CSV agrees"""
    c, e = check_size(D), _est(est)
    return (format(c + e, ".1e"), "unconverged") if e > c else (format(c, ".0e"), "check")
