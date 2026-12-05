"""The err of the continuation double-double rows of hp/data/delta_all.csv (#1106's proposal, notes/ERR_SCATTER.md; #1178 M4),
read by export_dd.py and checked by hp/err_scatter.py.

A continuation row's err is the resolution and freezing checks' size (err_kind "check"; between D 35.353 and 40.02, where the
freezing cut exceeds the checks, the step envelope CUT_STEPS, err_kind "check envelope"). Where the row's own unconverged
error, the first-order Delta change of one more Newton step (dDelta_est), exceeds that, it is the checks' size plus
|dDelta_est| (err_kind "unconverged"): the rows solved before the freezing (up6, D 26.9-35.2) carry up to 9e-15 of it and
the checks' 1e-16 does not cover it.
"""

# README "Accuracy": tau resolution (D = 7-17, 40) and freezing (40-60), not computed at each D
CHECK_BELOW_35, CHECK_FROM_35 = 1e-16, 2e-15
# The freezing cut c13 = Delta(kfreeze 13) - Delta(no cut) measured at D 36.0732, 38.0204, 39.0019, 40.0201 (hp/freezing_cut_dd.py, #1192):
# -5.31e-15, -3.09e-15, -2.26e-15, -1.56e-15. Each step covers the larger |c13| at its ends, rounded up to one figure; the first lies below
# the lowest node and extrapolates (-6.5e-15 at D 35.353). The envelope assumes the cut is monotone between nodes.
CUT_STEPS = ((35.353229, 7e-15, "check envelope extrapolated"),
             (36.073229, 6e-15, "check envelope"),
             (38.020417, 4e-15, "check envelope"),
             (39.001863, 3e-15, "check envelope"),
             (40.020065, CHECK_FROM_35, "check"))


def check_term(D):
    """(err_kind, size) of the checks at D"""
    for lo, size, kind in reversed(CUT_STEPS):
        if round(D, 6) >= lo:
            return kind, size
    return "check", check_size(D)


def check_size(D):
    return CHECK_BELOW_35 if D < 35 else CHECK_FROM_35


def _est(est):
    return abs(float(est)) if est not in ("", None) else 0.0


def dd_err_max(D, est):
    """the rule of the amendment (U3): the larger of the checks' size and |est|, as (err string, err_kind)"""
    (kind, c), e = check_term(D), _est(est)
    return (format(e, ".1e"), "unconverged") if e > c else (format(c, ".0e"), kind)


def dd_err(D, est):
    """the proposed rule, after P4: where |est| exceeds the checks' size the row is unconverged and its err is the checks'
    size plus |est|, so that it also covers the noise of est itself; other rows keep the checks' size. est is read as
    the CSV prints it (two digits, or "" where the run recorded none), so that a rebuild from the CSV agrees"""
    (kind, c), e = check_term(D), _est(est)
    return (format(c + e, ".1e"), "unconverged") if e > c else (format(c, ".0e"), kind)
