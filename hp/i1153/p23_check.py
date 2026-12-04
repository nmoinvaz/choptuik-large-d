#!/usr/bin/env python3
"""#1153 pilot steps P2 and P3: the acceptance table from the four results of pilot.py at D 3.0430 and 3.0425
(notes/LOW_D_CONTINUE.md section 4, and the criteria comment on the issue).

    python3 p23_check.py DIR SERIES.csv OVAL.csv [--selftest [--mutate=bar]]

DIR holds pilot_D3.0430_M320.json, _M384, pilot_D3.0425_M320.json, _M384. SERIES.csv is I1153-mac/p3/pilot_predictions.csv
(its M512 rows are the series' values), OVAL.csv is I1153-mac/oval.csv. Bars, written before the runs, at every D and M:
  P2  the solve converged (the floor rule or tol);
      the tilt's margin min(c - x + omega x_theta) stays positive at every state of the solve;
      min(c - x) of the converged state is negative (the state is below the closing).
  P3  |Delta - series| <= 1e-8 (M 320 and M 384 each; the series' own spread over M 512, 384p and 320 is 2e-10).
Reported, not bars: |Delta(384) - Delta(320)| at each D (the x chart's is 1.0e-10 above the closing), the converged state's
<c - x>_theta, min(c - x) against oval.csv's gap_line, the converged state's own plan against the steps used.
Exit 0 when every bar passes. --selftest feeds planted results (a pass, and each bar broken once) to the same function;
--mutate=bar widens the series bar to 1, and the selftest then exits 1.
"""
import csv
import json
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
BAR = Decimal("1e-8")
DS = (("3.0430", "3.043"), ("3.0425", "3.0425"))
MS = (320, 384)


def bars(r, series, bar=BAR):
    """the bars of one result r against the series' value (a Decimal); each row (name, got, want, ok)"""
    err = abs(Decimal(r["Delta_str"]) - series)
    return [("converged", r["reason"], "floor or tol", bool(r["converged"])),
            ("margin positive at every state", r["margin_min"], "> 0", r["margin_min"] is not None and r["margin_min"] > 0),
            ("min(c - x) negative at the end", r["final"]["gap_min"], "< 0",
             r["final"]["gap_min"] is not None and r["final"]["gap_min"] < 0),
            ("|Delta - series|", err, bar, err <= bar)]


def series_of(path):
    with open(path) as f:
        return {r["D"]: Decimal(r["Delta"]) for r in csv.DictReader(f) if r["series"] == "M512"}


def oval_of(path):
    with open(path) as f:
        return {r["D"]: float(r["gap_line"]) for r in csv.DictReader(f)}


def report(res, series, oval, bar=BAR):
    ok = True
    for (dn, ds) in DS:
        print(f"D {dn}  (series {series[ds]})")
        for M in MS:
            r = res[(dn, M)]
            for name, got, want, good in bars(r, series[ds], bar):
                ok &= good
                g = f"{got:.3e}" if isinstance(got, (float, Decimal)) else str(got)
                w = f"{want:.1e}" if isinstance(want, Decimal) else want
                print(f"  {'pass' if good else 'FAIL'}  M {M}  {name}: {g} (bar {w})")
        d = abs(Decimal(res[(dn, 384)]["Delta_str"]) - Decimal(res[(dn, 320)]["Delta_str"]))
        print(f"  info  |Delta(384) - Delta(320)|: {d:.3e} (the x chart's above the closing: 1.0e-10)")
        for M in MS:
            r = res[(dn, M)]
            f = r["final"]
            fm = lambda v, spec: "-" if v is None else format(v, spec)  # noqa: E731
            print(f"  info  M {M}: <c-x> {fm(f['mean_min'], '.6f')}, min(c-x) {fm(f['gap_min'], '.4e')} (oval.csv "
                  f"{oval.get(ds, float('nan')):.3e}), margin {fm(r['margin_min'], '.3e')}, tilted steps {r['steps_tilted']} "
                  f"(own plan {r['own_plan_steps']})")
    return ok


def selftest(mutate):
    bar = Decimal(1) if mutate == "bar" else BAR
    series = Decimal("2.430367360516")
    good = dict(Delta_str="2.4303673605", converged=True, reason="floor", margin_min=1.1e-3, final=dict(gap_min=-7e-6))
    cases = [("planted pass", good, True),
             ("not converged", dict(good, converged=False, reason="stall"), False),
             ("margin negative", dict(good, margin_min=-1e-5), False),
             ("not below the closing", dict(good, final=dict(gap_min=1e-6)), False),
             ("off the series", dict(good, Delta_str="2.4303674"), False)]
    ok = True
    for name, r, want in cases:
        got = all(row[3] for row in bars(r, series, bar))
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: accepted {got}, expected {want}")
    return ok


def main():
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")) else 1)
    d, csvp, ovalp = sys.argv[1:4]
    res = {(dn, M): json.load(open(os.path.join(d, f"pilot_D{dn}_M{M}.json"))) for dn, _ in DS for M in MS}
    sys.exit(0 if report(res, series_of(csvp), oval_of(ovalp)) else 1)


if __name__ == "__main__":
    main()
