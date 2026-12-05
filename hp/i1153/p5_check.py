#!/usr/bin/env python3
"""#1153 step 3: the acceptance table of the tilted solves at one D below 3.0425 (3.03, then 3.02).

    python3 p5_check.py D --m320 RESULT.json --m384 RESULT.json SERIES.csv OVAL.csv [--selftest [--mutate=bar]]

RESULT.json are pilot.py results, the final state of each M (the solve itself, or its last --replan run when the plan had to
close). SERIES.csv is I1153-mac/p3/pilot_predictions.csv, OVAL.csv is I1153-mac/oval.csv. Bars, written on the issue before the
runs, at every M unless noted:
  1  the solve converged (the floor rule or tol);
  2  the tilt's margin min(c - x + omega x_theta) stays positive at every state of the solve;
  3  min(c - x) of the end state is negative (the state is below the closing);
  4  |Delta - series| <= 3 x the series' tail estimate (M512 row, kmax 8); the solver's M error is 1e-10;
  5  plan closure: the end state's own plan has no more tilted steps than the plan it was solved on;
  6  |Delta(384) - Delta(320)| <= 1e-9 (1.0e-10 and 1.2e-10 at D 3.0430 and 3.0425).
Reported, not bars: the start |F|, Newton steps, wall, Delta against the series' M-matched rows (M320 and M384p, kmax 7, whose
truncation differs from the M512 row's), min(c - x) against oval.csv's gap_line, <c - x>_theta, the margin least.
Exit 0 when every bar passes. --selftest feeds planted results (a pass, and each bar broken once) to the same function;
--mutate=bar widens the series bar and the M bar to 1, and the selftest then exits 1.
"""
import contextlib
import csv
import io
import json
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
TAIL_FACTOR = Decimal(3)
M_BAR = Decimal("1e-9")


def series_rows(path, D):
    """{series name: (Delta, tail_est)} at D (the rows of pilot_predictions.csv)"""
    with open(path) as f:
        return {r["series"]: (Decimal(r["Delta"]), Decimal(r["tail_est"])) for r in csv.DictReader(f) if r["D"] == D}


def gap_line(path, D):
    with open(path) as f:
        return next((float(r["gap_line"]) for r in csv.DictReader(f) if r["D"] == D), None)


def bars(r, ser, series_bar):
    """the bars 1 to 5 of one result r against the series' M512 value ser (a Decimal); each row (name, got, want, ok)"""
    err = abs(Decimal(r["Delta_str"]) - ser)
    own, used = r["own_plan_steps"], r["steps_tilted"]
    return [("1 converged", r["reason"], "floor or tol", bool(r["converged"])),
            ("2 margin positive at every state", r["margin_min"], "> 0", r["margin_min"] is not None and r["margin_min"] > 0),
            ("3 min(c - x) negative at the end", r["final"]["gap_min"], "< 0",
             r["final"]["gap_min"] is not None and r["final"]["gap_min"] < 0),
            ("4 |Delta - series M512|", err, series_bar, err <= series_bar),
            ("5 own plan steps <= steps used", own, used, own is not None and own <= used)]


def report(D, res, rows, oval, m_bar=M_BAR, series_bar=None):
    """res {M: result}; rows the series rows at D; oval the gap_line at D (or None)"""
    ok = True
    ser, tail = rows["M512"]
    series_bar = TAIL_FACTOR * tail if series_bar is None else series_bar
    print(f"D {D}  (series M512 {ser}, tail estimate {tail:.2e}, bar 3 x tail = {series_bar:.2e})")
    for M, r in sorted(res.items()):
        for name, got, want, good in bars(r, ser, series_bar):
            ok &= good
            g = f"{got:.3e}" if isinstance(got, (float, Decimal)) else str(got)
            w = f"{want:.1e}" if isinstance(want, Decimal) else want
            print(f"  {'pass' if good else 'FAIL'}  M {M}  {name}: {g} (bar {w})")
    if 320 in res and 384 in res:
        d = abs(Decimal(res[384]["Delta_str"]) - Decimal(res[320]["Delta_str"]))
        good = d <= m_bar
        ok &= good
        print(f"  {'pass' if good else 'FAIL'}  6 |Delta(384) - Delta(320)|: {d:.3e} (bar {m_bar:.0e})")
    else:
        ok = False
        print("  FAIL  6 |Delta(384) - Delta(320)|: both M are needed")
    fm = lambda v, spec: "-" if v is None else format(v, spec)  # noqa: E731
    for M, r in sorted(res.items()):
        f = r["final"]
        print(f"  info  M {M}: start |F| {r['F_start']:.2e}, {r['steps_taken']} Newton steps, wall {r['wall_s']:.0f} s, <c-x> "
              f"{fm(f['mean_min'], '.6f')}, min(c-x) {fm(f['gap_min'], '.4e')} (oval.csv {fm(oval, '.3e')}), margin least "
              f"{fm(r['margin_min'], '.3e')}, tilted steps {r['steps_tilted']} (own plan {r['own_plan_steps']})")
        for name in ("M320", "M384p"):
            if name in rows and str(M) == name[1:4]:
                print(f"  info  M {M}: Delta - series {name} (kmax 7): {Decimal(r['Delta_str']) - rows[name][0]:.3e}")
    return ok


def selftest(mutate):
    wide = Decimal(1) if mutate == "bar" else None
    rows = {"M512": (Decimal("2.313268307356"), Decimal("5.59e-07"))}
    good = dict(Delta_str="2.31326830736", converged=True, reason="tol", margin_min=5e-4, own_plan_steps=1300, steps_tilted=1409,
                F_start=2.1, steps_taken=9, wall_s=1e4, final=dict(gap_min=-7e-4, mean_min=0.027))
    off = lambda d: dict(good, Delta_str=d)  # noqa: E731
    cases = [("planted pass", {320: good, 384: good}, True),
             ("series 1.7e-6 off", {320: off("2.31326999"), 384: off("2.31326999")}, False),
             ("series 1.0e-6 off", {320: off("2.31326931"), 384: off("2.31326931")}, True),
             ("not converged", {320: dict(good, converged=False, reason="stall"), 384: good}, False),
             ("margin negative", {320: good, 384: dict(good, margin_min=-1e-5)}, False),
             ("not below the closing", {320: dict(good, final=dict(gap_min=1e-6, mean_min=0.027)), 384: good}, False),
             ("own plan above the steps used", {320: dict(good, own_plan_steps=1500), 384: good}, False),
             ("M difference 2e-9", {320: good, 384: off("2.313268309356")}, False),
             ("one M missing", {320: good}, False)]
    ok = True
    for name, res, want in cases:
        with contextlib.redirect_stdout(io.StringIO()):
            got = report("3.03", res, rows, -7.47e-4, m_bar=wide or M_BAR, series_bar=wide)
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: accepted {got}, expected {want}")
    return ok


def main():
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")) else 1)
    args = sys.argv[1:]
    paths = {}
    for k in ("--m320", "--m384"):
        if k in args:
            i = args.index(k)
            paths[int(k[3:])] = args[i + 1]
            del args[i:i + 2]
    D, csvp, ovalp = args[:3]
    res = {M: json.load(open(p)) for M, p in paths.items()}
    sys.exit(0 if report(D, res, series_rows(csvp, D), gap_line(ovalp, D)) else 1)


if __name__ == "__main__":
    main()
