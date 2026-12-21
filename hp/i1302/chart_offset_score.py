#!/usr/bin/env python3
"""#1302 stage 2's control C failed: Delta(U320) - Delta(W56) = +3.38e-8 at M 320, where W56 is the walk's chart and U320
the same state on rechart.py's smooth chart (bar 1e-8). U320's state reads |F| 1.04e-26 on its stored plan and on a
fresh one (raw I1302-dh610/diag_c), so the step plan is not the cause. This scores the M 384 test of what is left: is
the offset truncation error of the uniform grid, which depends on the chart and shrinks with M, or does the chart change
the solution?

    python3 i1302/chart_offset_score.py --u320 U320.json --u384 U384.json [--a320 A320.json] [--csv OUT.csv]
    python3 i1302/chart_offset_score.py --selftest [--mutate=rule]

U384 is U320's converged state put on M 384 by i1153/resample_tilted.py (same chart, gates R1-R4) and solved by
i1153/pilot.py with stage 2's flags. d320 = Delta(U320) - Delta(W56, M 320) and d384 = Delta(U384) - Delta(B384), with
W56 and B384 (state 5) read as stage2_score.py reads them. Bars, written before the U384 solve ran (the rules of
I1153-dh610/m384/README.md for W19's chart offset):
  B1          U384 converged (pilot.py's converged, max|F| <= 1e-20); a solve that did not is NOT SCORED
  TRUNCATION  |d384| <= 0.5 |d320|, and each chart's change from M 320 to 384 is at least |d320|
  CHART       |d384 - d320| <= 0.1 |d320|
  BETWEEN     anything else (then M 256 on the smooth chart gives the ratio)
With --a320, the truncation forecast d320 (Delta(B384) - Delta(A320)) / (Delta(W56) - Delta(A320)) is printed as
information: it assumes A320 is the limit of both charts. --selftest scores planted offsets against their written
verdicts; --mutate=rule swaps the TRUNCATION and CHART tests, and the selftest must then fail.
"""
import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from stage2_score import DPS, mp, refs  # noqa: E402

MUTATE = ""


def verdict(u320, u384, w56, b384):
    """(verdict, [(name, ok, detail)]); u320 and u384 are records (converged, F, Delta_str), w56 and b384 mpf"""
    out = []
    b1 = bool(u384["converged"]) and u384["F"] <= 1e-20
    out.append(("B1", b1, f"U384 converged {u384['converged']} |F| {u384['F']:.2e}"))
    du3, du4 = mp.mpf(u320["Delta_str"]), mp.mpf(u384["Delta_str"])
    d320, d384 = du3 - w56, du4 - b384
    trunc = abs(d384) <= abs(d320) / 2 and abs(du4 - du3) >= abs(d320) and abs(b384 - w56) >= abs(d320)
    chart = abs(d384 - d320) <= abs(d320) / 10
    if MUTATE == "rule":
        trunc, chart = chart, trunc
    out.append(("TRUNCATION", trunc, f"d384 = {mp.nstr(d384, 4)}, d320 = {mp.nstr(d320, 4)}, |d384/d320| = "
                f"{mp.nstr(abs(d384 / d320), 4)} (bar 0.5); M changes {mp.nstr(du4 - du3, 4)} (smooth), "
                f"{mp.nstr(b384 - w56, 4)} (walk)"))
    out.append(("CHART", chart, f"|d384 - d320| = {mp.nstr(abs(d384 - d320), 4)} (bar {mp.nstr(abs(d320) / 10, 4)})"))
    if not b1:
        return "NOT SCORED", out
    if trunc and not chart:
        return "TRUNCATION", out
    if chart and not trunc:
        return "CHART", out
    return "BETWEEN", out


def selftest():
    w56, c = mp.mpf("2.0509607420347057975601610797"), mp.mpf("-7.6037087436e-6")
    b384, d320 = w56 + c, mp.mpf("3.383e-8")
    rec = lambda d, conv=True, F=1e-25: dict(converged=conv, F=F, Delta_str=mp.nstr(d, 40))  # noqa: E731
    u320 = rec(w56 + d320)
    cases = [("shrinks like the M error", rec(b384 + mp.mpf("0.138") * d320), "TRUNCATION"),
             ("stays", rec(b384 + mp.mpf("0.97") * d320), "CHART"),
             ("halfway", rec(b384 + mp.mpf("0.7") * d320), "BETWEEN"),
             ("not converged", rec(b384, conv=False, F=4e-12), "NOT SCORED")]
    ok = True
    for name, u384, want in cases:
        got, _ = verdict(u320, u384, w56, b384)
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} planted {name}: {got} (want {want})")
    print("selftest", "passed" if ok else "FAILED", f"(mutate {MUTATE or 'none'})")
    return 0 if ok else 1


def main():
    global MUTATE
    mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("--u320")
    ap.add_argument("--u384")
    ap.add_argument("--a320", default="")
    ap.add_argument("--csv", default="", help="write each record's offset from its chart's reference and the verdict")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default="", choices=["", "rule"])
    a = ap.parse_args()
    MUTATE = a.mutate
    if a.selftest:
        sys.exit(selftest())
    recs = {}
    for name, path in (("U320", a.u320), ("U384", a.u384)):
        with open(path) as f:
            recs[name] = json.load(f)
    w56, _, b384 = refs()
    v, bars = verdict(recs["U320"], recs["U384"], w56, b384)
    for name, r in recs.items():
        print(f"{name}: converged {r['converged']} ({r['reason']}), |F| {r['F']:.2e}, Delta {mp.nstr(mp.mpf(r['Delta_str']), 22)}"
              f" ({os.path.basename(a.u320 if name == 'U320' else a.u384)})")
    if a.a320:
        with open(a.a320) as f:
            lim = mp.mpf(json.load(f)["Delta_str"])
        d320 = mp.mpf(recs["U320"]["Delta_str"]) - w56
        print(f"forecast if truncation (A320 as the limit): d384 ~ {mp.nstr(d320 * (b384 - lim) / (w56 - lim), 4)}")
    for n, ok, detail in bars:
        print(f"{'ok  ' if ok else 'no  '} {n}: {detail}")
    print("verdict", v)
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["case", "M", "converged", "F", "Delta", "reference", "offset", "record", "verdict"])
            for name, ref, rv in (("U320", "W56 (walk chart, M 320)", w56), ("U384", "B384 state 5 (walk chart, M 384)", b384)):
                r = recs[name]
                d = mp.mpf(r["Delta_str"])
                w.writerow([name, r["M"], r["converged"], f"{r['F']:.3e}", mp.nstr(d, 30), ref, mp.nstr(d - rv, 6),
                            os.path.basename(a.u320 if name == "U320" else a.u384), v])
    sys.exit(0 if v in ("TRUNCATION", "CHART", "BETWEEN") else 1)


if __name__ == "__main__":
    main()
