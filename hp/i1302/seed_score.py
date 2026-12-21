#!/usr/bin/env python3
"""#1302 stage 3's seed: W66 on the stretched grid at M' 256, 320 and 384, and the M error of the walk's M' 320.

    python3 i1302/seed_score.py --a256 J --a320 J --a384 J [--uniform J] [--csv PATH]
    python3 i1302/seed_score.py --selftest [--mutate tail|bar]

The three records are pilot.py's JSON of the three solves of one point (same D, map, chart). With d1 = Delta(320) -
Delta(256) and d2 = Delta(384) - Delta(320) (decimal strings, 50 digits), the ratio r = d2 / d1 is the M error's fall
per 64 harmonics if it is B exp(-a M'): then a = -ln(r) / 64, Delta_inf - Delta(320) = d2 / (1 - r) and Delta_inf =
Delta(384) + d2 r / (1 - r) (Aitken's extrapolation through three M). These are estimates, not bounds: they hold only if
the exponential form does.

Verdicts (bars written before the seed ran, raw I1302-dh610/stage3/README.md):
  S1  each record converged, |F| <= 1e-20 (stage 2's B1)
  S2  PASS 0 < r <= 0.1; FLOOR |d2| <= 1e-15 (the change is too small to fit: the M' 320 error is quoted as |d2|);
      WATCH 0.1 < r < 0.5; FAIL otherwise (no fall, or a sign change above the floor)
--uniform J adds the uniform grid's Delta at the same D (the walk's M 320), reported only. Exit 0 for PASS or FLOOR.

--selftest plants Delta(M) = Delta_inf + B exp(-a M) at the three M and must recover Delta_inf within 1e-40 and a within
1e-30, with verdict PASS. Controls, each must exit 1: --mutate tail (Delta_inf taken as Delta(384), the tail dropped:
the planted Delta_inf is missed), bar (S2's PASS bar 1e-9: the planted r 1.5e-3 is no longer a PASS).
"""
import argparse
import csv
import json
import os
import sys

from mpmath import mp

DPS = 50  # set in main(), so that an import leaves the caller's precision alone
MUTATE = ""
COLS = ["D", "M", "Delta", "F", "converged", "reason", "steps", "wall_s", "record"]


def fit(d256, d320, d384):
    """(r, a, e320, dinf): the ratio, the rate per harmonic, Delta_inf - Delta(320) and Delta_inf, as mpf"""
    d1, d2 = d320 - d256, d384 - d320
    r = d2 / d1
    a = -mp.log(r) / 64 if r > 0 else mp.nan
    if MUTATE == "tail":
        return r, a, d384 - d320, d384
    return r, a, d2 / (1 - r), d384 + d2 * r / (1 - r)


def verdict(recs):
    """(verdict, rows): recs maps M to a record (converged, F, Delta_str)"""
    rows = []
    s1 = all(recs[m]["converged"] and recs[m]["F"] <= 1e-20 for m in (256, 320, 384))
    rows.append(("S1", s1, ", ".join(f"M' {m} converged {recs[m]['converged']} |F| {recs[m]['F']:.2e}" for m in (256, 320, 384))))
    d = {m: mp.mpf(recs[m]["Delta_str"]) for m in (256, 320, 384)}
    r, a, e320, dinf = fit(d[256], d[320], d[384])
    d1, d2 = d[320] - d[256], d[384] - d[320]
    pass_bar = mp.mpf("1e-9") if MUTATE == "bar" else mp.mpf("0.1")
    if abs(d2) <= mp.mpf("1e-15"):
        s2 = "FLOOR"
    elif 0 < r <= pass_bar:
        s2 = "PASS"
    elif pass_bar < r < mp.mpf("0.5"):
        s2 = "WATCH"
    else:
        s2 = "FAIL"
    rows.append(("S2", s2 in ("PASS", "FLOOR"), f"{s2}: d1 {mp.nstr(d1, 6)}, d2 {mp.nstr(d2, 6)}, r {mp.nstr(r, 6)}, "
                 f"a {mp.nstr(a, 6)} per harmonic"))
    est = dict(d1=d1, d2=d2, r=r, a=a, e320=e320 if s2 == "PASS" else abs(d2), dinf=dinf if s2 == "PASS" else d[384])
    ok = s1 and s2 in ("PASS", "FLOOR")
    return ("PASS" if ok and s2 == "PASS" else s2 if s1 else "FAIL"), ok, rows, est


def selftest():
    dinf, B, a = mp.mpf("2.0458147228188355012345678901234567890123"), mp.mpf("0.5"), mp.mpf("0.101")
    recs = {m: dict(converged=True, F=1e-27, Delta_str=mp.nstr(dinf + B * mp.exp(-a * m), 50)) for m in (256, 320, 384)}
    v, ok, rows, est = verdict(recs)
    for name, good, detail in rows:
        print(f"{'ok  ' if good else 'FAIL'} {name}: {detail}")
    e_inf, e_a = abs(est["dinf"] - dinf), abs(est["a"] - a)
    good = ok and v == "PASS" and e_inf <= mp.mpf("1e-40") and e_a <= mp.mpf("1e-30")
    print(f"{'ok  ' if good else 'FAIL'} planted: Delta_inf off by {mp.nstr(e_inf, 3)} (bar 1e-40), a off by {mp.nstr(e_a, 3)} "
          f"(bar 1e-30), verdict {v}")
    print("selftest", "passed" if good else "FAILED", f"(mutate {MUTATE or 'none'})")
    return 0 if good else 1


def main():
    global MUTATE
    mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("--a256")
    ap.add_argument("--a320")
    ap.add_argument("--a384")
    ap.add_argument("--uniform", default="")
    ap.add_argument("--csv", default="")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default="", choices=["", "tail", "bar"])
    a = ap.parse_args()
    MUTATE = a.mutate
    if a.selftest:
        return selftest()
    paths = {256: a.a256, 320: a.a320, 384: a.a384}
    recs = {m: json.load(open(p)) for m, p in paths.items()}
    if len({round(r["D"], 12) for r in recs.values()}) != 1 or len({json.dumps(r.get("map")) for r in recs.values()}) != 1:
        raise SystemExit("the three records are not one point on one map")
    v, ok, rows, est = verdict(recs)
    for name, good, detail in rows:
        print(f"{'ok  ' if good else 'FAIL'} {name}: {detail}")
    D = recs[320]["D"]
    print(f"estimate (not a bound): Delta_inf {mp.nstr(est['dinf'], 25)}, Delta_inf - Delta(320) {mp.nstr(est['e320'], 6)}")
    if a.uniform:
        u = json.load(open(a.uniform))
        du = mp.mpf(recs[320]["Delta_str"]) - mp.mpf(u["Delta_str"])
        print(f"reported: Delta(stretched 320) - Delta(uniform 320) = {mp.nstr(du, 6)} at D {D}")
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(COLS)
            for m in (256, 320, 384):
                r = recs[m]
                w.writerow([repr(r["D"]), m, r["Delta_str"], repr(r["F"]), r["converged"], r["reason"], r["steps_taken"],
                            r["wall_s"], os.path.basename(paths[m])])
        print(f"wrote {a.csv}")
    print(f"seed {v}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
