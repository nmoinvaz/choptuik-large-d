#!/usr/bin/env python3
"""#1302 stage 2: W56 (D 3.00915625) on the smooth chart of rechart.py, solved by i1153/pilot.py on the uniform grid at
M 320 (U320) and on tau_map's stretched grid (arctan, s0 1.94, L 0.42) at M' 256 and 320 (A256, A320), scored against
the walk's M 320 value and B384's M 384 value (state 5, hp/data/m_wall_score.csv).

    python3 i1302/stage2_score.py --u320 REC.json --a256 REC.json --a320 REC.json [--csv data/stretched_w56.csv]
    python3 i1302/stage2_score.py --selftest [--mutate=g1]

Bars, written before any stage 2 solve ran (#1302):
  B1  each solve converged (pilot.py's converged, max|F| <= 1e-20); a solve that did not is not scored
  C   the chart is a change of coordinates: |Delta(U320) - Delta(W56, M 320, the walk's chart)| <= 1e-8 (W19's fresh
      chart moved Delta by 4.5e-9 at M 320, I1153-dh610/m384/README.md)
  G1  the stretched grid resolves W56: |Delta(A320) - Delta(A256)| <= |c| / 10, c = Delta(384) - Delta(320) = -7.6037e-6
      (B384, state 5)
  G2  A320 continues the uniform sequence: Delta(A320) - Delta(B384) lies in [-|c|, +1e-8] (the uniform changes are all
      of one sign, so the limit lies beyond Delta(384) in c's direction and less than |c| from it; +1e-8 allows C)
Verdict: PASS when B1, C, G1 and G2 hold; NOT SCORED when B1 fails; FAIL otherwise, naming the bars. The differences of
each solve from U320 and from B384 are printed as information. Delta is read from each record's Delta_str (a decimal
string, AGENTS.md "Stored D"), the W56 row with hp/dd_parts.py, c from m_wall_score.csv's state 5 row.
--selftest scores planted records (a pass, a G1 miss, a G2 overshoot, a C miss, a B1 failure) against their written
verdicts; --mutate=g1 widens G1 a hundredfold, and the selftest must then fail.
"""
import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HP = os.path.dirname(HERE)
sys.path.insert(0, HP)
sys.path.insert(0, os.path.join(HP, "i1153"))
from mpmath import mp  # noqa: E402

DPS = 50  # set in main(), so that an import leaves the caller's precision alone
MUTATE = ""
COLS = ["case", "grid", "M", "converged", "reason", "F", "Delta", "minus_U320", "minus_B384", "newton_calls", "steps",
        "steps_tilted", "wall_s", "record"]


def refs():
    """Delta(W56, 320, the walk's chart) and c (B384's state 5), as mpf"""
    import m_wall
    d320, _ = m_wall.w56_m320()
    with open(os.path.join(HP, "data", "m_wall_score.csv"), newline="") as f:
        row = next(r for r in csv.DictReader(f) if r["case"] == "B384" and r["record"].startswith("state 5"))
    return mp.mpf(d320), mp.mpf(row["c_obs"]), mp.mpf(row["Delta_384"])


def verdict(u, a256, a320, d320, c, d384):
    """(verdict, [(bar, ok, detail)]) for three records (dicts with converged, F, Delta_str)"""
    out = []
    b1 = all(r["converged"] and r["F"] <= 1e-20 for r in (u, a256, a320))
    out.append(("B1", b1, ", ".join(f"{n} converged {r['converged']} |F| {r['F']:.2e}" for n, r in
                                     (("U320", u), ("A256", a256), ("A320", a320)))))
    du, d2, d3 = (mp.mpf(r["Delta_str"]) for r in (u, a256, a320))
    g1_bar = abs(c) / 10 * (100 if MUTATE == "g1" else 1)
    out.append(("C", abs(du - d320) <= mp.mpf("1e-8"), f"|Delta(U320) - Delta(W56)| = {mp.nstr(abs(du - d320), 4)} (bar 1e-8)"))
    out.append(("G1", abs(d3 - d2) <= g1_bar, f"|Delta(A320) - Delta(A256)| = {mp.nstr(abs(d3 - d2), 4)} (bar "
                f"{mp.nstr(g1_bar, 5)})"))
    g2 = d3 - d384
    out.append(("G2", -abs(c) <= g2 <= mp.mpf("1e-8"), f"Delta(A320) - Delta(B384) = {mp.nstr(g2, 4)} (bar [{mp.nstr(-abs(c), 5)}, 1e-8])"))
    if not b1:
        return "NOT SCORED", out
    bad = [n for n, ok, _ in out if not ok]
    return ("PASS" if not bad else "FAIL (" + ", ".join(bad) + ")"), out


def selftest():
    d320, c = mp.mpf("2.0509607420347057975601610797"), mp.mpf("-7.6037087436e-6")
    d384 = d320 + c
    rec = lambda d, conv=True, F=1e-25: dict(converged=conv, F=F, Delta_str=mp.nstr(d, 40))  # noqa: E731
    lim = d384 - mp.mpf("1.1e-6")
    cases = [("pass", (rec(d320 + mp.mpf("2e-9")), rec(lim + mp.mpf("3e-8")), rec(lim + mp.mpf("1e-9"))), "PASS"),
             ("G1 miss", (rec(d320), rec(lim + mp.mpf("2e-6")), rec(lim)), "FAIL (G1)"),
             ("G2 overshoot", (rec(d320), rec(d384 - mp.mpf("9e-6")), rec(d384 - mp.mpf("9.1e-6"))), "FAIL (G2)"),
             ("C miss", (rec(d320 + mp.mpf("5e-8")), rec(lim), rec(lim)), "FAIL (C)"),
             ("B1", (rec(d320), rec(lim, conv=False, F=3e-12), rec(lim)), "NOT SCORED")]
    ok = True
    for name, (u, a2, a3), want in cases:
        got, _ = verdict(u, a2, a3, d320, c, d384)
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} planted {name}: {got} (want {want})")
    print("selftest", "passed" if ok else "FAILED", f"(mutate {MUTATE or 'none'})")
    return 0 if ok else 1


def main():
    global MUTATE
    mp.dps = DPS
    ap = argparse.ArgumentParser()
    ap.add_argument("--u320")
    ap.add_argument("--a256")
    ap.add_argument("--a320")
    ap.add_argument("--csv", default="")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate", default="", choices=["", "g1"])
    a = ap.parse_args()
    MUTATE = a.mutate
    if a.selftest:
        sys.exit(selftest())
    recs = {}
    for name, path in (("U320", a.u320), ("A256", a.a256), ("A320", a.a320)):
        with open(path) as f:
            recs[name] = dict(json.load(f), path=path)
    d320, c, d384 = refs()
    v, bars = verdict(recs["U320"], recs["A256"], recs["A320"], d320, c, d384)
    du = mp.mpf(recs["U320"]["Delta_str"])
    rows = []
    for name, r in recs.items():
        d = mp.mpf(r["Delta_str"])
        rows.append(dict(case=name, grid="uniform" if name == "U320" else "arctan s0 1.94 L 0.42", M=r["M"],
                         converged=r["converged"], reason=r["reason"], F=f"{r['F']:.3e}", Delta=mp.nstr(d, 30),
                         minus_U320=mp.nstr(d - du, 6), minus_B384=mp.nstr(d - d384, 6), newton_calls=r.get("newton_calls"),
                         steps=r.get("own_plan_steps"), steps_tilted=r.get("steps_tilted"), wall_s=r.get("wall_s"),
                         record=os.path.basename(r["path"])))
        print(f"{name}: converged {r['converged']} ({r['reason']}), |F| {r['F']:.2e}, Delta {mp.nstr(d, 22)}, minus U320 "
              f"{mp.nstr(d - du, 4)}, minus B384 {mp.nstr(d - d384, 4)}")
    for n, ok, detail in bars:
        print(f"{'ok  ' if ok else 'FAIL'} {n}: {detail}")
    print("verdict", v)
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=COLS + ["verdict"])
            w.writeheader()
            for r in rows:
                w.writerow(dict(r, verdict=v))
    sys.exit(0 if v == "PASS" else 1)


if __name__ == "__main__":
    main()
