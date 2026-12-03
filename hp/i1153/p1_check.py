#!/usr/bin/env python3
"""#1153 pilot step P1: the acceptance table from the three results of pilot.py (notes/LOW_D_CONTINUE.md section 4).

    python3 p1_check.py DIR [--selftest [--mutate=bar]]

DIR holds pilot_D3.043150_M320.json, pilot_D3.043150_M384.json and pilot_nochart_D3.043150_M320.json (or _M384; the
control that exists is used, the M 384 one first). Bars, written before the runs:
  |Delta(384) - 2.431590741783993| <= 1e-9, the x-chart leg's value at M 384 (I945 run945j);
  |Delta(384) - Delta(320)| <= 1e-9 (the x chart's own M difference is 1.0e-10);
  both solves converged (the floor rule or tol);
  control: not converged, or |Delta - 2.431590741783993| > 1e-9 (it must fail the first bar).
Exit 0 when every row passes. --selftest feeds planted results (a pass, and each bar broken once) to the same
function: it must accept the first and reject the others; --mutate=bar widens the first bar to 1, and the selftest
then fails.
"""
import json
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
REF384 = Decimal("2.431590741783993")
BAR = Decimal("1e-9")


def rows(r320, r384, ctl, bar=BAR):
    d320, d384 = Decimal(r320["Delta_str"]), Decimal(r384["Delta_str"])
    e_ref, e_m = abs(d384 - REF384), abs(d384 - d320)
    out = [("Delta(384) against the x chart's 2.431590741783993", e_ref, bar, e_ref <= bar),
           ("Delta(384) against Delta(320)", e_m, bar, e_m <= bar),
           ("M 320 solve converged", r320["reason"], "floor or tol", bool(r320["converged"])),
           ("M 384 solve converged", r384["reason"], "floor or tol", bool(r384["converged"]))]
    e_c = abs(Decimal(ctl["Delta_str"]) - REF384)
    out.append(("control: not converged, or misses the first bar", f"{ctl['reason']}, off by {e_c:.3e}", "> bar or no conv",
                (not ctl["converged"]) or e_c > bar))
    return out


def report(res):
    for name, got, want, ok in res:
        print(f"{'pass' if ok else 'FAIL'}  {name}: {got:.3e}" if isinstance(got, Decimal) else
              f"{'pass' if ok else 'FAIL'}  {name}: {got}", f"(bar {want:.1e})" if isinstance(want, Decimal) else f"({want})")
    return all(r[3] for r in res)


def selftest(mutate):
    bar = Decimal(1) if mutate == "bar" else BAR
    good320 = dict(Delta_str="2.4315907418", converged=True, reason="floor")
    good384 = dict(Delta_str="2.431590741783993", converged=True, reason="floor")
    bad = dict(Delta_str="2.43", converged=False, reason="stall")
    cases = [("planted pass", good320, good384, bad, True),
             ("first bar broken", good320, dict(good384, Delta_str="2.4315907428"), bad, False),
             ("M difference broken", dict(good320, Delta_str="2.4315907428"), good384, bad, False),
             ("not converged", dict(good320, converged=False, reason="stall"), good384, bad, False),
             ("control that converges onto the answer", good320, good384, good384, False)]
    ok = True
    for name, a, b, c, want in cases:
        got = all(r[3] for r in rows(a, b, c, bar))
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: accepted {got}, expected {want}")
    return ok


def main():
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")) else 1)
    d = sys.argv[1]
    load = lambda n: json.load(open(os.path.join(d, n)))  # noqa: E731
    ctl = next(load(n) for n in ("pilot_nochart_D3.043150_M384.json", "pilot_nochart_D3.043150_M320.json")
               if os.path.exists(os.path.join(d, n)))
    sys.exit(0 if report(rows(load("pilot_D3.043150_M320.json"), load("pilot_D3.043150_M384.json"), ctl)) else 1)


if __name__ == "__main__":
    main()
