#!/usr/bin/env python3
"""#1153 step 2: the tilted segment replanned at a converged state gives the stored plan's Delta, within the M error.

    python3 replan_check.py NEW.json STORED.json [--selftest [--mutate=bar]]

NEW.json is a pilot.py --replan result (start: the converged state of STORED.json, no --D), STORED.json the result that made
that state, at the same D and M. A new plan moves the discretization, so the check is not bit identity but the bars below,
written before the first run (M 320 3.0425, then M 384):
  - the replan run converged (floor or tol);
  - |Delta(new) - Delta(stored)| <= 1e-10 at M 320 and 1e-11 at M 384 (the M error: |Delta(384) - Delta(320)| is 1.0e-10 at the
    D above and below the closing, and the two plans at one M differ in the discretization only);
  - the tilt's margin stays positive at every state and min(c - x) of the end state is negative, as in P2/P3.
Reported, not bars: the start |F| on the new plan, the plan's steps (new, stored, the end state's own), the replan's seconds,
the Newton steps and their mean seconds against the stored run's, the wall.
Exit 0 when every bar passes. --selftest feeds planted results (a pass, and each bar broken once) to the same function;
--mutate=bar widens the Delta bar to 1, and the selftest then exits 1. The run's control is pilot.py --replan --tol_step 1e-6
(a coarse plan): its Delta must miss the bar, so the bar can fail on real data.
"""
import json
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
BARS = {320: Decimal("1e-10"), 384: Decimal("1e-11")}


def bars(new, old, bar_override=None):
    """the bars of one replan result against its stored result; each row (name, got, want, ok)"""
    M = new["M"]
    bar = bar_override if bar_override is not None else BARS[M]
    err = abs(Decimal(new["Delta_str"]) - Decimal(old["Delta_str"]))
    same = new["M"] == old["M"] and new["D"] == old["D"]
    return [("same D and M as the stored result", f"{new['D']} {M}", f"{old['D']} {old['M']}", same),
            ("converged", new["reason"], "floor or tol", bool(new["converged"])),
            ("|Delta(new) - Delta(stored)|", err, bar, err <= bar),
            ("margin positive at every state", new["margin_min"], "> 0", new["margin_min"] is not None and new["margin_min"] > 0),
            ("min(c - x) negative at the end", new["final"]["gap_min"], "< 0",
             new["final"]["gap_min"] is not None and new["final"]["gap_min"] < 0)]


def step_secs(path):
    """mean seconds of a Newton call over the accepted steps of the run's jsonl (None without any)"""
    p = path[:-len(".json")] + ".jsonl"
    if not os.path.exists(p):
        return None
    ts = [r["t_call"] for r in map(json.loads, filter(str.strip, open(p))) if "t_call" in r]
    return sum(ts) / len(ts) if ts else None


def report(new, old, new_path, old_path, bar_override=None):
    ok = True
    print(f"D {new['D']}  M {new['M']}  ({new['state']} replanned; stored Delta {old['Delta_str'][:24]})")
    for name, got, want, good in bars(new, old, bar_override):
        ok &= good
        g = f"{got:.3e}" if isinstance(got, (float, Decimal)) else str(got)
        w = f"{want:.1e}" if isinstance(want, Decimal) else want
        print(f"  {'pass' if good else 'FAIL'}  {name}: {g} (bar {w})")
    sn, so = step_secs(new_path), step_secs(old_path)
    f = lambda v, spec: "-" if v is None else format(v, spec)  # noqa: E731
    print(f"  info  start |F| on the new plan {new['F_start']:.2e}; tilted steps new {new['steps_tilted']}, stored "
          f"{old['steps_tilted']}, own plan of the end state {new['own_plan_steps']}; replan {f(new.get('replan_s'), '.0f')} s")
    print(f"  info  Newton steps {new['steps_taken']} (stored run {old['steps_taken']}), mean call {f(sn, '.0f')} s "
          f"(stored {f(so, '.0f')} s), wall {new['wall_s']:.0f} s")
    print(f"  info  Delta(new) {new['Delta_str'][:24]}  Delta(stored) {old['Delta_str'][:24]}")
    return ok


def selftest(mutate):
    bar = Decimal(1) if mutate == "bar" else None
    old = dict(M=320, D=3.0425, Delta_str="2.4262710360672175126")
    good = dict(M=320, D=3.0425, Delta_str="2.4262710360672175126", converged=True, reason="tol", margin_min=1.06e-3,
                final=dict(gap_min=-3.5e-5))
    cases = [("planted pass", good, True),
             ("Delta 2e-10 off at M 320", dict(good, Delta_str="2.4262710362672175126"), False),
             ("Delta 9e-11 off at M 320", dict(good, Delta_str="2.4262710361572175126"), True),
             ("Delta 2e-11 off at M 384", dict(good, M=384, Delta_str="2.4262710360872175126"), False),
             ("not converged", dict(good, converged=False, reason="stall"), False),
             ("margin negative", dict(good, margin_min=-1e-5), False),
             ("not below the closing", dict(good, final=dict(gap_min=1e-6)), False),
             ("another M than the stored", dict(good, M=384), False)]
    ok = True
    for name, r, want in cases:
        o = dict(old, M=384) if name == "Delta 2e-11 off at M 384" else old
        got = all(row[3] for row in bars(r, o, bar))
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: accepted {got}, expected {want}")
    return ok


def main():
    if "--selftest" in sys.argv:
        sys.exit(0 if selftest(next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")) else 1)
    new_path, old_path = sys.argv[1:3]
    sys.exit(0 if report(json.load(open(new_path)), json.load(open(old_path)), new_path, old_path) else 1)


if __name__ == "__main__":
    main()
