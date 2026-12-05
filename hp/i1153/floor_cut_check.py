#!/usr/bin/env python3
"""#1153: the floor rule of a Newton run (pilot.py --floor_cut) fires where it must and only there.

    python3 -I floor_cut_check.py [PILOT_RAW_DIR] [--mutate=off|on]

Feeds |F| histories to pilot.floor_stop with the default cut of 10 and checks the verdict of each: planted cases, and the
recorded calls of the 3.030 M 320 run (PILOT_RAW_DIR/p5yr_D3.0300_M320.jsonl, the stopped replan, whose call 1 cut |F| by
1.33; p5y_D3.0300_M320.jsonl, which converged). --mutate=off never fires and --mutate=on always does, and the cases of
the other verdict then fail: exit 1. Exit 0 when every case gives its verdict.
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot import floor_stop  # noqa: E402

ACCEPT, CUT = 1e-20, 10.0

CASES = [("a call that cuts by 100", [2.9e-6, 2.9e-8], False),
         ("a call that cuts by 10.5", [1e-9, 9.5e-11], False),
         ("a call that cuts by 9.5", [1e-9, 1.05e-10], True),
         ("the replan's call 1 (1.21e-11 -> 9.10e-12, 1.33)", [1.21e-11, 9.10e-12], True),
         ("|F| grows", [1e-9, 3e-9], True),
         ("a non-finite |F|", [1e-9, math.nan], True),
         ("below accept after a small cut is the converged floor, not this rule", [1e-19, 6e-20, 3e-21, 2e-21], False),
         ("only the start", [2.9e-6], False)]


def recorded(raw, name):
    path = os.path.join(raw, name)
    return [json.loads(ln)["F"] for ln in open(path) if ln.strip()]


def main():
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    mutate = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--mutate=")), "")
    raw = args[0] if args else os.path.expanduser("~/Source/choptuik-large-d-raw/I1153-dh610/pilot")
    rule = {"off": lambda Fs: False, "on": lambda Fs: len(Fs) >= 2}.get(mutate, lambda Fs: floor_stop(Fs, ACCEPT, CUT))
    cases = list(CASES)
    # a replan's call 1, as recorded
    Fr = recorded(raw, "p5yr_D3.0300_M320.jsonl")[:2]
    cases.append((f"recorded p5yr call 1 ({Fr[0]:.3g} -> {Fr[1]:.3g}, cut {Fr[0] / Fr[1]:.3g})", Fr, True))
    # the converged run: no call before its floor is stopped by the rule
    Fy = recorded(raw, "p5y_D3.0300_M320.jsonl")
    for k in range(2, len(Fy) + 1):
        cases.append((f"recorded p5y, calls to {k - 1} ({Fy[k - 2]:.3g} -> {Fy[k - 1]:.3g})", Fy[:k], False))
    ok = True
    for name, Fs, want in cases:
        got = rule(Fs)
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: {got} (expected {want})")
    # --floor_cut 0 turns the rule off; the mutation that fires always fails it
    got = floor_stop(Fr, ACCEPT, 0) if mutate != "on" else True
    ok &= got is False
    print(f"{'ok  ' if got is False else 'FAIL'} --floor_cut 0 on the recorded p5yr call 1: {got} (expected False)")
    print("floor_cut_check", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
