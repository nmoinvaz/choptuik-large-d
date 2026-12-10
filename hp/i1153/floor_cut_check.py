#!/usr/bin/env python3
"""#1153: the floor rule of a Newton run (pilot.py --floor_cut, --floor_dz) fires where it must and only there.

    python3 -I floor_cut_check.py [PILOT_RAW_DIR] [--mutate=off|on|nodz]

Feeds |F| histories and each last step's max|dz| to pilot.floor_stop with the default cut of 10 and floor_dz of 1e-12, and
checks the verdict of each: planted cases, and recorded calls of PILOT_RAW_DIR (I1153-dh610/pilot): the 3.030 M 320 runs
(p5yr_D3.0300_M320.jsonl, the stopped replan, whose call 1 cut |F| by 1.33 with max|dz| 1.8e-5, not a floor under the guard;
p5y_D3.0300_M320.jsonl, which converged) and ../m317/D3.0155/m317_D3.0155_M320.jsonl, whose call 3 cut |F| by 2.05 with
max|dz| 1.2e-3 in Newton's quadratic regime and converged after it. --mutate=off never fires, --mutate=on always does and
--mutate=nodz drops the guard; the cases of the other verdict then fail: exit 1. Exit 0 when every case gives its verdict.
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot import floor_stop  # noqa: E402

ACCEPT, CUT, FLOOR_DZ = 1e-20, 10.0, 1e-12

# (name, |F| history, the last step's max|dz|, verdict)
CASES = [("a call that cuts by 100", [2.9e-6, 2.9e-8], 1e-14, False),
         ("a call that cuts by 10.5", [1e-9, 9.5e-11], 1e-14, False),
         ("a call that cuts by 9.5 with max|dz| 1e-14", [1e-9, 1.05e-10], 1e-14, True),
         ("a call that cuts by 9.5 with max|dz| 1e-3: the quadratic regime", [1e-9, 1.05e-10], 1e-3, False),
         ("a cut of 1.33 with max|dz| at floor_dz", [1.21e-11, 9.10e-12], 1e-12, True),
         ("|F| grows with max|dz| 1e-14", [1e-9, 3e-9], 1e-14, True),
         ("a non-finite |F|, whatever the step", [1e-9, math.nan], 1.0, True),
         ("a cut of 2 without a recorded dz (no guard)", [1e-9, 5e-10], None, True),
         ("below accept after a small cut is the converged floor, not this rule", [1e-19, 6e-20, 3e-21, 2e-21], 1e-14, False),
         ("only the start", [2.9e-6], None, False)]


def recorded(raw, name):
    """the |F| of each record and its step's max|dz| (None for the start)"""
    path = os.path.join(raw, name)
    rs = [json.loads(ln) for ln in open(path) if ln.strip()]
    return [r["F"] for r in rs], [r.get("dz") for r in rs]


def main():
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    mutate = next((x.split("=", 1)[1] for x in sys.argv[1:] if x.startswith("--mutate=")), "")
    raw = args[0] if args else os.path.expanduser("~/Source/choptuik-large-d-raw/I1153-dh610/pilot")
    if mutate not in ("", "off", "on", "nodz"):
        sys.exit(f"unknown mutation {mutate}")
    fdz = None if mutate == "nodz" else FLOOR_DZ
    rule = {"off": lambda Fs, dz: False, "on": lambda Fs, dz: len(Fs) >= 2}.get(
        mutate, lambda Fs, dz: floor_stop(Fs, ACCEPT, CUT, dz, fdz))
    cases = list(CASES)
    # a replan's call 1, as recorded: a cut of 1.33 with a large step is not a floor; the stall rule decides
    Fr, dr = recorded(raw, "p5yr_D3.0300_M320.jsonl")
    Fr, dr = Fr[:2], dr[1]
    cases.append((f"recorded p5yr call 1 ({Fr[0]:.3g} -> {Fr[1]:.3g}, cut {Fr[0] / Fr[1]:.3g}, max|dz| {dr:.2g})", Fr, dr, False))
    # the converged runs: no call before their floor is stopped by the rule
    for name in ("p5y_D3.0300_M320.jsonl", os.path.join("..", "m317", "D3.0155", "m317_D3.0155_M320.jsonl")):
        Fy, dy = recorded(raw, name)
        for k in range(2, len(Fy) + 1):
            cases.append((f"recorded {os.path.basename(name)}, calls to {k - 1} ({Fy[k - 2]:.3g} -> {Fy[k - 1]:.3g}, "
                          f"max|dz| {dy[k - 1]:.2g})", Fy[:k], dy[k - 1], False))
    ok = True
    for name, Fs, dz, want in cases:
        got = rule(Fs, dz)
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: {got} (expected {want})")
    # --floor_cut 0 turns the rule off; the mutation that fires always fails it
    got = floor_stop(Fr, ACCEPT, 0, 1e-14, fdz) if mutate != "on" else True
    ok &= got is False
    print(f"{'ok  ' if got is False else 'FAIL'} --floor_cut 0 on the recorded p5yr call 1: {got} (expected False)")
    print("floor_cut_check", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
