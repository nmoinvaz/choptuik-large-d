#!/usr/bin/env python3
"""#1153: the stop rule of a long jump (pilot.py --min_cut, --gate_calls, --gate_F) fires where it must and only there.

    python3 -I gate_check.py [--mutate=cut|gate]

Feeds planted |F| histories to pilot.gated with the rule's values (a call that cuts |F| by less than 2, or |F| not below 1e-3
after 3 calls) and checks the verdict of each. --mutate=cut turns the cut part off and --mutate=gate the gate part, and the
planted case of that part then fails: exit 1. Exit 0 when every case gives its verdict.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pilot import gated  # noqa: E402

CASES = [("a jump that contracts", [2.1, 0.9, 0.3, 4e-4], None),
         ("the first call cuts by 1.75", [2.1, 1.2], "cut"),
         ("a cut of exactly 2 passes", [2.0, 1.0], None),
         ("a cut of 1.999 stops", [1.999, 1.0], "cut"),
         ("|F| 1.4e-1 after 3 calls", [2.1, 0.9, 0.3, 0.14], "gate"),
         ("|F| 9e-4 after 3 calls passes", [2.1, 0.9, 0.3, 9e-4], None),
         ("a late call that cuts by 1.14", [2.1, 0.9, 0.3, 4e-4, 3.5e-4], "cut"),
         ("|F| grows", [2.1, 3.0], "cut"),
         ("a non-finite |F|", [2.1, math.nan], "cut"),
         ("only the start", [2.1], None)]


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mutate=")), "")
    cut, calls = (0 if mutate == "cut" else 2), (0 if mutate == "gate" else 3)
    ok = True
    for name, Fs, want in CASES:
        got = gated(Fs, calls, 1e-3, cut)
        ok &= got == want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: {got} (expected {want})")
    print("gate_check", "passed" if ok else "FAILED", f"(mutate {mutate or 'none'})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
