#!/usr/bin/env python3
"""one_strength_causes.py DIR [--mutate=shift]: the peaks and echo lengths of half echoes 1 to 10 of the single runs in
DIR (logs of `one_strength.py run`, one per tag), and for each the first half echo whose peak is more than 2 % from
0.0545 and the last half echo before it (#1331, notes/WHICH_SOLUTION.md section 9).  --mutate=shift moves each peak list
one place and must change the held counts, which the self-check then reports as a failure (exit 1)."""
import re
import sys
from pathlib import Path

P1, TOL = 0.0545, .02


def read(path):
    for line in Path(path).read_text().splitlines():
        m = re.match(r"(\w+), (\d+) peaks, .*\| echo ([^|]*)\| peaks (.*)", line)
        if m:
            return m.group(1), [float(x) for x in m.group(3).split()], [float(x) for x in m.group(4).split()]
    raise SystemExit(f"{path}: no result line")


def held(pk):
    return next((k for k, x in enumerate(pk) if abs(x / P1 - 1) > TOL), len(pk))


def main(argv):
    mut = "--mutate=shift" in argv
    d = Path(next(a for a in argv if not a.startswith("--")))
    runs = {f.stem: read(f) for f in sorted(d.glob("*.log")) if f.stem != "nohup" and "peaks" in f.read_text()}
    if mut:
        runs = {k: (w, e, [P1] + pk) for k, (w, e, pk) in runs.items()}
    print("| run | end | " + " | ".join(str(k) for k in range(1, 11)) + " | held |")
    print("|---|---|" + "---|" * 11)
    for tag, (why, per, pk) in runs.items():
        n = held(pk)
        print(f"| {tag} peak | {why} | " + " | ".join(f"{x:.4f}" if k < len(pk) else "" for k, x in zip(range(10), pk + [0] * 10)) + f" | {n} |")
        print(f"| {tag} echo | | " + " | ".join(f"{x:.4f}" if k < len(per) else "" for k, x in zip(range(10), per + [0] * 10)) + " | |")
    base = runs.get("a_J80")
    if base is None:
        print("no a_J80 run")
        return 1
    ref = held(base[2])
    bad = 0
    for tag, (why, per, pk) in runs.items():
        gain = held(pk) - ref
        print(f"{tag}: peaks within {TOL:.0%} of {P1} for {held(pk)} half echoes, {gain:+d} against a_J80")
    expected = 5
    if ref != expected:
        print(f"FAIL a_J80 holds {ref}, the stored r4 peaks give {expected}")
        bad = 1
    return bad


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
