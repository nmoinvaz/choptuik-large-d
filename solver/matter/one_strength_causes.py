#!/usr/bin/env python3
"""one_strength_causes.py DIR... [--mutate=shift]: the peaks and echo lengths of half echoes 1 to 10 of the single runs in
the directories (logs of `one_strength.py run --probe=1`, one per tag), the peak taken over x <= 1/m (the one the stored
tables use) and over all x, and for each how many half echoes the peak stays within 2 % of 0.0545 (#1331,
notes/WHICH_SOLUTION.md section 9).  The self-check needs a_J80 to hold 5 half echoes on x <= 1/m, as the stored r4 peaks
do.  --mutate=shift moves each peak list one place, which changes that count, and the script exits 1."""
import re
import sys
from pathlib import Path

P1, TOL = 0.0545, .02


def read(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r"([\w ]+\*?), (\d+) peaks, .*\| echo ([^|]*)\| peaks (.*)", line)
        if m:
            out.update(why=m.group(1), per=[float(x) for x in m.group(3).split()], inner=[float(x) for x in m.group(4).split()])
        m = re.match(r"  peak (all|half) (.*)", line)
        if m:
            out[m.group(1)] = [float(x) for x in m.group(2).split()]
    if "inner" not in out:
        raise SystemExit(f"{path}: no result line")
    return out


def held(pk):
    return next((k for k, x in enumerate(pk) if abs(x / P1 - 1) > TOL), len(pk))


def row(label, why, xs, n=None):
    cells = " | ".join(f"{xs[k]:.4f}" if k < len(xs) else "" for k in range(10))
    return f"| {label} | {why} | {cells} | {'' if n is None else n} |"


def main(argv):
    mut = "--mutate=shift" in argv
    runs = {}
    for d in (a for a in argv if not a.startswith("--")):
        for f in sorted(Path(d).glob("*.log")):
            if f.stem != "nohup" and "peaks" in f.read_text():
                runs[f.stem] = read(f)
    if mut:
        for r in runs.values():
            r["inner"] = [P1] + r["inner"]
    print("| run | end | " + " | ".join(str(k) for k in range(1, 11)) + " | within 2 % |")
    print("|---|---|" + "---|" * 11)
    for tag, r in runs.items():
        print(row(f"{tag} peak, x ≤ 1/m", r["why"], r["inner"], held(r["inner"])))
        if "all" in r:
            print(row(f"{tag} peak, all x", "", r["all"], held(r["all"])))
        print(row(f"{tag} echo", "", r["per"]))
    if "a_J80" not in runs:
        print("no a_J80 run")
        return 1
    ref = held(runs["a_J80"]["inner"])
    for tag, r in runs.items():
        print(f"{tag}: {held(r['inner'])} half echoes within {TOL:.0%} of {P1} on x <= 1/m, {held(r['inner']) - ref:+d} against a_J80")
    if ref != 5:
        print(f"FAIL a_J80 holds {ref}, the stored r4 peaks give 5")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
