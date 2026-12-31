#!/usr/bin/env python3
"""one_strength_ends.py OUT.csv FAMILY=LOG [FAMILY=LOG ...] [--selftest] [--mutate=drop]: the half echo lengths of the two
ends of each bisection log of one_strength.py `fix` (#1331, notes/WHICH_SOLUTION.md), one row per half echo.

The columns are family, end (lo or hi), side, ending, half_echo, length, peak, where length is the `echo` entry of the
end's line in the log and peak the peak that ends that half echo (peak k + 1 closes echo k).  A log without both ends
exits 1.  --selftest runs a planted log; --mutate=drop reads one echo fewer and must make it fail."""
import csv
import re
import sys

COLUMNS = ["family", "end", "side", "ending", "half_echo", "length", "peak"]


def ends(text, drop=0):
    """the last `lo` and `hi` end lines of a log: end -> (side, ending, [lengths], [peaks])"""
    out = {}
    for line in text.splitlines():
        m = re.match(r"\s+(lo|hi) \(side ([-+]?\d)\) ([\w ]+\*?), \d+ peaks, .*?\| echo ([^|]*)\| peaks (.*)", line)
        if m:
            e = [float(x) for x in m.group(4).split()]
            out[m.group(1)] = (int(m.group(2)), m.group(3).strip(), e[:len(e) - drop] if drop else e, [float(x) for x in m.group(5).split()])
    return out


def rows(family, text, drop=0):
    got = ends(text, drop)
    if set(got) != {"lo", "hi"}:
        return None
    return [[family, end, side, why, k + 1, f"{x:.4f}", f"{pk[k + 1]:.5f}" if k + 1 < len(pk) else ""]
            for end, (side, why, e, pk) in sorted(got.items()) for k, x in enumerate(e)]


PLANTED = """round: width 8.19e-21 lo 3.78e-11
  lo (side -1) fade, 5 peaks, b - w(1) >= 0.000 | echo 2.3892 2.3891 2.3881 2.2000 | peaks 0.05450 0.05450 0.05439 0.04422 0.00195
  hi (side 1) collapse, 4 peaks, b - w(1) >= 0.000 | echo 2.3892 2.3891 2.3900 | peaks 0.05450 0.05450 0.05466 0.40121
"""


def selftest(drop):
    r = rows("planted", PLANTED, drop)
    want = ["2.3892", "2.3891", "2.3900", "2.3892", "2.3891", "2.3881", "2.2000"]
    ok = r is not None and [x[5] for x in r] == want and r[0][1] == "hi" and r[3][6] == "0.05450"
    print(f"planted log: {len(r or [])} rows, {'PASS' if ok else 'FAIL'}")
    return ok


def main(argv):
    drop = 1 if "--mutate=drop" in argv else 0
    if "--selftest" in argv:
        return 0 if selftest(drop) else 1
    pos = [a for a in argv if not a.startswith("--")]
    out, pairs = pos[0], [p.split("=", 1) for p in pos[1:]]
    allrows = []
    for fam, log in pairs:
        r = rows(fam, open(log).read(), drop)
        if r is None:
            print(f"{log}: no lo and hi end lines")
            return 1
        allrows += r
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(COLUMNS)
        w.writerows(allrows)
    print(f"{out}: {len(allrows)} rows from {len(pairs)} logs")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
