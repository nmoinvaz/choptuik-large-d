#!/usr/bin/env python3
"""one_strength_table.py LOG... [--out=FILE] [--mutate=shift]: the peaks and echo lengths of the final bracket ends of
one_strength.py `fix` logs (#1331), one row per end and half echo, in data/one_strength_peaks.csv.

LOG is named FAMILY_TAG.log (FAMILY = the base name, e.g. s1_c_2); its last two lines hold the ends.  The columns are
family, tag, end, k (the number of the peak, from 1), peak, echo (the length of the half echo that ends at that peak, empty
for the first), held (1 while every peak up to this one is within 2 % of the first three's mean and every echo is within
1 % of 2.38919)."""
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "one_strength_peaks.csv")
E1, P1 = 2.38919, None


def rows(path, shift=0.0):
    fam, tag = os.path.basename(path)[:-4].rsplit("_", 1)
    ends = [l for l in open(path) if re.match(r"\s+(lo|hi) ", l)][-2:]
    out = []
    for l in ends:
        end = l.split()[0]
        echo = [float(x) for x in re.search(r"echo ([\d. ]*)\|", l).group(1).split()]
        peaks = [float(x) for x in re.search(r"peaks ([\d. ]*)$", l.strip()).group(1).split()]
        ref = sum(peaks[:3]) / 3
        held = 1
        for k, pk in enumerate(peaks, 1):
            ok = abs(pk / ref - 1) <= .02 and (k < 2 or k - 2 >= len(echo) or abs(echo[k - 2] / E1 - 1 + shift) <= .01)
            held = held and ok
            out.append([fam, tag, end, k, f"{pk:.5f}", f"{echo[k - 2]:.4f}" if 2 <= k <= len(echo) + 1 else "", int(held)])
    return out


def main(argv):
    logs = [a for a in argv if not a.startswith("--")]
    kw = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    shift = .05 if "--mutate=shift" in argv else 0.0
    table = [r for p in logs for r in rows(p, shift)]
    with open(kw.get("out", OUT), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["family", "tag", "end", "k", "peak", "echo", "held"])
        w.writerows(table)
    for fam, tag in sorted({(r[0], r[1]) for r in table}):
        for end in ("lo", "hi"):
            h = sum(r[6] for r in table if r[0] == fam and r[1] == tag and r[2] == end)
            print(f"{fam} {tag} {end}: {h} peaks held")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
