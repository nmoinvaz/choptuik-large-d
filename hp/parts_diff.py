#!/usr/bin/env python3
"""Compares two output directories of parts_rerun.sh, file by file, number by number (#1165, notes/DD_PARTS.md).

    python3 parts_diff.py OLD NEW [--stored=hp/data] [--mutate=blind]

A file is "identical" when its text is the same, "numbers differ" when every non-numeric token is the same and some numbers
are not, "structure differs" otherwise. For numbers: how many differ, the largest absolute and relative difference. Rows of a
CSV with Delta_q0 and Delta_q1 also get the difference of the exact sum of the two parts. With --stored=DIR each OLD file
that has a stored counterpart there (delta_series.csv, track_c_fold.json, chain_fit_vs_series.txt) is compared to it first,
to show that the old code reproduces what main stores. --mutate=blind compares OLD with itself shifted by 1e-9 in every
number and must report differences (the control: the comparator can see a change); exit 1 when it does not.
"""
import csv
import io
import os
import re
import sys
from fractions import Fraction

NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")
STORED = {"delta_series.csv": "delta_series.csv", "track_c_fold.json": "track_c_fold.json",
          "chain_vs_series.txt": "chain_fit_vs_series.txt"}


def tokens(text):
    return NUM.findall(text), NUM.sub("#", text)


def compare_text(a, b):
    """(verdict, n numbers, n differing, max abs, max rel)"""
    na, sa = tokens(a)
    nb, sb = tokens(b)
    if a == b:
        return "identical", len(na), 0, 0.0, 0.0
    if sa != sb or len(na) != len(nb):
        return "structure differs", len(na), -1, float("nan"), float("nan")
    n = mx = rel = 0
    for x, y in zip(na, nb):
        if x != y:
            n += 1
            d = abs(float(x) - float(y))
            mx = max(mx, d)
            rel = max(rel, d / max(abs(float(x)), abs(float(y)), 1e-300))
    return "numbers differ", len(na), n, mx, rel


def sum_diffs(a, b):
    """for CSVs with Delta_q0/Delta_q1: (rows, rows whose exact sum differs, max |difference of the sums|)"""
    ra = list(csv.DictReader(io.StringIO(a)))
    rb = list(csv.DictReader(io.StringIO(b)))
    if not ra or "Delta_q0" not in ra[0] or len(ra) != len(rb):
        return None
    s = lambda r: Fraction(float(r["Delta_q0"])) + Fraction(float(r["Delta_q1"] or 0))      # noqa: E731
    d = [abs(s(x) - s(y)) for x, y in zip(ra, rb)]
    return len(d), sum(v > 0 for v in d), float(max(d))


def report(label, a, b):
    verdict, n, k, mx, rel = compare_text(a, b)
    line = f"{label:<24}{verdict:<18}numbers {n:>7}"
    if verdict == "numbers differ":
        line += f"  differ {k:>6}  max abs {mx:.2e}  max rel {rel:.2e}"
    print(line)
    sd = sum_diffs(a, b) if verdict == "numbers differ" else None
    if sd:
        print(f"{'':<24}  exact sum Delta_q0 + Delta_q1: {sd[1]} of {sd[0]} rows differ, max {sd[2]:.2e}")
    return verdict


ALONE = re.compile(r"(?<![\w.])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?(?![\w.])")


def blind(text):
    """every stand-alone number moved by 1e-9 (column names such as Delta_q0 are left alone): the control"""
    return ALONE.sub(lambda m: repr(float(m.group(0)) + 1e-9), text)


def main(argv):
    pos = [a for a in argv if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in argv if a.startswith("--") and "=" in a)
    old, new = pos[0], pos[1]
    names = sorted(f for f in os.listdir(old) if f != "exit_codes.txt" and os.path.exists(os.path.join(new, f)))
    differ = missed = 0
    for f in names:
        a = open(os.path.join(old, f), encoding="utf-8", errors="replace").read()
        b = blind(a) if opt.get("mutate") == "blind" else open(os.path.join(new, f), encoding="utf-8", errors="replace").read()
        st = os.path.join(opt.get("stored", ""), STORED[f]) if f in STORED and "stored" in opt else None
        if st and os.path.exists(st):
            report(f"{f} (old, stored)", a, open(st, encoding="utf-8").read())
        v = report(f, a, b)
        differ += v != "identical"
        missed += v == "identical" and bool(NUM.search(a))
    if opt.get("mutate") == "blind":
        print("control: " + ("the comparator sees the shift" if differ and not missed else "the comparator MISSED a shift"))
        return 0 if differ and not missed else 1
    print(f"{differ} of {len(names)} files differ")
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
