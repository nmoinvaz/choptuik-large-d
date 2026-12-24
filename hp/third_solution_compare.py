#!/usr/bin/env python3
"""Delta and A of the third, the second and the known echoing solution at the same D (#1326).

The third and the second are read from their tables (the last row of each D, the one with the most harmonics released;
--low adds the second below D 250, and the stored table has it), the known solution from its stored states,
RAWCLONE/I1098-mac-a/ladder_records/D<D> or, to D 215, RAWCLONE/I1177-win2/below216_records/D<D>/record (the highest
release there). A is |harmonic 1 of p1| sqrt(D - 2), as in the tables. D are those of data/third_solution.csv; the known columns are blank where no state is stored.

    python3 third_solution_compare.py RAWCLONE --low=data/second_solution_low.csv --csv=data/third_solution_compare.csv
    python3 third_solution_compare.py RAWCLONE --low=data/second_solution_low.csv --check=data/third_solution_compare.csv [--mutate=scale]

--check exits 1 when a row differs from the table's; --mutate=scale takes A of the known solution with sqrt(D) and must fail.
"""
import argparse
import csv
import glob
import math
import os
import re
import sys

import numpy as np
from mpmath import mp

from octo_corrector import load_o

HERE = os.path.dirname(os.path.abspath(__file__))
COLS = ["D", "Delta_third", "Delta_second", "Delta_known", "A_third", "A_second", "A_known"]


def last_rows(name, solution=None):
    """{D: row} of a table, the last row of each D"""
    with open(os.path.join(HERE, "data", name), newline="") as f:
        return {float(r["D"]): r for r in csv.DictReader(f) if solution is None or r.get("solution", solution) == solution}


def delta_A(path):
    """(Delta to 30 digits, A, D) of an octo-double state, as hp/second_low_table.py on main reads them"""
    z8, m = load_o(path)
    M, D = int(m["M"]), float(m["D_str"])
    with mp.workdps(60):
        f = [mp.fsum(mp.mpf(float(np.asarray(q)[i])) for q in z8) for i in range(M)]
        c = abs(sum(f[j] * mp.expj(-mp.pi * j / M) for j in range(M)) * 4 / (2 * M))
        delta = mp.nstr(mp.fsum(mp.mpf(float(np.asarray(q)[-1])) for q in z8), 30)
    return delta, float(c) * math.sqrt(D - 2.0), D


def known(clone, D, scale):
    if D <= 215:
        records, sub = os.path.join(clone, "I1177-win2", "below216_records"), os.path.join(f"D{D:.1f}", "record")
    else:
        records, sub = os.path.join(clone, "I1098-mac-a", "ladder_records"), f"D{D:g}"
    if not os.path.isdir(records):
        raise SystemExit(f"no {records}")
    folder = os.path.join(records, sub)
    if not os.path.isdir(folder):
        return "", ""
    files = glob.glob(os.path.join(folder, f"release_ls_h*_D{D:.4f}.npz" if D <= 215 else f"release_ls_h*_D{int(D)}.0000.npz"))
    if not files:
        raise SystemExit(f"no released state in {folder}")
    f = max(files, key=lambda p: int(re.search(r"_h(\d+)_", os.path.basename(p)).group(1)))
    delta, a, d = delta_A(f)
    return delta, a * (math.sqrt(D / (d - 2.0)) if scale else 1.0)


def rows(clone, low, scale):
    third = last_rows("third_solution.csv", "third")
    second = last_rows(low) if low else {}
    second.update(last_rows("second_solution.csv", "second"))
    out = []
    for D in sorted(third, reverse=True):
        d3, d2 = third[D], second.get(D, {})
        dk, ak = known(clone, D, scale)
        out.append([f"{D:g}", d3["Delta"], d2.get("Delta", ""), dk,
                    f"{float(d3['A']):.10f}", f"{float(d2['A']):.10f}" if d2 else "", f"{ak:.10f}" if ak != "" else ""])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rawclone")
    ap.add_argument("--csv")
    ap.add_argument("--low", help="main's hp/data/second_solution_low.csv, for the second below D 250")
    ap.add_argument("--check")
    ap.add_argument("--mutate", choices=["scale"])
    a = ap.parse_args()
    out = rows(a.rawclone, a.low and os.path.abspath(a.low), a.mutate == "scale")
    if a.csv:
        with open(a.csv, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerows([COLS] + out)
        print(f"wrote {len(out)} rows to {a.csv}")
    if a.check:
        with open(a.check, newline="") as f:
            table = list(csv.reader(f))[1:]
        bad = sum(x != y for x, y in zip(out, table)) + abs(len(out) - len(table))
        print(f"{'FAIL' if bad else 'PASS'} {len(out)} rows, {bad} differ")
        return 1 if bad else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
