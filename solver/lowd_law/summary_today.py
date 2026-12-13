#!/usr/bin/env python3
"""summary.py's report for a results directory whose rows reach below D 3.020, beside an older one.

    python3 summary_today.py --new RESULTS_DIR --emax 0.01125 [--old I1201-mm5/results/added --old_emax 0.0199] [--out summary.md]

summary.py hard-codes the data's smallest eps (0.0199) for the rerun; here it is an argument, and nothing else of summary.py's rules changes
(the verdict needs >= 10 of 15 cells in a class and >= 90 % planted identification of that class's truths in the windows that give it).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import summary  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--new", required=True)
ap.add_argument("--emax", type=float, required=True, help="the smallest eps of the new table (0.01125 for D 3.01125)")
ap.add_argument("--old")
ap.add_argument("--old_emax", type=float, default=0.0199)
ap.add_argument("--tag", default="today")
ap.add_argument("--out")
a = ap.parse_args()
s = ""
if a.old:
    s += summary.report("the rerun of 2026-12-09, rows down to D 3.020", summary.load(a.old), a.old_emax) + "\n"
s += summary.report(f"{a.tag}, rows down to D {3 + a.emax:.5f}", summary.load(a.new), a.emax)
print(s)
if a.out:
    open(a.out, "w").write(s)
