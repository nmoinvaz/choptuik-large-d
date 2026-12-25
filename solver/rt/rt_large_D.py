#!/usr/bin/env python3
"""The table of rtshoot's solves at large D, solver/rt/data/rt_large_D.csv, from their logs (notes/RT_LARGE_D.md).

    python3 solver/rt/rt_large_D.py LOGS [--write] [--mutate=ref|dirs]

LOGS is log/ of folder I1328-large-dh610 of the raw-data repository: cut_NAME.log of each `rtshoot newton --cut=...`,
dirs_*.csv of its --dirs. One row per stage of the cut. measured_difference is Delta minus hp/data/delta_all.csv's at the same D
(D_exact there), empty where that table has no such D. first_order_estimate, at a log's last stage, sums over the
directions left out |residual / singular value x pull on Delta|: a first-order estimate of what they could still
change, not an enclosure of the error. seconds and memory_MB are of the whole run, 4 threads.

Prints the last stage of every log. Exits 1 when a run called a solve misses delta_all.csv by 1e-12 or more, has a
constraint of 1e-12 or more, or did not end. The controls are the runs made with --mutate, those with nothing left out
(--cut=1e-90) and the start from farther points (far20): it exits 1 when one passes. The script's own controls must exit
1: ref moves the reference by 2e-12, dirs reads the controls as solves."""
import csv
import glob
import os
import re
import sys
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "hp"))
import dd_parts  # noqa: E402

OUT = os.path.join(HERE, "data", "rt_large_D.csv")
COLUMNS = ["log", "start", "control", "D", "M", "precision", "cut", "left_out", "F", "constraint", "top_harmonics", "Delta",
           "measured_difference", "ref_err", "first_order_estimate", "stage_ends", "seconds", "memory_MB"]
STAGE = re.compile(r"^stage (\S+) (done|NOT done): D (\S+) M (\d+), (\d+) left out, \|F\| (\S+); Delta (\S+); constraint (\S+), "
                   r"top quarter of harmonics (\S+),")
BOUND = 1e-12


def references():
    ref = {}
    with open(os.path.join(ROOT, "hp", "data", "delta_all.csv")) as f:
        for r in csv.DictReader(f):
            ref[float(dd_parts.D_exact(r))] = (dd_parts.D_exact(r), dd_parts.total(r), r["err"])
    return ref


def missing(folder, text):
    m = re.search(r"--dirs=(\S+)", text)
    p = os.path.join(folder, os.path.basename(m.group(1))) if m else ""
    if not os.path.isfile(p):
        return ""
    with open(p) as f:
        rows = list(csv.DictReader(f))
    if "missing_Delta" not in rows[0]:
        return ""
    return "%.1e" % sum(abs(float(r["missing_Delta"])) for r in rows if r["left_out"] == "1")


def read(folder, ref, shift):
    rows = []
    for p in sorted(glob.glob(os.path.join(folder, "cut_*.log"))):
        with open(p) as f:
            text = f.read()
        stages = [m.groups() for m in map(STAGE.match, text.split("\n")) if m]
        end = re.search(r"^(\S+) s elapsed, .* peak (\d+) KB", text, re.M)
        if not stages or not end:
            continue
        first = text.split("\n", 1)[0]
        control = " ".join(re.findall(r"--(?:mutate|perturb)=\S+", first))
        for k, (cut, ends, d, m, out, fmax, delta, c, top) in enumerate(stages):
            diff = err = ""
            if float(d) in ref:
                exact, value, err = ref[float(d)]
                if exact == Fraction(float(d)):
                    diff = mp.nstr(mp.mpf(delta) - value - shift, 3)
                else:
                    err = ""
            rows.append(dict(zip(COLUMNS, [
                os.path.basename(p)[4:-4], os.path.basename(first.split()[4]), control, d, m,
                "quad-double" if "--prec=q" in first else "double-double", cut, out, fmax, c, top, delta, diff, err,
                missing(folder, first) if k == len(stages) - 1 else "", ends, end.group(1), "%.0f" % (int(end.group(2)) / 1024)])))
    return rows


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = [a for a in sys.argv[1:] if a.startswith("--")]
    if len(args) != 1 or not set(opts) <= {"--write", "--mutate=ref", "--mutate=dirs"}:
        sys.exit(__doc__)
    mp.mp.dps = 40
    rows = read(args[0], references(), 2e-12 if "--mutate=ref" in opts else 0)
    bad = 0
    last = {r["log"]: r for r in rows}
    for name, r in last.items():
        good = r["stage_ends"] == "done" and float(r["constraint"]) < BOUND and abs(float(r["measured_difference"] or 0)) < BOUND
        fails = "mutate" in r["control"] or r["cut"] == "1e-90" or name in FAR
        control = fails and "--mutate=dirs" not in opts
        if control:
            word = "WRONG: control passes" if good else "control fails, as it must"
        else:
            word = "solved" if good else "not solved"
        wrong = good if control else not good and (fails or bool(SOLVED.fullmatch(name)))
        bad += wrong
        print(f"{name:16s} D {r['D']:>10s} M {r['M']:3s} cut {r['cut']:6s} out {r['left_out']:>3s} constraint {r['constraint']:8s} "
              f"difference {r['measured_difference'] or '-':10s} estimate {r['first_order_estimate'] or '-':8s} {r['seconds']:>8s} s {r['memory_MB']:>5s} MB  {word}")
    for name in NEEDED:
        if name not in last:
            bad += 1
            print(f"{name}: no log")
    if "--write" in opts and not bad:
        with open(OUT, "w", newline="") as f:
            w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"{len(rows)} rows to {os.path.relpath(OUT, ROOT)}")
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


# the runs the note calls solved, those that must be there, and the controls without a --mutate
SOLVED = re.compile(r"dirs40|d40M48r_qd|d100_dd|own_[\d.]+(_p|_24|_48)?_qd")
NEEDED = ["dirs40", "d100_dd"] + [f"own_{d}_qd" for d in ("15.5", "17.629495", "18.437126", "20.043653", "21.912601")]
FAR = ["far20_dd"]

if __name__ == "__main__":
    sys.exit(main())
