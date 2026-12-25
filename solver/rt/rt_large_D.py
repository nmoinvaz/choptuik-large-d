#!/usr/bin/env python3
"""The tables of rtshoot's solves at large D, solver/rt/data/rt_large_D.csv and rt_constants.csv, from their logs
(notes/RT_LARGE_D.md).

    python3 solver/rt/rt_large_D.py LOGS [--write] [--mutate=ref|dirs]

LOGS is log/ of folder I1328-large-dh610 of the raw-data repository: cut_NAME.log of each `rtshoot newton --cut=...`,
dirs_*.csv of its --dirs. One row per stage of the cut. undetermined is left_out at the lowest cut so far: the
directions that still carry the start's values (a last cut above the others leaves more out for its own step).
measured_difference is Delta minus hp/data/delta_all.csv's at the same D (D_exact there), empty where that table has no
such D. cut_spread, at a log's last stage, is Delta's largest minus its smallest value over the three lowest cuts.
first_order_estimate, also there, sums over the undetermined directions |pull on Delta| times the smaller of |residual /
singular value|, the step the equations ask for, and the state's own component along the direction: an estimate of what
they could still change, not an enclosure of the error. Past D 70 the residual is quad-double's rounding, so the estimate
is that rounding over the singular value, and far too large. seconds and memory_MB are of the whole run, 4 threads on a
machine shared with other jobs. Quad-double solves made with the constants of D rounded to double-double are left out.

rt_constants.csv has Delta of both kinds of quad-double solve at one D and M: Delta_dd_constants with those rounded
constants, Delta with constants of the solve's own precision, change the first minus the second.

Prints the last stage of every log. Exits 1 when a run called a solve misses delta_all.csv by 1e-12 or more, has a
constraint of 1e-12 or more, or did not end, or when the constants change Delta by 1e-17 or less at D 40.020065. The
controls are the runs made with --mutate, those with nothing left out (--cut=1e-90), the start from farther points
(far20), the walk's D 140, where mu itself is left out, and the first round of the loop at D 140, where harmonics 0.5
and 1.5 are: it exits 1 when one passes. The script's own controls must exit 1: ref moves the reference by 2e-12, dirs
reads the controls as solves."""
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
CONSTANTS = os.path.join(HERE, "data", "rt_constants.csv")
# the programs whose constants have the solve's precision
NEW = ("n", "q", "r", "s", "t", "u", "w", "x", "y", "z")
COLUMNS = ["log", "start", "control", "D", "M", "precision", "cut", "left_out", "undetermined", "F", "constraint", "top_harmonics", "Delta",
           "measured_difference", "ref_err", "cut_spread", "first_order_estimate", "stage_ends", "seconds", "memory_MB"]
STAGE = re.compile(r"^stage (\S+) (done|NOT done): D (\S+) M (\d+), (\d+) left out, \|F\| (\S+); Delta (\S+); constraint (\S+), "
                   r"top quarter of harmonics (\S+),")
BOUND = 1e-12


def references():
    ref = {}
    with open(os.path.join(ROOT, "hp", "data", "delta_all.csv")) as f:
        for r in csv.DictReader(f):
            ref[float(dd_parts.D_exact(r))] = (dd_parts.D_exact(r), dd_parts.total(r), r["err"])
    return ref


def missing(folder, text, count):
    m = re.search(r"--dirs=(\S+)", text)
    p = os.path.join(folder, os.path.basename(m.group(1))) if m else ""
    if not os.path.isfile(p):
        return ""
    with open(p) as f:
        rows = list(csv.DictReader(f))
    if "missing_Delta" not in rows[0]:
        return ""
    rows.sort(key=lambda r: float(r["sigma"]))
    size = [[abs(float(r[k])) for k in ("dDelta", "missing_step", "component")] for r in rows[:count]]
    return "%.1e" % sum(pull * min(step, own) for pull, step, own in size)


def spread(stages):
    low = {float(s[0]): mp.mpf(s[6]) for s in stages}
    d = [low[c] for c in sorted(low)[:3]]
    return mp.nstr(max(d) - min(d), 2)


def program(text):
    m = re.search(r" rtshoot-(\w+) newton ", text.split("\n", 1)[0])
    return m.group(1) if m else ""


def constants(folder):
    found = {}
    for p in sorted(glob.glob(os.path.join(folder, "cut_*_qd.log"))):
        with open(p) as f:
            text = f.read()
        m = re.search(r"^SOLVED.* D (\S+) Delta (\S+) M (\d+);", text, re.M)
        if m and re.fullmatch(r"cut_(own|w|n)_[\d.]+_qd\.log", os.path.basename(p)):
            found[(m[1], m[3], program(text) in NEW)] = m[2]
    rows = []
    for d, m, new in sorted(found, key=lambda k: (float(k[0]), k[1])):
        if new and (d, m, False) in found:
            a, b = found[(d, m, False)], found[(d, m, True)]
            rows.append(dict(D=d, M=m, Delta_dd_constants=a, Delta=b, change=mp.nstr(mp.mpf(a) - mp.mpf(b), 2)))
    return rows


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
        if "--prec=q" in first and program(text) not in NEW:
            continue
        control = " ".join(re.findall(r"--(?:mutate|perturb)=\S+", first))
        lowest, least = 1.0, 0
        for k, (cut, ends, d, m, out, fmax, delta, c, top) in enumerate(stages):
            at_end = k == len(stages) - 1
            if float(cut) < lowest:
                lowest, least = float(cut), int(out)
            diff = err = ""
            if float(d) in ref:
                exact, value, err = ref[float(d)]
                if exact == Fraction(float(d)):
                    diff = mp.nstr(mp.mpf(delta) - value - shift, 3)
                else:
                    err = ""
            rows.append(dict(zip(COLUMNS, [
                os.path.basename(p)[4:-4], os.path.basename(first.split()[4]), control, d, m,
                "quad-double" if "--prec=q" in first else "double-double", cut, out, least, fmax, c, top, delta, diff, err,
                spread(stages) if at_end else "", missing(folder, first, least) if at_end else "", ends, end.group(1),
                "%.0f" % (int(end.group(2)) / 1024)])))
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
        print(f"{name:16s} D {r['D']:>10s} M {r['M']:3s} cut {r['cut']:6s} undetermined {r['undetermined']:>3d} constraint {r['constraint']:8s} "
              f"difference {r['measured_difference'] or '-':10s} spread {r['cut_spread']:8s} "
              f"estimate {r['first_order_estimate'] or '-':8s} {r['seconds']:>8s} s {r['memory_MB']:>5s} MB  {word}")
    for name in NEEDED:
        if name not in last:
            bad += 1
            print(f"{name}: no log")
    both = constants(args[0])
    for r in both:
        print("D {D:>10s} M {M}: Delta {Delta_dd_constants} with constants in double-double, {Delta} without, change {change}".format(**r))
    bad += not any(r["D"] == "40.020065" and abs(float(r["change"])) > 1e-17 for r in both)
    if "--write" in opts and not bad:
        with open(OUT, "w", newline="") as f:
            w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        with open(CONSTANTS, "w", newline="") as f:
            w = csv.DictWriter(f, list(both[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(both)
        print(f"{len(rows)} rows to {os.path.relpath(OUT, ROOT)}, {len(both)} to {os.path.relpath(CONSTANTS, ROOT)}")
    print("FAIL" if bad else "PASS")
    return 1 if bad else 0


# the runs the note calls solved, those that must be there, and the controls without a --mutate
SOLVED = re.compile(r"d100_(dd|mapped_qd)|n_[\d.]+(_p|_d|_e|_low|_24|_48)?_qd|n_140_c1_strong")
NEEDED = ["d100_dd", "d100_mapped_qd"] + [f"n_{d}_qd" for d in ("15.5", "20.043653", "30.464812", "40.020065", "63.70336", "100")] + ["n_140_c1_strong"]
FAR = ["far20_dd", "n_140_qd", "n_140_r1_strong"]

if __name__ == "__main__":
    sys.exit(main())
