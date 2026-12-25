#!/usr/bin/env python3
"""The time rtshoot and Gundlach's form S (hp/form_s.py) take at the same D, solver/rt/data/rt_vs_gundlach_seconds.csv, and
the digits rtshoot would need at larger D (notes/RT_LARGE_D.md). Needs multidouble's package (requirements-dd.txt).

    python3 solver/rt/rt_vs_gundlach.py RAW [--write] [--mutate=ref|sigma]

RAW is folder I1328-large-dh610 of the raw-data repository: bench/NAME/run.log of each run (form S's failed jumps are left
out), and log/dirs_n_D.csv, the singular directions of the walk's states. One row per run and stage, 4 threads on the
same 4 performance cores:

    stage              guess: Delta before any solve; pinned: form S with p1's harmonics 5 to 13 held at the guess's
                       values; released: the same with the harmonics up to the named one solved for; cut: rtshoot
    seconds_to_1e-12   from the program's start to the first solved Delta within 1e-12 of hp/data/delta_all.csv
    seconds_end        to the end of the stage; steps counts Newton's steps to there (for a release, its outer steps)
    difference         Delta minus the table's

The fit, solver/rt/data/rt_digits_needed.csv: log10 of the singular values of the harmonics 0.5 and 1.5 of omega_4 at the
center, last node 0.9, for D 60 to 100, in the shapes a + b D and a + b D + c ln D. The rows past D 100 are an
extrapolation, with the walk's own value beside them where it has one. The gap between the shapes is no error bar.

solver/rt/data/rt_weak_by_harmonic.csv: from D 100, the smallest singular value among those led by mu and by each harmonic
of omega_4 at the center, for the last nodes 0.9, 0.8 and 0.7. Harmonics from 3.5 up are at quad-double's floor from D 122 at 0.9. D 140 at 0.8
is left out: its state is 7e-10 off, which raises mu's value from 1.9e-26 to 3.4e-23.

Exits 1 when a run called solved misses the table by 1e-11, one called not solved is within it, or a fit misses a
value by a factor 10. The controls must exit 1: ref moves the table by 1e-10, sigma scales one singular value by 1e3."""
import csv
import glob
import json
import os
import re
import sys
from datetime import datetime

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path[:0] = [os.path.join(ROOT, "hp"), os.path.join(ROOT, "solver", "proof")]
import dd_parts  # noqa: E402
import la  # noqa: E402

OUT = os.path.join(HERE, "data", "rt_vs_gundlach_seconds.csv")
WEAK = os.path.join(HERE, "data", "rt_weak_by_harmonic.csv")
DIGITS = os.path.join(HERE, "data", "rt_digits_needed.csv")
COLUMNS = ["run", "form", "stage", "D", "M", "precision", "threads", "seconds_to_1e-12", "seconds_end", "steps", "memory_MB", "Delta",
           "difference", "state"]
BAR = 1e-12
mp.mp.dps = 40


def table(D):
    with open(os.path.join(ROOT, "hp", "data", "delta_all.csv")) as f:
        return next(dd_parts.total(r) for r in csv.DictReader(f) if dd_parts.D_exact(r) == D)


def clock(text):
    return datetime.strptime(text[:8], "%H:%M:%S")


def seconds(a, b):
    return (clock(b) - clock(a)).total_seconds() % 86400


class Run:
    def __init__(self, folder, ref_of):
        self.name = os.path.basename(folder)
        self.text = open(os.path.join(folder, "run.log")).read()
        self.lines = self.text.splitlines()
        self.start = re.search(r"\d+-\d+-\d+ (\d\d:\d\d:\d\d)", self.text)[1]
        self.ref_of = ref_of
        self.rows = []

    def add(self, form, stage, D, precision, first, end, steps, mb, delta, state):
        diff = mp.mpf(delta) - self.ref_of(D)
        self.rows.append(dict(zip(COLUMNS, [self.name, form, stage, D, 32, precision, 4, first, end, steps, mb, delta[:28],
                                            mp.nstr(diff, 3), state])))

    def rt(self):
        first, steps, delta, guess = "", 0, None, None
        D = int(re.search(r"done: D (\d+)", self.text)[1])
        for s in self.lines:
            steps += " step " in s and "|dz|" in s
            if guess is None and (m := re.search(r"step 0: .*Delta (\S+);", s)):
                guess = m[1]
            if m := re.search(r"^(\S+) stage \S+ done: .*?Delta (\S+);", s):
                delta = m[2]
                if first == "" and abs(mp.mpf(delta) - self.ref_of(D)) <= BAR:
                    first = seconds(self.start, m[1])
        wall, kb = re.search(r"wall (\S+) .*rss_kb (\d+)", self.text).groups()
        solved = "\nCommand exited" not in self.text and "NOT done" not in self.text and "non-zero" not in self.text
        self.add("RT", "guess", D, "quad-double", "", "", 0, "", guess, "not solved for")
        self.add("RT", "cut", D, "quad-double", first, round(float(wall)), steps, round(int(kb) / 1000), delta, "solved" if solved else "not solved")

    def gundlach(self, folder):
        jump = [json.loads(s) for s in open(os.path.join(folder, "jump_s.jsonl"))]
        D = int(float(jump[0]["D_str"]))
        near = lambda d: abs(mp.mpf(d) - self.ref_of(D)) <= BAR
        guess = re.search(r"start: max \|F\| \S+, Delta (\S+)", self.text)[1]
        self.add("Gundlach", "guess", D, "double-double", "", "", 0, "", guess, "not solved for")
        its = [r for r in jump if "it" in r]
        info = [eval(s, {"nan": float("nan")}) for s in self.lines if s.startswith("{'rc'")]
        end = re.search(r"rc (\d) of jump (\S+)", self.text)
        first = next((seconds(self.start, r["utc"][11:]) for r in its if near(r["Delta"])), "")
        self.add("Gundlach", "pinned", D, "double-double", first, seconds(self.start, end[2]), len(its), info[0]["peak_mb"], its[-1]["Delta"],
                 "solved" if "  converged; Delta" in self.text else "not solved")
        steps, delta, at = len(its), its[-1]["Delta"], None
        for s in self.lines:
            if m := re.search(r"h\d+ outer \d+ \(.*starts (\S+) UTC", s):
                at = m[1]
            if m := re.search(r"lam (\S+), Delta (\S+) \((\S+) s\)", s):
                if float(m[1]) > 0:
                    steps, delta = steps + 1, m[2]
                    if first == "" and near(delta):
                        first = seconds(self.start, at) + float(m[3])
            if (m := re.search(r"h(\d+) outer.*: released", s)) and at:
                took = re.findall(r"\((\d+) s\)", s)
                till = seconds(self.start, at) + float(took[-1] if took else 0)
                self.add("Gundlach", f"released to {m[1]}", D, "double-double", first, till, steps, info[1]["peak_mb"] if len(info) > 1 else "",
                         delta, "solved")


def weakest(raw):
    """The smallest singular value led by mu and by each harmonic of d4(0), at every D from 100 and every last node."""
    rows = []
    names = [(0.7, "100", "dirs_L0.7_100.csv")]
    for f in glob.glob(os.path.join(raw, "log", "dirs_n_*.csv")):
        if (m := re.fullmatch(r"dirs_n_([\d.]+?)(?:_L(0\.\d))?\.csv", os.path.basename(f))) and m[0] != "dirs_n_140_L0.8.csv":
            names += [(float(m[2] or 0.9), m[1], m[0])] if float(m[1]) >= 100 else []
    for last, D, name in sorted(names, key=lambda x: (float(x[1]), -x[0])):
        found = {}
        for r in csv.DictReader(open(os.path.join(raw, "log", name))):
            if m := re.match(r"-?[\d.]+ (?:(mu)|d4\(0\) harmonic ([\d.]+));", r["unknowns"]):
                k = m[1] or m[2]
                found[k] = min(float(r["sigma"]), found.get(k, 1.0))
        rows += [dict(D=D, last_node=last, direction=k, sigma=f"{found[k]:.2e}")
                 for k in sorted(found, key=lambda k: -1 if k == "mu" else float(k))]
    return rows


def fits(raw, mutate):
    sigma = {0.5: {}, 1.5: {}}
    for f in glob.glob(os.path.join(raw, "log", "dirs_n_*.csv")):
        m = re.fullmatch(r"dirs_n_([\d.]+)\.csv", os.path.basename(f))
        if not m or float(m[1]) < 60:
            continue
        for r in csv.DictReader(open(f)):
            for h, v in sigma.items():
                if re.match(rf"-?[\d.]+ d4\(0\) harmonic {h};", r["unknowns"]):
                    v[float(m[1])] = min(float(r["sigma"]), v.get(float(m[1]), 1.0))
    bad, rows = False, []
    for h, v in sigma.items():
        D = np.array([d for d in sorted(v) if d <= 100])
        y = np.log10([v[d] for d in D])
        if mutate == "sigma":
            y[len(y) // 2] += 3
        for name, base in (("a + b D", lambda d: [1.0, d]), ("a + b D + c ln D", lambda d: [1.0, d, np.log(d)])):
            A = np.array([base(d) for d in D])
            c = np.asarray(la.lstsq(A, y)[0]).ravel()
            miss = np.abs(A @ c - y).max()
            bad |= miss > 1
            rows += [dict(harmonic=h, shape=name, D=d, log10_sigma=f"{np.dot(base(d), c):.1f}",
                          measured=f"{np.log10(v[d]):.1f}" if d in v else "", largest_miss=f"{miss:.2f}")
                     for d in (100.0, 130.0, 150.0, 250.0, 1000.0)]
    for r in rows:
        print(*r.values())
    return bad, rows


def main():
    kw = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(pos) != 1:
        sys.exit(__doc__)
    refs, moved = {}, 1e-10 if kw.get("mutate") == "ref" else 0

    def ref_of(D):
        if D not in refs:
            refs[D] = table(D) + moved
        return refs[D]

    rows = []
    for log in sorted(glob.glob(os.path.join(pos[0], "bench", "*", "run.log"))):
        folder = os.path.dirname(log)
        run = Run(folder, ref_of)
        if "rc 0 of jump" in run.text:
            run.gundlach(folder)
        elif "rss_kb" in run.text:
            run.rt()
        rows += run.rows
    if not rows:
        sys.exit("no bench/*/run.log in " + pos[0])
    bad = False
    for r in rows:
        print(" ".join(f"{str(r[c]):>{w}}" for c, w in zip(COLUMNS, (13, 8, 14, 5, 3, 13, 2, 8, 7, 3, 5, 28, 10, 14))))
        if r["state"] != "not solved for" and r["stage"] != "pinned" and not r["stage"].endswith((" 5", " 7")):
            bad |= (abs(float(r["difference"])) < 1e-11) != (r["state"] == "solved")
    missed, digits = fits(pos[0], kw.get("mutate"))
    bad |= missed
    weak = weakest(pos[0])
    for r in weak:
        print(*r.values())
    if "write" in kw and not bad:
        for path, table_rows in ((OUT, rows), (DIGITS, digits), (WEAK, weak)):
            with open(path, "w", newline="") as f:
                w = csv.DictWriter(f, list(table_rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(table_rows)
            print("wrote", os.path.relpath(path, ROOT))
    sys.exit(int(bad))


if __name__ == "__main__":
    main()
