#!/usr/bin/env python3
"""Delta of the third echoing solution, and of the control that repeats the second, after each stage, from the saved states of #1326.

The columns, the stages and the two options are second_solution_csv.py's. second_control is the second solution solved again
by the same route as the third, third the solution at the zero Z1 of the M = 7 selection rule (third_solution_slopes.py).
At D 1291 harmonic 13 of third is not released: its first step would move Delta by about 1e-9.
Its harmonics 9 and 11 were released under --ddelta 1, so their last steps (dDelta -5.3e-13 and -5.2e-11) are not taken.
From D 896 down harmonic 13 is not released: its first step (3.97e-8 at D 896, 2.93e-6 at D 300) is above the walk's limit of
1e-8, and would move Delta by 1.5e-10 to 3.1e-9. At D 250 harmonic 3 is released too, from the guess, with no held solve. D 425.1 is the point between 519 and 360 that the walk added when D 360
did not release. From D 220 down the start is the polynomial through the solved states (walk_z1p). D 88.9 is the half step
the walk added when D 80 did not release from D 100. At D 896
harmonic 11 was released in its own run at --tol 1e-44 (walk_own.sh).

error and error_is are on each D's last row of third, the one with harmonics to 11 released and 13 held: the size of the
first-order change of Delta from freeing harmonic 13 at the held solution (form_s.py jump --held 1 --kfreeze 13, in
noise_z1/D<D>_kf13, else disc_z1/D<D>, else the first step of the full solve below, which is the same number; open where
there is none yet). It is not a bound. At D 1291 the first step of a release of harmonic 13 gave
-9.7e-10 with a quad-double Jacobian against this solve's +1.79e-9; the larger size is stored.

Where h13_z1/D<D>_full has an end state, a further row has harmonic 13 free, from a full solve of harmonics 1 to 13
(form_s.py jump --kfreeze 13), and is the value to use at that D. Such a solve stops at its floor above --tol, so F is the
residual it stopped at and note says so. Its error is the larger of the first Newton step of the same solve with harmonic
15 free (h15_z1/D<D>_full) and the largest change of Delta among the harmonic 13 solve's steps after the second, which are
steps at the floor. It is not a bound, and open where there is no harmonic 15 solve. The harmonic 15 solve's own end state
is a last row, released 15, with error open: nothing frees harmonic 17. It moves Delta by up to 7.0e-9 at D 47 to 80, by
2.6e-9 at D 300, and by less than 1e-15 at D 250 and from 360 up. At D 300 and 1291 the harmonic 13 shift from held is larger
than at a smaller D, unlike at every other D from 250 up. The two full solve rows at those D have error open and say so: the
cause is not known. A full solve from the held state at D 300 with harmonic 15 free did not converge in 12 steps
(h15_from_held/D300_full), so it decides nothing.

    python3 third_solution_csv.py RAW/I1326-mm5/third --csv=data/third_solution.csv
    python3 third_solution_csv.py RAW/I1326-mm5/third --check=data/third_solution.csv [--mutate=low]

--check exits 1 when a row of the raw states differs from the table's; --mutate=low drops the lowest-order parts and must fail.
"""
import os
import re

import second_solution_csv as s

ALL = (3, 5, 7, 9, 11, 13)
s.SOURCES = [
    ("second_control", "1291", [("second_D1291", ALL)]),
    ("third", "1291", [("z1_D1291", ALL[:-1])]),
    ("third", "896", [("walk_z1/D896", ALL[:-2]), ("walk_z1/D896_h11tol", (11,))]),
    ("third", "747", [("walk_z1/D747", ALL[:-1])]),
    ("third", "519", [("walk_z1/D519", ALL[:-1])]),
    ("third", "425.1", [("walk_z1/D425.1", ALL[:-1])]),
    ("third", "360", [("walk_z1/D360", ALL[:-1])]),
    ("third", "300", [("walk_z1/D300", ALL[:-1])]),
    ("third", "250", [("walk_z1/D250", ALL[:-1])]),
    ("third", "220", [("walk_z1p/D220", ALL[:-1])]),
    ("third", "200", [("walk_z1p/D200", ALL[:-1])]),
    ("third", "170", [("walk_z1p/D170", ALL[:-1])]),
    ("third", "140", [("walk_z1p/D140", ALL[:-1])]),
    ("third", "120", [("walk_z1p/D120", ALL[:-1])]),
    ("third", "100", [("walk_z1p/D100", ALL[:-1])]),
    ("third", "88.9", [("walk_z1p/D88.9", ALL[:-1])]),
    ("third", "80", [("walk_z1p/D80", ALL[:-1])]),
    ("third", "73", [("walk_z1p/D73", ALL[:-1])]),
    ("third", "68", [("walk_z1p/D68", ALL[:-1])]),
    ("third", "63", [("walk_z1p/D63", ALL[:-1])]),
    ("third", "58", [("walk_z1p/D58", ALL[:-1])]),
    ("third", "54", [("walk_z1p/D54", ALL[:-1])]),
    ("third", "50", [("walk_z1p/D50", ALL[:-1])]),
    ("third", "47", [("walk_z1p/D47", ALL[:-1])]),
]
s.__doc__ = __doc__
s.COLS = s.COLS + ["error", "error_is", "note"]
FULL_IS = "size of the harmonic-15 step or the floor step, whichever is larger; not a bound"
ERROR_IS = "the omitted harmonic's first-order step, not a bound"
stage_rows = s.rows


def error(raw, sol, D):
    if sol != "third":
        return ""
    folder = next(f for so, d, src in s.SOURCES if (so, d) == (sol, D) for f, _ in src)
    held = r"the full system .*first-order dDelta ([+-][0-9.]+e[+-][0-9]+)"
    full = r"  it 0: .*?dDelta ([+-][0-9.]+e[+-][0-9]+)"
    for run, pattern in ((f"noise_z1/D{D}_kf13", held), (f"disc_z1/D{D}", held), (f"h13_z1/D{D}_full", full)):
        log = os.path.join(raw, run, "jump.log")
        if os.path.exists(log):
            with open(log) as f:
                m = re.search(pattern, f.read())
            if m:
                return f"{abs(float(m[1])):.2e}"
    return "open"


def log_value(path, pattern):
    with open(path) as f:
        m = re.search(pattern, f.read())
    if m is None:
        raise SystemExit(f"{path}: no {pattern}")
    return m[1]


def full_end(raw, D, kf):
    log = os.path.join(raw, f"h{kf}_z1/D{D}_full/jump.log")
    if not os.path.exists(log):
        return False
    with open(log) as f:
        return "end state" in f.read()


def full_row(raw, D, parts, held, kf):
    folder = os.path.join(raw, f"h{kf}_z1/D{D}_full")
    log = os.path.join(folder, "jump.log")
    d, meta, amp = s.state(os.path.join(folder, f"jump_s_D{float(D):.4f}.npz"), parts)
    F = float(log_value(log, r"end state: od max \|F\| ([0-9.e+-]+?);"))
    with open(log) as f:
        text = f.read()
    note, floor = "full solve", 0.0
    if "NOT converged" in text:
        floor = max((abs(float(v)) for v in re.findall(r"  it (?:[2-9]|[1-9][0-9]+): .*?dDelta ([+-][0-9.]+e[+-][0-9]+)", text)),
                    default=0.0)
        note += f", stopped at its floor; steps there move Delta by up to {floor:.1e}"
    next_log = os.path.join(raw, f"h15_z1/D{D}_full/jump.log")
    err = "open"
    if kf == 13 and full_end(raw, D, 15):
        h15 = abs(float(log_value(next_log, r"  it 0: .*?dDelta ([+-][0-9.]+e[+-][0-9]+)")))
        err = f"{max(h15, floor):.2e}"
        note += f", harmonic-15 step {h15:.1e}"
    step = s.mp.nstr(d - s.mp.mpf(held), 4)
    return ["third", D, str(meta["M"]), str(kf), s.mp.nstr(d, 40, strip_zeros=False), step, "", f"{F:.3e}", str(meta["ks"]),
            str(meta["kc"]), s.mp.nstr(amp, 20), err, "" if err == "open" else FULL_IS, note]


def flag_out_of_line(out):
    """Mark the full solves of a D from 250 up whose harmonic-13 shift from held is larger than at a smaller D."""
    shifts = sorted((float(r[1]), abs(float(r[5])), r[1]) for r in out
                    if r[0] == "third" and r[3] == "13" and float(r[1]) >= 250)
    least, bad = float("inf"), set()
    for _, shift, D in shifts:
        if shift > least:
            bad.add(D)
        else:
            least = shift
    for r in out:
        if r[0] == "third" and r[1] in bad and r[3] in ("13", "15"):
            r[11], r[12] = "open", ""
            r[13] += "; out of line: the harmonic-13 shift exceeds that at a smaller D"
    return out


def rows(raw, parts):
    out = stage_rows(raw, parts)
    last = {(r[0], r[1]): i for i, r in enumerate(out)}
    errors = [error(raw, r[0], r[1]) if last[r[0], r[1]] == i else "" for i, r in enumerate(out)]
    out = [r + [e, ERROR_IS if e not in ("", "open") else "", ""] for r, e in zip(out, errors)]
    for sol, D, _ in s.SOURCES:
        if sol != "third" or not full_end(raw, D, 13):
            continue
        i = max(i for i, r in enumerate(out) if (r[0], r[1]) == ("third", D))
        held = out[i][4]
        out.insert(i + 1, full_row(raw, D, parts, held, 13))
        if full_end(raw, D, 15):
            out.insert(i + 2, full_row(raw, D, parts, held, 15))
    return flag_out_of_line(out)


s.rows = rows

if __name__ == "__main__":
    s.main()
