#!/usr/bin/env python3
"""Delta of the second echoing solution and of its control after each stage, from the saved states of #1326.

The stages of a point are the held solve (harmonics 5 and up at their seeds), then harmonics 5, 7, ... released one by one.
SOURCES names the folder of each, relative to I1326-win2. known is the control, second the solution at the second zero of S_1.
Harmonics above `released` are held, at 0 past 13, so a row's residual F does not bound their effect on Delta: `step`, the
change from the stage before, shows it. Below D 300 harmonic 3 of p1 is released in the first stage too (h3first), and the last
stage is a new solve with more terms of the horizon series, so its step holds that change as well. `held_step` is the first-order
change of Delta from freeing the held harmonics up to 13, stored with each held solve. A is sqrt(D - 2) times the size of p1's
first harmonic, which tends to the inner problem's amplitude.

    python3 second_solution_csv.py RAW/I1326-win2 --csv=data/second_solution.csv
    python3 second_solution_csv.py RAW/I1326-win2 --check=data/second_solution.csv [--mutate=low]

--check exits 1 when a row of the raw states differs from the table's; --mutate=low drops the lowest-order parts and must fail.
"""
import csv
import glob
import json
import os
import re
import sys

import mpmath as mp
import numpy as np

COLS = ["solution", "D", "M", "released", "Delta", "step", "held_step", "F", "ks", "kc", "A"]
PARTS = ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7")
LOW, TOP = (3, 5, 7, 9), (11, 13)
# the folders of each point's stages. Several points were solved again with a longer horizon series (d275k, D250k, h13fin) or from a better start
SOURCES = [
    ("known", "1291", [("known_D1291", None)]),
    ("known", "896", [("walk_known/D896", None)]),
    ("known", "747", [("walk_known/D747", None)]),
    ("second", "8000", [("second8q_D8000", None)]),
    ("second", "2000", [("../I1326-surface/second_D2000", None), ("../I1326-surface/B_tail/rel", None)]),
    ("second", "1291", [("second_D1291", None)]),
    ("second", "896", [("walk_second/D896", None)]),
    ("second", "747", [("walk2_second/D747", None)]),
    ("second", "519", [("walk2_second/D519", LOW), ("walk3_second/D519", TOP), ("../I1326-surface/C_tail/D519/rel", None)]),
    ("second", "360", [("walk3_second/D360", None), ("../I1326-surface/C_tail/D360/rel", None)]),
    ("second", "300", [("walk3_second/D300", (3,)), ("d275k/D300", (5, 7, 9, 11, 13)), ("../I1326-surface/C_tail/D300/rel", None)]),
    ("second", "275", [("near250/D275", (3,)), ("d275k/D275", (5, 7, 9, 11, 13))]),
    ("second", "262", [("h3first/D262", (3, 5, 7, 9, 11)), ("h13fin/D262", (13,))]),
    ("second", "250", [("near250/D250k", None)]),
    ("second", "240", [("h3first/D240", (3, 5, 7, 9, 11)), ("h13fin/D240", (13,))]),
]


def state(path, parts=PARTS):
    """(Delta, meta, A): Delta, the last unknown, is the exact sum of its parts; A = sqrt(D - 2) |first harmonic of p1|, p1 being the first M unknowns"""
    d = np.load(path)
    meta = json.loads(str(d["meta"]))
    M = int(meta["M"])
    with mp.workprec(64 * 53):
        z = [mp.fsum(mp.mpf(float(d[k][i])) for k in parts if k in d) for i in (*range(M), -1)]
    c = mp.fsum(z[j] * mp.expjpi(-mp.mpf(j) / M) for j in range(M)) * 2 / M
    return z[M], meta, abs(c) * mp.sqrt(mp.mpf(str(meta["D"])) - 2)


def residuals(folder):
    """harmonic -> max |F| of its accepted solve"""
    out = {}
    for f in glob.glob(os.path.join(folder, "release_ls.jsonl")):
        for line in open(f):
            r = json.loads(line)
            if r.get("done"):
                out[r["harm"]] = r["F"]
    return out


def stages(folder, harms):
    """[(harmonic, state's path)] of one folder, in the order of the solve; the held solve is stage 3"""
    st = []
    for p in glob.glob(os.path.join(folder, "**", "*_D*.npz"), recursive=True):
        m = re.fullmatch(r"(jump_s|release_ls_h(\d+))_D[0-9.]+\.npz", os.path.basename(p))
        h = m and int(m[2] or 3)
        if m and (harms is None or h in harms):
            st.append((h, "tail" in os.path.dirname(p), p))
    return [(h, p) for h, _, p in sorted(st)]


def rows(raw, parts):
    out = []
    for sol, D, sources in SOURCES:
        prev = None
        for folder, harms in sources:
            st = stages(os.path.join(raw, folder), harms)
            if {h for h, _ in st} < set(harms or [3]):
                sys.exit(f"{folder}: a stage is missing")
            for h, p in st:
                d, meta, amp = state(p, parts)
                f = residuals(os.path.dirname(p)).get(h)
                out.append([sol, D, str(meta["M"]), str(h), mp.nstr(d, 40, strip_zeros=False), "" if prev is None else mp.nstr(d - prev, 4),
                            f"{meta['full_dDelta_first_order']:.3e}" if h == 3 and "full_dDelta_first_order" in meta else "",
                            "" if f is None else f"{f:.3e}", str(meta["ks"]), str(meta["kc"]), mp.nstr(amp, 20)])
                prev = d
    return sorted(out, key=lambda r: (float(r[1]), r[0]))


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    if len(pos) != 1 or not ({"csv", "check"} & set(opt)):
        sys.exit(__doc__)
    mp.mp.dps = 60
    got = rows(pos[0], PARTS[:2] if opt.get("mutate") == "low" else PARTS)
    if not got:
        sys.exit(f"no run folder in {pos[0]}")
    if "csv" in opt:
        with open(opt["csv"], "w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([COLS] + got)
        print(f"{len(got)} rows -> {opt['csv']}")
        return
    old = list(csv.reader(open(opt["check"])))[1:]
    bad = [i for i in range(max(len(old), len(got))) if old[i:i + 1] != got[i:i + 1]]
    print(f"{'FAIL' if bad else 'PASS'}: {len(got)} rows from the states, {len(old)} in the table, {len(bad)} differ")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
