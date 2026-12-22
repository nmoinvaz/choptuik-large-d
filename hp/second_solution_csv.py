#!/usr/bin/env python3
"""Delta of the second echoing solution and of its control after each stage, from the saved states of #1326.

A run's folder is <which>_D<D>/ (known: the control, second: the solution at the second zero of S_1). Its stages are the held
solve (harmonics 5 and up at their seeds), then harmonics 5, 7, ... released one by one. Harmonics above `released` are held,
at 0 past 13, so a row's residual F does not bound their effect on Delta: `step`, the change from the stage before, shows it.
walk_<which>/D<D>/ holds the same stages at the points of the walk down from D 1291 (hp/second_walk.py's starts); `held_step` is
the first-order change of Delta from freeing the held harmonics up to 13, stored with each held solve.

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

COLS = ["solution", "D", "M", "released", "Delta", "step", "held_step", "F", "ks", "kc"]
PARTS = ("zh", "zl", "z2", "z3", "z4", "z5", "z6", "z7")


def state(path, parts=PARTS):
    """(Delta, meta): Delta, the last unknown, is the exact sum of its parts"""
    d = np.load(path)
    with mp.workprec(64 * 53):
        return mp.fsum(mp.mpf(float(d[k][-1])) for k in parts if k in d), json.loads(str(d["meta"]))


def residuals(folder):
    """harmonic -> max |F| of its accepted solve"""
    out = {}
    for f in glob.glob(os.path.join(folder, "release_ls.jsonl")):
        for line in open(f):
            r = json.loads(line)
            if r.get("done"):
                out[os.path.dirname(f), r["harm"]] = r["F"]
    return out


def rows(raw, parts):
    out = []
    folders = glob.glob(os.path.join(raw, "*_D*")) + glob.glob(os.path.join(raw, "walk_*", "D*"))
    for folder in sorted(folders):
        m = re.fullmatch(r"(?:walk_)?(known|second)[_/]D(\d+)", os.path.relpath(folder, raw).replace(os.sep, "/"))
        if not m:
            continue
        sub = "" if "walk_" in folder else "*"
        F, prev = residuals(os.path.join(folder, sub)), None
        held = glob.glob(os.path.join(folder, "jump" if sub else "", "jump_s_D*[0-9].npz"))
        rel = [p for p in glob.glob(os.path.join(folder, sub, "release_ls_h*_D*.npz")) if not p.endswith("_step.npz")]
        st = [(int(re.search(r"_h(\d+)_", os.path.basename(p)).group(1)), p) for p in rel]
        st = [(3, p) for p in held] + sorted(st, key=lambda s: (s[0], "tail" in os.path.dirname(s[1])))
        for h, p in st:
            d, meta = state(p, parts)
            f = F.get((os.path.dirname(p), h))
            out.append([m[1], m[2], str(meta["M"]), str(h), mp.nstr(d, 40, strip_zeros=False), "" if prev is None else mp.nstr(d - prev, 4),
                        f"{meta['full_dDelta_first_order']:.3e}" if h == 3 and "full_dDelta_first_order" in meta else "",
                        "" if f is None else f"{f:.3e}", str(meta["ks"]), str(meta["kc"])])
            prev = d
    return sorted(out, key=lambda r: (int(r[1]), r[0]))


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
