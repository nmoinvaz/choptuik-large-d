#!/usr/bin/env python3
"""hp/data/second_solution_low.csv: the second echoing solution below D 250, with the known solution beside it (#1326).

    python3 second_low_table.py LOWDIR OUT.csv [--known=RAWCLONE] [--check]   (LOWDIR: raw I1326-dh370/low)

One row per D with a released state in LOWDIR/walk/*/D<D>/release_ls_h<k>_D<D>.0000.npz (the highest k). Columns: D, Delta
(exact sum of the state's eight parts), F (max|F| of its .F.txt, else the last target residual of its release_ls.jsonl,
harmonics up to kfree free and the held one at its seed), M, kfree (the highest harmonic that took a step), held (the last
harmonic when it was released at its first outer step: it stays at the value of the start, since the Delta part of its
Newton step, held_step, is below --ddelta), A (|harmonic 1 of p1| sqrt(n), the scale_s variable), the known solution's
Delta_known and A_known at the same D, their differences, the real rates and the gauge rate of the scan in
LOWDIR/rates_D<D>/roots.csv (rootsS.csv at D 100; a real scan: complex pairs and double roots are not seen), and the
source. The known solution comes from RAWCLONE's I1098-mac-a (D 250) and I1177-win2 (D 74 to 215, at an off-grid D a cubic
in 1/n through the four nearest stored D); a D with neither has blanks. --check recomputes the table and exits 1 on any
entry that differs from OUT.csv; --mutate=delta (with --check) adds 1e-9 to every Delta and must fail.

err is the row's error and err_kind says which kind it is. The rows of the walk (M 32, harmonics 1 to 13 free) have 1e-10, the
estimate of SECOND_SOLUTION.md section 3, and at D 80, 65 and 44 the change of Delta when harmonics 15 to 21 were freed as well
(MEASURED). A row whose source starts with "report:" was typed from REPORT_1326d.md of wip/i1326-scan (2dd7f11eb), Gundlach's
form on a finer grid: M 64 to 96, all harmonics free, D 12 to 7. Its err is the change from the next smaller grid (M 64 minus
M 48, M 96 minus M 80), and for the two unconverged rows the spread of the iterates. Those rows have no A and no known
solution beside them. They are not recomputed: writing OUT.csv keeps them, and --check compares the walk rows only.
"""
import csv
import glob
import json
import math
import os
import re
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from octo_corrector import load_o  # noqa: E402

COLS = ["D", "Delta", "F", "M", "kfree", "held", "held_step", "A", "Delta_known", "A_known", "dDelta", "dA", "real_rates",
        "gauge_rate", "err", "err_kind", "source"]
ESTIMATE = ("1e-10", "estimate, harmonics 15 and up held at zero")
MEASURED = {80.0: "7e-12", 65.0: "2e-13", 44.0: "3e-11"}  # SECOND_SOLUTION.md section 3: harmonics 15 to 21 freed
TYPED = "report:"
KNOWN_250 = "I1098-mac-a/ladder_records/D250/release_ls_h31_D250.0000.npz"
KNOWN_LOW = "I1177-win2/below216_records/D{d}/record/release_ls_h25_D{f}.npz"


def delta_A(path):
    """(Delta as an mpf string, A, M, D) of an octo-double state"""
    z8, m = load_o(path)
    M, n = int(m["M"]), float(m["D_str"]) - 2.0
    with mp.workdps(60):
        f = [mp.fsum(mp.mpf(float(np.asarray(q)[i])) for q in z8) for i in range(M)]
        th = [mp.pi * j / M for j in range(M)]
        c = abs(sum(f[j] * mp.expj(-th[j]) for j in range(M)) * 4 / (2 * M))
        delta = mp.nstr(mp.fsum(mp.mpf(float(np.asarray(q)[-1])) for q in z8), 30)
        return delta, float(c) * math.sqrt(n), M, float(m["D_str"])


def known_at(clone, D):
    """(Delta, A) of the known solution at D, or None"""
    def get(rel):
        p = os.path.join(clone, rel)
        if not os.path.exists(p):
            return None
        d, a, _, _ = delta_A(p)
        return float(mp.mpf(d)), a
    if D == 250.0:
        return get(KNOWN_250)
    if not 74.0 <= D <= 215.0:
        return None
    if D == int(D):
        r = get(KNOWN_LOW.format(d=f"{D:.1f}", f=f"{D:.4f}"))
        if r:
            return r
    near = sorted(range(74, 216), key=lambda d: abs(d - D))
    pts = []
    for d in near:
        r = get(KNOWN_LOW.format(d=f"{d}.0", f=f"{d:.4f}"))
        if r:
            pts.append((d, r))
        if len(pts) == 4:
            break
    if len(pts) < 4:
        return None
    x = [1.0 / (d - 2.0) for d, _ in pts]
    return tuple(float(np.polyval(np.polyfit(x, [r[i] for _, r in pts], 3), 1.0 / (D - 2.0))) for i in (0, 1))


def free_state(f, k):
    """(kfree, held, held_step, F of the last target) of a released state from the release_ls.jsonl beside it: the highest
    harmonic that took a step, the harmonic held at its seed when the last one was released at its first outer step
    (nothing moved it), that step's Delta part, and the last target residual"""
    p = os.path.join(os.path.dirname(f), "release_ls.jsonl")
    if not os.path.exists(p):
        return k, "", "", ""
    recs = [json.loads(x) for x in open(p)]
    recs = [r for r in recs if "outer" in r]
    if not recs or recs[-1]["harm"] != k:
        return k, "", "", ""
    last = [r for r in recs if r["harm"] == k]
    if len(last) == 1 and last[0].get("done"):
        before = [r["harm"] for r in recs if r["harm"] != k]
        return (before[-1] if before else k), k, f"{last[0]['dDelta_full']:+.3e}", f"{last[0]['F']:.3e}"
    return k, "", "", f"{recs[-1]['F']:.3e}"


def rates(low, D):
    cands = (os.path.join(low, f"rates_D{D:g}", n) for n in ("roots.csv", "rootsS.csv"))
    p = next((q for q in cands if os.path.exists(q)), None)
    if p is None:
        return "", ""
    rows = [r for r in csv.DictReader(open(p)) if float(r["D"]) == D]
    real = ";".join(r["lam"][:18] for r in rows if r["name"] == "real rate")
    gauge = ";".join(r["lam"][:18] for r in rows if r["name"] == "gauge")
    return real, gauge


def table(low, clone, mutate=""):
    best = {}
    for f in glob.glob(os.path.join(low, "walk", "*", "D*", "release_ls_h*_D*.0000.npz")):
        m = re.search(r"release_ls_h(\d+)_D([\d.]+?)\.0000\.npz$", f)
        if m and os.path.basename(os.path.dirname(f)) == "D" + m.group(2):
            k, D = int(m.group(1)), float(m.group(2))
            if D not in best or k > best[D][0]:
                best[D] = (k, f)
    rows = []
    for D in sorted(best, reverse=True):
        k, f = best[D]
        delta, A, M, _ = delta_A(f)
        if mutate == "delta":
            delta = mp.nstr(mp.mpf(delta) + mp.mpf("1e-9"), 30)
        kfree, held, held_step, Fj = free_state(f, k)
        Ftxt = f[:-4] + ".F.txt"
        F = re.search(r"max\|F\| (\S+)", open(Ftxt).read()).group(1) if os.path.exists(Ftxt) else Fj
        kn = known_at(clone, D) if clone else None
        real, gauge = rates(low, D)
        rows.append(dict(D=f"{D:g}", Delta=delta, F=F, M=M, kfree=kfree, held=held, held_step=held_step, A=f"{A:.12f}",
                         Delta_known=f"{kn[0]:.15f}" if kn else "", A_known=f"{kn[1]:.12f}" if kn else "",
                         dDelta=f"{kn[0] - float(mp.mpf(delta)):.12f}" if kn else "",
                         dA=f"{kn[1] - A:.12f}" if kn else "", real_rates=real, gauge_rate=gauge,
                         err=MEASURED.get(D, ESTIMATE[0]),
                         err_kind="change when harmonics 15 to 21 are freed" if D in MEASURED else ESTIMATE[1],
                         source=os.path.relpath(f, low)))
    return rows


def typed_rows(out):
    """the rows of OUT.csv typed from the report, kept as they are"""
    if not os.path.exists(out):
        return []
    return [r for r in csv.DictReader(open(out)) if r["source"].startswith(TYPED)]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    low, out = args
    rows = table(low, o.get("known", ""), o.get("mutate", ""))
    if "check" in o:
        old = [r for r in csv.DictReader(open(out)) if not r["source"].startswith(TYPED)]
        bad = [(a["D"], k) for a, b in zip(rows, old) for k in COLS if str(a[k]) != b[k]]
        if len(rows) != len(old) or bad:
            print(f"FAIL: {len(rows)} rows against {len(old)} stored; differ: {bad[:6]}")
            sys.exit(1)
        print(f"OK: {len(rows)} rows equal {out}")
        return
    keep = typed_rows(out)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS)
        w.writeheader()
        w.writerows(rows + keep)
    print(f"{len(rows)} rows and {len(keep)} typed rows -> {out}")


if __name__ == "__main__":
    main()
