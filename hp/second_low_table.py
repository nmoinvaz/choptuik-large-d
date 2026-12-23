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
        "gauge_rate", "source"]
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
                         source=os.path.relpath(f, low)))
    return rows


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    o = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
    low, out = args
    rows = table(low, o.get("known", ""), o.get("mutate", ""))
    if "check" in o:
        old = list(csv.DictReader(open(out)))
        bad = [(a["D"], k) for a, b in zip(rows, old) for k in COLS if str(a[k]) != b[k]]
        if len(rows) != len(old) or bad:
            print(f"FAIL: {len(rows)} rows against {len(old)} stored; differ: {bad[:6]}")
            sys.exit(1)
        print(f"OK: {len(rows)} rows equal {out}")
        return
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLS)
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} rows -> {out}")


if __name__ == "__main__":
    main()
