#!/usr/bin/env python3
"""hp/data/second_solution_walk.csv: the second echoing solution's full solves from D 36 down, with the known solution's
Delta beside them (#1326).

    python3 second_walk_table.py SCANDIR OUT.csv [--check] [--mutate=delta|rule]     (SCANDIR: raw I1326-dh370/scan/full)

One row per D: the solve of SCANDIR/*/walk.jsonl that passed the walk's bars, at the largest M, then the largest kfreeze.
Columns: D, Delta, A (|harmonic 1 of p1| sqrt(n)), F (max|F| at the end), M, kfreeze (the scalar's harmonics up to it are
free, those above keep the start's value), tail (the largest change of the equations when kc, ks and the steps are
raised), top_harmonic (the top time harmonic's size relative to its field: how well M resolves the solution), resolved
(yes when that is at most 1e-5), shift_k21 (Delta with harmonics to 21 free less this Delta, from SCANDIR/k21/D<D>, blank
when that solve ended above |F| 1e-20 or was not run), Delta_known (data/delta_all.csv at the same D, else blank), and
the source. shift_k21 is the row's error from freezing, an estimate; no column bounds the error from M.

--check recomputes the table and exits 1 on any entry that differs from OUT.csv. --mutate=delta (with --check) adds 1e-9
to every Delta and must fail; --mutate=rule (with --check) drops the 1e-5 rule and must fail while OUT.csv has an
unresolved row.
"""
import csv
import glob
import json
import os
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from dd_parts import D_exact  # noqa: E402

COLS = ["D", "Delta", "A", "F", "M", "kfreeze", "tail", "top_harmonic", "resolved", "shift_k21", "Delta_known", "source"]
TOP = 1e-5
OPTS = {a.split("=", 1)[0][2:]: a.partition("=")[2] or "1" for a in sys.argv[1:] if a.startswith("--")}


def records(path):
    with open(path) as fh:
        return [json.loads(line) for line in fh if line.strip()]


def k21(scan, D):
    """Delta (Decimal) of the solve with harmonics to 21 free at D, or None"""
    f = os.path.join(scan, "k21", f"D{D}", "jump_s.jsonl")
    if not os.path.exists(f):
        return None
    rec = records(f)
    end = [r["end_F"] for r in rec if "end_F" in r]
    its = [r for r in rec if "it" in r and "Delta" in r]
    return Decimal(its[-1]["Delta"]) if its and end and end[-1] <= 1e-20 else None


def known():
    with open(os.path.join(HERE, "data", "delta_all.csv"), newline="") as fh:
        return {D_exact(r): r["Delta"] for r in csv.DictReader(fh)}


def table(scan):
    best = {}
    for f in sorted(glob.glob(os.path.join(scan, "*", "walk.jsonl"))):
        for r in records(f):
            if not r["passed"] or r.get("mutate", "none") != "none":
                continue
            M = int(r.get("M", 32))
            key = (M, int(r["kfreeze"]))
            D = Decimal(r["D"]).normalize()
            if D not in best or key > best[D][0]:
                best[D] = (key, r, os.path.relpath(f, scan))
    kn, rows = known(), []
    for D in sorted(best, reverse=True):
        (M, kf), r, src = best[D]
        delta = Decimal(r["Delta"]) + (Decimal("1e-9") if OPTS.get("mutate") == "delta" else 0)
        free = k21(scan, format(D, "f")) if (M, kf) == (32, 13) else None
        top = float(r["top_harmonic"])
        ok = top <= TOP or OPTS.get("mutate") == "rule"
        rows.append(dict(D=format(D, "f"), Delta=f"{delta:.24f}", A=f"{r['A']:.10f}", F=f"{r['F']:.2e}", M=M, kfreeze=kf,
                         tail=f"{max(r['truncation'].values()):.1e}", top_harmonic=f"{top:.1e}", resolved="yes" if ok else "no",
                         shift_k21="" if free is None else f"{free - Decimal(r['Delta']):+.2e}",
                         Delta_known=kn.get(D_exact(dict(D=format(D, "f"), kind="direct")), ""), source=src))
    return rows


def main():
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(pos) != 2:
        print(__doc__)
        return 2
    rows = table(pos[0])
    if "check" not in OPTS:
        with open(pos[1], "w", newline="") as fh:
            w = csv.DictWriter(fh, COLS, lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"{len(rows)} rows, D {rows[0]['D']} to {rows[-1]['D']}, {sum(r['resolved'] == 'yes' for r in rows)} resolved -> {pos[1]}")
        return 0
    with open(pos[1], newline="") as fh:
        old = list(csv.DictReader(fh))
    bad = [(a.get("D"), k) for a, b in zip(old, rows) for k in COLS if a[k] != str(b[k])]
    same = len(old) == len(rows) and not bad
    print(f"{len(rows)} rows against {len(old)} stored: {len(bad)} entries differ" + (f", first {bad[0]}" if bad else "") + f": {'PASS' if same else 'FAIL'}")
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
