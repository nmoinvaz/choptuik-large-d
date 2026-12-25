#!/usr/bin/env python3
"""nk_box_second_delta.py: the stored values of Delta lie in the second certificate's enclosures.

From solver/inner_conv, with the parts given to `nk_box_second.py cover` (CENTRE:DIR:CUT, in increasing e):

    python3 nk_box_second_delta.py --parts=CENTRE:DIR:CUT,... [--mutate=shift]

For each row of hp/data/delta_all.csv and data/nk_runs.csv whose e = 1/(D - 2) lies in an interval, the centre's omega
at e is evaluated exactly, the ball of radius r_min around it gives Delta = 2 pi / omega, and the row's Delta must lie
in that ball widened by the row's own error. Exit 1 if a row does not, or if no row is in range. --mutate=shift
multiplies every stored Delta by 1 + 1e-8 and must exit 1. Needs python-flint, mpmath and numpy."""
import argparse
import csv
import json
import os
import sys
from fractions import Fraction

import mpmath as mp
from flint import arb, ctx, fmpq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "hp"))
import dd_parts
import nk_box_second as nk


def stored_rows():
    """(file, D, e, Delta as a decimal string, its error) for every stored row"""
    out = []
    mp.mp.prec = 200
    for r in csv.DictReader(open(os.path.join(HERE, "..", "..", "hp", "data", "delta_all.csv"))):
        e = 1 / (dd_parts.D_exact(r) - 2)
        out.append(("delta_all.csv", r["D"], e, mp.nstr(dd_parts.total(r), 55), r["err"] or "0"))
    for r in csv.DictReader(open(os.path.join(HERE, "data", "nk_runs.csv"))):
        e = Fraction(0) if r["D"] == "inf" else 1 / (dd_parts.D_exact(r, kind="direct") - 2)
        out.append(("nk_runs.csv", r["D"], e, r["Delta"], r["Delta_err"]))
    return out


def intervals(parts):
    for part in parts.split(","):
        centre, folder, cut = part.split(":")
        cen, h = nk.load_centre(centre)
        for k in range(int(cut)):
            path = os.path.join(folder, f"interval_{k}_of_{cut}.json")
            if not os.path.exists(path): continue
            rec = json.load(open(path))
            a, b = Fraction(rec["a"]), Fraction(rec["b"])
            if not rec["closes"] or rec["centre_sha256"] != h: raise SystemExit(f"[{a}, {b}] is not certified here")
            yield a, b, nk.shift_to(cen, a, b, rec["KDEG"]), rec["rmin"]


def enclosure(a, b, c, rmin, e):
    t = (2 * e - a - b) / (b - a)
    w = sum(x * t ** k for k, x in enumerate(c["w"])) / Fraction(2) ** nk.S
    return 2 * arb.pi() / (arb(fmpq(w.numerator, w.denominator)) + arb(0, rmin))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--parts", required=True)
    ap.add_argument("--mutate", choices=["shift"])
    cfg = ap.parse_args()
    ctx.prec = 200
    rows = stored_rows()
    done = set()
    inside = outside = 0
    for a, b, c, rmin in intervals(cfg.parts):
        for i, (name, D, e, value, err) in enumerate(rows):
            if i in done or not a <= e <= b: continue
            done.add(i)
            ball = enclosure(a, b, c, rmin, e)
            v = arb(value)
            if cfg.mutate == "shift": v *= 1 + arb("1e-8")
            gap = abs(v - ball.mid())
            ok = bool(gap <= ball.rad() + arb(err))
            inside += ok; outside += not ok
            print(f"{name:13s} D = {D:>9s}  |stored - centre| {float(gap.mid()):.2e}  radius {float(ball.rad()):.2e}"
                  f"  row err {float(err):.1e}  {'inside' if ok else 'OUTSIDE'}")
    print(f"{inside} of {inside + outside} stored rows lie in the enclosures")
    return 0 if inside and not outside else 1


if __name__ == "__main__":
    sys.exit(main())
