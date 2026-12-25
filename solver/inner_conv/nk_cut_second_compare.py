"""Compare the enclosures of nk_cut_second.py with the first program's (proof/A_cut_second.md, section 8).

    python3 nk_cut_second_compare.py                 # exit 0
    python3 nk_cut_second_compare.py --mutate shift  # exit 1, every comparison fails

Reads data/nk_cut_second.csv, data/trunc_cut.csv and data/theorem_A_frequencies.csv. Two enclosures of one number must
overlap: Delta and omega/omega_inf at every M of the first file, and omega/omega_inf against the certified intervals of
Theorem A(M) where the third file has one. --mutate shift moves this program's midpoint by twice the sum of the two
widths, so each comparison must then fail.
"""
import argparse, csv, os

from flint import arb, ctx

ctx.prec = 300
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def rows(name):
    with open(os.path.join(DATA, name), newline="") as h:
        return {int(r["M"]): r for r in csv.DictReader(h)}


def ball(mid, rad):
    return arb(mid) + arb(0, arb(rad).abs_upper())


def parsed(text):
    mid, rad = text.strip("[]").split(" +/- ")
    return ball(mid, rad)


def radius(b):
    return (b - b.mid()).abs_upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mutate", choices=["shift"])
    a = ap.parse_args()
    ours, first, thm = rows("nk_cut_second.csv"), rows("trunc_cut.csv"), rows("theorem_A_frequencies.csv")
    done, failed = 0, 0
    print(" M  quantity  against            |difference|  sum of radii  meet")
    for M, r in ours.items():
        if M not in first:
            print(f"{M:2d}  no row in trunc_cut.csv"); failed += 1; continue
        ratio = ball(r["omega_over_omega_inf"], r["omega_radius"])
        pairs = [("Delta", "trunc_cut.csv", ball(r["Delta"], r["Delta_radius"]), ball(first[M]["Delta"], first[M]["Delta_err"])),
                 ("omega", "trunc_cut.csv", ratio, parsed(first[M]["w_over_winf"]))]
        if M in thm:
            lo, hi = arb(thm[M]["lo"]), arb(thm[M]["hi"])
            pairs.append(("omega", "theorem_A", ratio, ball((lo + hi) / 2, (hi - lo) / 2)))
        for what, where, x, y in pairs:
            if a.mutate == "shift": x = x + 4 * (radius(x) + radius(y))
            meet = x.overlaps(y); done += 1; failed += not meet
            diff = abs(x.mid() - y.mid())
            print(f"{M:2d}  {what:8s}  {where:17s}  {float(diff):12.3e}  {float(radius(x) + radius(y)):12.3e}  {'yes' if meet else 'NO'}")
    print(f"{done - failed} of {done} comparisons meet, at {len(ours)} values of M")
    return 1 if failed or not done else 0


if __name__ == "__main__":
    raise SystemExit(main())
