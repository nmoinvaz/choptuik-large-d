"""Thresholds and accumulation times of the out-of-round families at D = 4 against paper II (#1335).

    python3 axi_thresholds.py collect solver/matter/data/axi_families_extrema.csv EPS=WORKDIR ...
    python3 solver/matter/axi_thresholds.py table solver/matter/data/axi_families_extrema.csv solver/matter/data/axi_families_thresholds.csv --check
        (the last flag left off writes the table; also --mutate=swap|round)

`collect` reads the histories below.csv and above.csv that axi_families.py left in each WORKDIR and lists the maxima
and minima of the central field.  `table` takes p* from the bisection tables at 40 nodes per e-folding (axi_bisect.py),
solver/matter/data/axi_bisect_eps0_per40.csv, solver/matter/data/axi_bisect_eps0.1_per40.csv,
solver/matter/data/axi_bisect_eps0.5_per40.csv and solver/matter/data/axi_bisect_eps0.75_per40.csv (the last at outer
radius 8; solver/matter/data/axi_bisect_eps0.75_r5.5_per40.csv is the run at 5.5), and u* from the third and fourth
extremum of the run below the threshold with the round period, u4 + (u4 - u3) q / (1 - q), q = e^(-Delta/2): the same
estimate for every family.  Each p* over the round one must be within 0.3 % of paper II's (arXiv:2404.15839) and each
u* less the round one within 0.01 of theirs; at eps = 0.75, within their range.  --mutate=swap exchanges the published
rows of eps = 0.1 and 0.5 and --mutate=round divides by the round p* of the pulse moved by 1 %; both must fail.
"""
import csv
import math
import os
import sys

from axi_critical import extrema, rows_of, threshold

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
DELTA = 3.445452402
# paper II, table of families and text: p*, u* (ranges over its resolutions)
PUBLISHED = {"0": ((0.2402, 0.2402), (5.609, 5.609)), "0.1": ((0.2406, 0.2406), (5.620, 5.620)),
             "0.5": ((0.2452, 0.2452), (5.657, 5.657)), "0.75": ((0.2535, 0.2556), (5.642, 5.652))}


def collect(out, pairs):
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["eps", "side", "k", "u", "psi0"])
        for pair in pairs:
            eps, work = pair.split("=", 1)
            for side in ("below", "above"):
                found = extrema(os.path.join(work, side + ".csv"))
                w.writerows([eps, side, k + 1, f"{u:.9f}", f"{v:.6f}"] for k, (u, v) in enumerate(found))
    return 0


def table(source, out, check, mutate):
    found = {}
    for r in rows_of(source):
        if r["side"] == "below":
            found.setdefault(r["eps"], []).append(float(r["u"]))
    published = dict(PUBLISHED)
    if mutate == "swap":
        published["0.1"], published["0.5"] = published["0.5"], published["0.1"]
    q = math.exp(-DELTA / 2)
    out_rows, failed, base = [], 0, None
    for eps in ("0", "0.1", "0.5", "0.75"):
        lo, hi = threshold(rows_of(os.path.join(DATA, f"axi_bisect_eps{eps}_per40.csv")))
        pstar = 0.5 * (lo + hi)
        u = found[eps]
        ustar = u[3] + (u[3] - u[2]) * q / (1 - q)
        if base is None:
            base = (pstar * (1.01 if mutate == "round" else 1.0), ustar)
            out_rows.append([eps, f"{pstar:.12g}", f"{(hi - lo) / lo:.1e}", "1", f"{ustar:.5f}", "0", "1", "0"])
            continue
        ratio, shift = pstar / base[0], ustar - base[1]
        (p0, p1), (u0, u1) = published[eps]
        r0, r1 = p0 / 0.2402, p1 / 0.2402
        s0, s1 = u0 - 5.609, u1 - 5.609
        ok = r0 * 0.997 <= ratio <= r1 * 1.003 and s0 - 0.01 <= shift <= s1 + 0.01
        failed += not ok
        theirs_r = f"{r0:.4f}" if r0 == r1 else f"{r0:.4f}..{r1:.4f}"
        theirs_s = f"{s0:+.3f}" if s0 == s1 else f"{s0:+.3f}..{s1:+.3f}"
        print(f"{'ok  ' if ok else 'FAIL'} eps {eps}: p*/p*(0) {ratio:.4f} (paper {theirs_r}), "
              f"u* - u*(0) {shift:+.4f} (paper {theirs_s})")
        out_rows.append([eps, f"{pstar:.12g}", f"{(hi - lo) / lo:.1e}", f"{ratio:.5f}", f"{ustar:.5f}",
                         f"{shift:+.5f}", theirs_r, theirs_s])
    head = ["eps", "pstar", "width", "pstar_over_round", "ustar", "ustar_less_round", "paper_pstar_over_round",
            "paper_ustar_less_round"]
    if check:
        with open(out, encoding="utf-8", newline="") as fh:
            same = list(csv.reader(fh))[1:] == out_rows
        failed += not same
        print(f"{'ok  ' if same else 'FAIL'} stored table")
    elif not mutate:
        with open(out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(head)
            w.writerows(out_rows)
    return 1 if failed else 0


def main():
    mutate = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
    assert mutate in ("", "swap", "round"), mutate
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(argv) >= 3 and argv[0] == "collect":
        return collect(argv[1], argv[2:])
    if len(argv) == 3 and argv[0] == "table":
        return table(argv[1], argv[2], "--check" in sys.argv, mutate)
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
