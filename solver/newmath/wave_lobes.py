"""Where growth ends for waves with many lobes on solution 1: the forecasts.

    wave_lobes.py forecast --out=solver/newmath/wave_lobes_forecast.csv

reads where growth ends at l = 2, 4, 8, 16 (wave_second_zeros.csv) and writes what two laws give at l = 32, 64, 128.
Both end at D = 3.4625, where the two light rings merge.

    power   D_end - 3.4625 = A (l + (n - 1)/2)^-p, n = D_end - 2; A and p from l = 8 and 16
    log     sqrt(D_end - 3.4625) ln l = K; K from l = 16
"""
import argparse
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MERGE = 3.4625


def ends_below_32():
    with open(os.path.join(HERE, "wave_second_zeros.csv")) as f:
        return {int(r["l"]): float(r["D"]) for r in csv.DictReader(f) if r["quantity"] == "growth ends"}


def lobes(l, D):
    return l + (D - 3.0) / 2.0


def forecasts():
    known = ends_below_32()
    d8, d16 = known[8] - MERGE, known[16] - MERGE
    p = math.log(d8 / d16) / math.log(lobes(16, known[16]) / lobes(8, known[8]))
    A = d16 * lobes(16, known[16]) ** p
    K = math.sqrt(d16) * math.log(16)
    out = []
    for l in (32, 64, 128):
        D = MERGE + d16
        for _ in range(50):
            D = MERGE + A * lobes(l, D) ** -p
        out.append({"law": "power", "l": l, "D_end": "%.4f" % D, "constants": "A=%.4f p=%.4f" % (A, p), "fitted_to": "l=8 and 16"})
        out.append({"law": "log", "l": l, "D_end": "%.4f" % (MERGE + (K / math.log(l)) ** 2), "constants": "K=%.4f" % K,
                    "fitted_to": "l=16"})
    for l, D in sorted(known.items()):
        out.append({"law": "log constant at known l", "l": l, "D_end": "%.4f" % D,
                    "constants": "K=%.4f" % (math.sqrt(D - MERGE) * math.log(l)), "fitted_to": ""})
    return out


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cmd_forecast(args):
    rows = forecasts()
    for r in rows:
        print("  ".join("%s %s" % (k, v) for k, v in r.items() if v != ""))
    if args.out:
        write_csv(args.out, rows)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("forecast",))
    ap.add_argument("--out")
    args = ap.parse_args()
    return globals()["cmd_" + args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
