#!/usr/bin/env python3
"""dot_slope_blind.py: the first slopes of dot_slope.py against solves at finite D that it never used (notes/DOT_SLOPE.md 4, #1326).

    dot_slope_blind.py solves DIR... --csv=FILE       the growing rates of the mode_finite.py spectra sK_D*.json in DIR, one row a rate; solver/newmath/dot_slope_blind_solves.csv is written by
                                                      `dot_slope_blind.py solves DIR --csv=solver/newmath/dot_slope_blind_solves.csv`
    dot_slope_blind.py slopes LOG --csv=FILE          what `dot_slope.py slopes nK.txt --J=100 --M=25` printed, as rows; solver/newmath/dot_slope_blind_slopes.csv is written by
                                                      `dot_slope_blind.py slopes LOG --csv=solver/newmath/dot_slope_blind_slopes.csv` (solution 8; solution 7 is in dot_slope.csv)
    dot_slope_blind.py score --csv=FILE [--mutate=nox1]     a1 of solutions 7 and 8 against y = (L - L0)/e = a1 + a2 e + a3 e^2 + ... through the solves; exit 1 when a slope of
                                                      a solution's block with the most harmonics misses its bar; the misses of a smaller block are counted beside it.  solver/newmath/dot_slope_blind.csv is written by `dot_slope_blind.py score --csv=solver/newmath/dot_slope_blind.csv`

The bar was set before solution 8 was read: |a1 - fit| within 0.2% of |a1| or within the difference
between the fits with all terms and with one term less, whichever is larger.  A rate is matched to the solve by steps from the largest D down, by a1 e and the last remainder."""
import csv
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "proof"))
import la  # noqa: E402

ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
OPT = dict(a[2:].split("=", 1) if "=" in a else (a[2:], "1") for a in sys.argv[1:] if a.startswith("--"))
KNOWN_BAR = 1e-3                                              # a spectrum whose exact rates 0 and 1 are further off is left out


def read(name):
    with open(os.path.join(HERE, name)) as h:
        return list(csv.DictReader(h))


def write(head, rows):
    with open(OPT["csv"], "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)
    print(f"wrote {OPT['csv']} ({len(rows)} rows)")


def solves():
    rows = []
    for d in ARGS[1:]:
        for f in sorted(glob.glob(os.path.join(d, "s*_D*.json"))):
            with open(f) as h:
                j = json.load(h)
            k, known = int(os.path.basename(f)[1:].split("_")[0]), max(float(v) for v in j["known"].values())
            if k not in (7, 8, 9, 10) or j["D"] < 100 or known > KNOWN_BAR:
                continue
            w = j["omega"]
            L = sorted((complex(*z) for z in j["list"] if z[0] > 1e-3 and -1e-4 < z[1] <= w * (1 + 1e-9) and abs(complex(*z) - 1) > 0.01), key=lambda z: (abs(z.imag) > 1e-4, z.real))
            rows += [[k, repr(j["D"]), j["J"], j["M"], f"{w:.10f}", f"{known:.1e}", f"{z.real:.9f}", f"{z.imag:.9f}"] for z in L]
    write(["solution", "D", "J", "M", "omega", "known_off", "L_re", "L_im"], sorted(rows, key=lambda r: (r[0], float(r[1]))))


def slopes():
    rows, k = [], None
    for path in ARGS[1:]:
        with open(path) as h:
            for line in h:
                if q := re.match(r"n(\d+) \(J (\d+) M (\d+)\)", line):
                    k = [int(v) for v in q.groups()]
                elif q := re.match(r"  m (\d+): L (\S+) (\S+)i   a1 (\S+) (\S+)i   without x1 (\S+) (\S+)i", line):
                    rows.append([*k, *q.groups()])
    write(["solution", "J", "M", "m", "L0_re", "L0_im", "a1_re", "a1_im", "a1_re_without_x1", "a1_im_without_x1"], rows)


def score():
    S, bad, rows = read("dot_slope_blind_solves.csv"), {}, []
    table = [r for r in read("dot_slope.csv") if (r["solution"], r["block"]) == ("7", "B")] + read("dot_slope_blind_slopes.csv")
    best = {k: max(int(r["M"]) for r in table if r["solution"] == k) for k in {r["solution"] for r in table}}
    for r in table:
        block = (int(r["solution"]), int(r["J"]), int(r["M"]))
        bad.setdefault(block, [0, 0])
        k, m, tail = int(r["solution"]), int(r["m"]), "_without_x1" if OPT.get("mutate") == "nox1" else ""
        L0, a1, a1s = complex(float(r["L0_re"]), float(r["L0_im"])), complex(float(r["a1_re"]), float(r["a1_im"])), complex(float(r["a1_re" + tail]), float(r["a1_im" + tail]))
        Ds = sorted({float(s["D"]) for s in S if int(s["solution"]) == k}, reverse=True)
        es, ys, rest = [], [], 0
        for D in Ds:
            e = 1 / (D - 2)
            z = min((complex(float(s["L_re"]), float(s["L_im"])) for s in S if int(s["solution"]) == k and float(s["D"]) == D), key=lambda z: abs(z - L0 - a1 * e - rest * e * e))
            rest = (z - L0 - a1 * e) / e ** 2
            es.append(e)
            ys.append((z - L0) / e)
        es, ys, n = np.array(es), np.array(ys), len(es)
        fit = {p: complex(*(la.lstsq(np.stack(la.fpow_columns(es, range(p)), 1), v, cov=False).x[0] for v in (ys.real, ys.imag))) for p in (n - 1, n)}
        for part in ("real", "imag"):
            if m == 0 and part == "imag":
                continue
            v, f, g = (getattr(q, part) for q in (a1s, fit[n], fit[n - 1]))
            bar = max(2e-3 * abs(a1), abs(f - g))
            bad[block][0] += 1
            bad[block][1] += abs(v - f) > bar
            rows.append([k, int(r["J"]), int(r["M"]), m, part, f"{v:.6f}", f"{f:.4f}", f"{abs(f - g):.1e}", f"{v - f:+.1e}", f"{abs(v - f) / abs(a1):.1e}", int(abs(v - f) <= bar), n, f"{min(Ds):g}", f"{max(Ds):g}"])
            print(",".join(str(q) for q in rows[-1]))
    if "csv" in OPT:
        write(["solution", "J", "M", "m", "part", "a1", "fit", "fit_spread", "a1_minus_fit", "relative_to_a1", "within_bar", "solves", "D_min", "D_max"], rows)
    miss = 0
    for (k, J, M), (n, out) in sorted(bad.items()):
        top = M == best[str(k)]
        miss += out * top
        worst = max(float(r[9]) for r in rows if r[:3] == [k, J, M])
        print(f"solution {k}, J {J} M {M}{'' if top else ' (smaller block)'}: {n} slopes, {out} outside the bar, largest difference {worst:.1e} of |a1|")
    print("FAIL" if miss else "PASS")
    return miss


if __name__ == "__main__":
    if ARGS[:1] == ["solves"]:
        solves()
    elif ARGS[:1] == ["slopes"]:
        slopes()
    elif ARGS[:1] == ["score"]:
        sys.exit(1 if score() else 0)
    else:
        sys.exit(__doc__)
