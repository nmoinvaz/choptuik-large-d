#!/usr/bin/env python3
"""family_fields.py: the scalar field at the center of solutions 1 to 6 at D = 4 over one echoing period (notes/FLOW_PERIOD.md, #1326).

    family_fields.py table STATE.txt ... [--bin=FILE]      family_fields.csv: phi against the time -ln T, T the proper time left at the center, 300 points a period, from solution files of flow_period
                                                           in the order of the solutions (raw I1326-flow-mm5, I1326-flow-low-mm5, I1326-flow6-mm5)
    family_fields.py --check [--mutate=sign|period]        phi changes its sign after half a period (1e-3 of its size), the periods are those of hp/data/solutions_all_D.csv, and both the period and the
                                                           size grow from solution to solution; exit 1 on a miss"""
import csv
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; OUT = HERE / "family_fields.csv"; N = 300
KW = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a); ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]


def table():
    import numpy as np
    keep, sys.argv = sys.argv, sys.argv[:1]; sys.path.insert(0, str(HERE)); import flow_period as fp; sys.argv = keep; fp.BIN = KW.get("bin", fp.BIN); rows = []
    for k, path in enumerate(ARGS[1:], 1):
        D, h, u, F, _ = fp.center(path); assert abs(D - 4) < 1e-12; n = len(F); m = np.fft.fftfreq(n, 1 / n); f = np.fft.fft(F); f[1:] /= 1j * m[1:] * math.pi / h; f[0] = 0; g = -np.fft.ifft(f).real / math.sqrt(2)
        first = next(j for j in range(n) if g[j - 1] < 0 <= g[j]); rows += [(k, f"{2 * h:.9f}", f"{2 * h * i / N:.5f}", f"{g[(first + round(n * i / N)) % n]:.6f}") for i in range(N + 1)]
    with open(OUT, "w", newline="") as q: w = csv.writer(q, lineterminator="\n"); w.writerow(["solution", "period", "time", "field"]); w.writerows(rows)


def check():
    R, bad, last = {}, 0, (0, 0); mut = KW.get("mutate", "")
    for q in csv.DictReader(open(OUT, newline="")): R.setdefault(int(q["solution"]), []).append((float(q["period"]), float(q["field"])))
    known = {int(q["solution"]): float(q["Delta"]) for q in csv.DictReader(open(HERE.parents[1] / "hp/data/solutions_all_D.csv", newline="", encoding="utf-8")) if q["D"] == "4" and q["best"] == "1" and int(q["solution"]) < 7}
    for k, v in sorted(R.items()):
        f = [b for _, b in v]; size = max(map(abs, f)); flip = max(abs(f[i] + (-1 if mut == "sign" else 1) * f[i + N // 2]) for i in range(N // 2)) / size; period = v[0][0] * (1.001 if mut == "period" else 1); ok = flip < 1e-3 and abs(period / known[k] - 1) < 1e-7 and (period, size) > last and size > last[1]; last = (period, size); bad += not ok
        print(f"{'ok  ' if ok else 'FAIL'} solution {k}: period {period:.6f}, size {size:.3f}, sign change after half a period within {flip:.1e}")
    sys.exit(bool(bad) or len(R) != 6)


if __name__ == "__main__":
    if "--check" in sys.argv: check()
    elif ARGS[:1] == ["table"]: table()
    else: sys.exit(__doc__)
