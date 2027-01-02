#!/usr/bin/env python3
"""The next periods at D = infinity from the two matching conditions alone, with no split into a near and a far part (#1326).

At a solved solution the size condition and the phase condition of ladder_law_tail.py each leave a remainder, size(omega)
and phase(omega) - n.  Both are continued in omega by fits with three or four constants, and the two conditions are then
solved for omega and the shape at the next numbers.  Solutions 110 and 125 are from data/ladder_inf_high.csv, their shape
numbers from the first power of their stored states (raw2 I1326-k500-mm5).

    next_periods.py test           110 and 125 from fits to 50 to 100
    next_periods.py forecast       137, 150, 160 and 170 from fits to 50 to 125 and 65 to 125: data/next_periods.csv
    next_periods.py check [--mutate=number|size]   the test within 4e-4 in omega for the fits with four constants; exit 1
        when it fails.  number: 125 taken for 126.  size: the remainder of the size condition left constant
"""

import csv
import os
import sys

ARGS = sys.argv[1:]
MUT = next((a.split("=", 1)[1] for a in ARGS if a.startswith("--mutate=")), "")
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "proof")]

import numpy as np  # noqa: E402
from scipy.optimize import fsolve  # noqa: E402

import la  # noqa: E402
import ladder_law_tail as tail  # noqa: E402

SHAPE = {110: 0.03328903504826607, 125: 0.03277514958566378}
BASES = {
    "1, ln w, ln^2 w": lambda w: [w**0, np.log(w), np.log(w) ** 2],
    "1, ln w, ln^2 w, ln^3 w": lambda w: [w**0, np.log(w), np.log(w) ** 2, np.log(w) ** 3],
    "1, w, w^2": lambda w: [w**0, w, w**2],
    "1, w, w^2, w^3": lambda w: [w**0, w, w**2, w**3],
    "1, ln w, w": lambda w: [w**0, np.log(w), w],
    "1, ln w, w, 1/w": lambda w: [w**0, np.log(w), w, 1 / w],
    "1, 1/w, 1/w^2, 1/w^3": lambda w: [w**0, 1 / w, 1 / w**2, 1 / w**3],
}


def solved():
    s = {int(r["solution"]): (float(r["omega"]), float(r["k"])) for r in csv.DictReader(open(f"{HERE}/data/ladder_law_states.csv"))}
    for r in csv.DictReader(open(f"{HERE}/data/ladder_inf_high.csv")):
        s[int(r["solution"])] = float(r["omega"]), SHAPE[int(r["solution"])]
    return s


def periods(first, last, numbers):
    """omega at each number from each fit to the solutions first..last: rows of fit, rms of both remainders, omegas"""
    s = {n: v for n, v in solved().items() if first <= n <= last}
    n, w, k = np.array(list(s)), np.array([v[0] for v in s.values()]), [v[1] for v in s.values()]
    c = np.array([tail.conditions(a, b) for a, b in zip(k, w)])
    size, phase = c[:, 1], c[:, 0] / 2 - n
    if MUT == "size":
        size = 0 * size + size.mean()
    out = []
    for name, basis in BASES.items():
        A = np.array(basis(w)).T
        scale = np.abs(A).max(0)
        fits = [la.lstsq(A / scale, v, cov=False).x / scale for v in (size, phase)]
        rms = [float(np.sqrt(np.mean((v - A @ f) ** 2))) for v, f in zip((size, phase), fits)]
        row = []
        for m in numbers:
            at = lambda x, f: float(np.dot(np.array(basis(x)), f))

            def miss(z):
                c = tail.conditions(np.exp(z[0]), z[1])
                return [c[1] - at(z[1], fits[0]), c[0] / 2 - m - at(z[1], fits[1])]

            z, _, ok, why = fsolve(miss, [np.log(k[-1]), np.sqrt(w[-1] ** 2 + 2 * (m - n[-1]))], full_output=True)
            if ok != 1:
                sys.exit(f"{name} {m}: {why}")
            row.append(float(z[1]))
        out.append((name, *rms, row))
    return out


def show(first, last, numbers):
    rows = periods(first, last, numbers)
    for name, a, b, row in rows:
        print(f"{first} to {last}  {name:26s} rms {a:.5f} {b:.5f}  " + "  ".join(f"{m}: {x:.5f}" for m, x in zip(numbers, row)))
    return rows


def main():
    cmd = [a for a in ARGS if not a.startswith("--")]
    true = solved()
    if cmd in (["test"], ["check"]):
        numbers = (110, 126 if MUT == "number" else 125)
        rows = show(50, 100, numbers)
        worst = max(abs(x - true[m][0]) for name, _, _, r in rows if name.count(",") == 3 for m, x in zip((110, 125), r))
        print(f"solved {true[110][0]:.5f} {true[125][0]:.5f}; fits with four constants miss by at most {worst:.1e}")
        return int(cmd == ["check"] and worst > 4e-4)
    if cmd == ["forecast"]:
        numbers = (137, 150, 160, 170)
        rows = [(a, 125, *r) for a in (50, 65) for r in show(a, 125, numbers)]
        with open(f"{HERE}/data/next_periods.csv", "w", newline="") as f:
            o = csv.writer(f, lineterminator="\n")
            o.writerow("number omega omega_from omega_to Delta Delta_from Delta_to fits".split())
            for i, m in enumerate(numbers):
                v = sorted(r[5][i] for r in rows if r[2].count(",") == 3)
                mid = float(np.median(v))
                o.writerow([m, f"{mid:.5f}", f"{v[0]:.5f}", f"{v[-1]:.5f}"] + [f"{2 * np.pi / x:.6f}" for x in (mid, v[-1], v[0])] + [len(v)])
                print(f"{m}: omega {mid:.5f} ({v[0]:.5f} to {v[-1]:.5f}), period {2 * np.pi / mid:.6f}")
        return 0
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
