"""Degree n at which the lifted residual of the cone-data orbit reaches a target, by the measured fall of Y_eta(n).

    python3 cone_extrap.py --lift LIFT.csv --close CLOSE.csv [--out data/rt_nk_cone_extrap.csv] [--mutate=NAME]
    python3 cone_extrap.py --selftest [--mutate=NAME]

LIFT.csv has the rows of `cone_closing.py --lift_only` (D, n, Y_eta, ...), CLOSE.csv the rows of `cone_closing.py` at one
higher degree (D, S, K2, ...). For each D the points n >= 40 of ln Y_eta against n are fitted by a line twice: through
the last two points (the rate at the largest n) and through the last three. Both rates are fit choices, not an error
bar: the rate still rises with n at every D, so the last-two fit is the faster one and the last-three fit the slower one,
and the n of the target lies between the two. The targets are 1e-10, 1e-15, 1e-20, 1e-28 and the closing level
1 / (4 S^2 K2) of the measured S and K2 (Prop. 17 of Hernanz in these measured numbers: a measurement, not a bound).
Y_eta is the eta*-weighted l1 norm of the Chebyshev coefficients of the residual of the degree-n orbit lifted to degree
130 and flowed one window, coefficients below the float64 floor 1e-13 dropped, so values below about 1e-9 are not
reachable in float64 (a multiprecision flow is needed there).

--selftest plants Y = A e^(-r n) with a known r and checks the n found for a target against the exact one; it also
checks that a rate off by 10% moves n by more than the tolerance. --mutate=rate fits with half the rate and exits 1 with
a FAIL line.
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "proof"))
import la

TARGETS = (1e-10, 1e-15, 1e-20, 1e-28)
NMIN = 40
HEADER = ["D", "n_fit", "Y_last", "rate_last2", "rate_last3", "S", "K2", "eps_close"] + \
         [f"n_{t if t == 'close' else format(t, 'g')}_{k}" for t in ("close",) + TARGETS for k in ("fast", "slow")]


def fit(ns, ys, mutate=None):
    """Slope of ln y against n through the last two and the last three points (positive rate: y falls)."""
    ns, ys = np.array(ns, float), np.log(np.array(ys, float))
    r2 = -la.polyfit(ns[-2:] - ns[-1], ys[-2:], 1)[0]
    r3 = -la.polyfit(ns[-3:] - ns[-1], ys[-3:], 1)[0]
    if mutate == "rate":
        r2, r3 = r2 / 2, r3 / 2
    return r2, r3


def n_for(target, n_last, y_last, rate):
    return n_last + math.log(y_last / target) / rate


def table(lift, close, mutate=None):
    by = {}
    for r in lift:
        if int(r["n"]) >= NMIN and float(r["Y_eta"]) > 0:
            by.setdefault(r["D"], []).append((int(r["n"]), float(r["Y_eta"])))
    sk = {}
    for r in close:
        if r["S"] and r["K2"]:
            sk.setdefault(r["D"], (float(r["S"]), float(r["K2"])))
    rows = []
    for D in sorted(by, key=float, reverse=True):
        pts = sorted(by[D])
        if len(pts) < 3 or D not in sk:
            continue
        ns, ys = zip(*pts)
        r2, r3 = fit(ns, ys, mutate)
        S, K2 = sk[D]
        eps = 1.0 / (4 * S * S * K2)
        row = [D, ns[-1], ys[-1], r2, r3, S, K2, eps]
        for t in (eps,) + TARGETS:
            row += [n_for(t, ns[-1], ys[-1], r2), n_for(t, ns[-1], ys[-1], r3)]
        rows.append(row)
    return rows


def selftest(mutate=None):
    r, A, ns = 0.25, 3.0, [40, 50, 60]
    ys = [A * math.exp(-r * n) for n in ns]
    r2, r3 = fit(ns, ys, mutate)
    target = 1e-12
    exact = math.log(A / target) / r
    got = n_for(target, ns[-1], ys[-1], r2)
    ok = abs(got - exact) < 1e-6 and abs(r3 - r) < 1e-9
    off = n_for(target, ns[-1], ys[-1], 1.1 * r)
    ok = ok and abs(off - exact) > 1.0
    print(f"planted r {r}: n exact {exact:.6f}, found {got:.6f}; rate 10% off gives {off:.3f}")
    if not ok:
        print("FAIL: the planted degree is not recovered")
        sys.exit(1)
    print("PASS")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lift")
    ap.add_argument("--close")
    ap.add_argument("--out")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--mutate")
    a = ap.parse_args()
    if a.selftest:
        selftest(a.mutate)
        return
    lift = list(csv.DictReader(open(a.lift)))
    close = list(csv.DictReader(open(a.close)))
    rows = table(lift, close, a.mutate)
    if not rows:
        print("FAIL: no D with three lift points and a closing row")
        sys.exit(1)
    for r in rows:
        print(f"D {r[0]:>4}  rate {r[3]:.4f} (last 2) {r[4]:.4f} (last 3)  eps_close {r[7]:.2e}  n(eps_close) "
              f"{r[8]:.1f}..{r[9]:.1f}   n(1e-10) {r[10]:.1f}..{r[11]:.1f}   n(1e-20) {r[14]:.1f}..{r[15]:.1f}")
    if a.out:
        with open(a.out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(HEADER)
            for r in rows:
                w.writerow([r[0]] + [f"{x:.6g}" if isinstance(x, float) else x for x in r[1:]])


if __name__ == "__main__":
    main()
