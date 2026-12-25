#!/usr/bin/env python3
"""ninth_forecast.py OUT.csv STATES [--mutate=order]: A, omega and the center profile Y(0, .) of the ninth solution at D 74 from those of the lower ones, in the
laws of next_solution.py (the polynomial in n, 1/(n+1), 1/(n+2) or sqrt(n) through the solved ones), and the eighth left out and predicted the same way (#1326).

STATES: states/ of folder I1326-series-win2 of the raw-data repository. Every solution is read at M 17: bl74_3 to bl74_7 and table/i8_D74_17_150.
The command, for data/conv_ninth_forecast.csv:

    python3 ninth_forecast.py data/conv_ninth_forecast.csv STATES

Exit 1 when no law and set predicts the eighth's A within 0.05 (--mutate=order: the numbers of 6 and 7 exchanged, so it must fail)."""
import sys

import numpy as np

from conv_v import ConvV

LAWS = {"n": lambda k: k, "1/(n+1)": lambda k: 1 / (k + 1), "1/(n+2)": lambda k: 1 / (k + 2), "sqrt": lambda k: k ** 0.5}


def center(path):
    z = np.load(path); s = ConvV(int(z["M"]), int(z["J"]), float(z["a"]), float(z["e"])); x = z["x"]; assert np.linalg.norm(s.res(x)) < 1e-12 and s.M == 17 and abs(2 + 1 / s.e - 74) < 1e-9
    return s.unpack(x)[0][0, s.o[s.p]], float(x[s.n])


def predict(got, ks, n, law):
    var = LAWS[law]; wt = {k: np.prod([(var(n) - var(i)) / (var(k) - var(i)) for i in ks if i != k]) for k in ks}
    return sum(wt[k] * got[k][0] for k in ks), sum(wt[k] * got[k][1] for k in ks)


def main():
    a = [v for v in sys.argv[1:] if not v.startswith("--")]; got = {k: center(f"{a[1]}/bl74_{k}.npz") for k in range(3, 8)}; got[8] = center(f"{a[1]}/table/i8_D74_17_150.npz")
    if "--mutate=order" in sys.argv: got[6], got[7] = got[7], got[6]
    rows = ["kind,n,from,law,A,omega,Delta,h3_over_A,h5_over_h3,miss_A,miss_Delta,miss_profile"]; best = np.inf
    def row(kind, n, ks, law, Y, w, true=None):
        miss = ["", "", ""] if true is None else [f"{abs(Y[0]) - abs(true[0][0]):+.2e}", f"{2 * np.pi / w - 2 * np.pi / true[1]:+.2e}", f"{np.linalg.norm(Y - true[0]) / np.linalg.norm(true[0]):.2e}"]
        rows.append(f"{kind},{n},{ks[0]}-{ks[-1]},{law},{abs(Y[0]):.5f},{w:.6f},{2 * np.pi / w:.6f},{abs(Y[1] / Y[0]):.5f},{abs(Y[2] / Y[1]):.5f}," + ",".join(miss))
    for k in range(3, 9): row("solved", k, [k], "", *got[k])
    for low in (3, 4, 5):
        for law in LAWS:
            ks = list(range(low, 8)); Y, w = predict(got, ks, 8, law); row("left_out", 8, ks, law, Y, w, got[8]); best = min(best, abs(abs(Y[0]) - abs(got[8][0][0])))
    for low in (3, 4, 5, 6):
        for law in LAWS:
            ks = list(range(low, 9)); row("forecast", 9, ks, law, *predict(got, ks, 9, law))
    open(a[0], "w", newline="").write("\r\n".join(rows) + "\r\n"); print("\n".join(rows)); ok = best < 0.05; print("PASS" if ok else "FAIL", f"the eighth left out: best miss of A {best:.1e}"); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
