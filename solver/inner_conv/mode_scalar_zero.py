#!/usr/bin/env python3
"""mode_scalar_zero.py: the real scalar-type l = 2 mode of solution 2 with a rate near 0 at large D (#1335).

At large D the rate of angular number l is 2 - l - a1 (l - 1)/n + O(1/n^2), n = D - 2, where a1 is the slope of the growing spherical mode of rate 2
(solver/newmath/front_slope.csv: +3.03245 for solution 1, -0.47266 for solution 2).  At l = 2 this is notes/L2_MODE.md section 9.  It was written down for solution 2
before the runs.  mode_scalar.py does the solves, with the shift of its eigenvalue search put at 2 - l + 0.003.  Float64.

    mode_scalar_zero.py run STATES [--mutate=coupling]   every case, about 8 s each, into mode_scalar_zero.csv (nothing is written with --mutate)
    mode_scalar_zero.py pair STATES                      the growing l = 2 pair of solution 2 at D 302, 202 and 142, into mode_scalar_zero_pair.csv
    mode_scalar_zero.py read [--mutate=a1]               the limits for D -> infinity against the prediction; exit 1 when one misses by more than 1 %
STATES is the folder states of raw I1335-l2zero-mac: conv.py's states of solution 2 at 21 harmonics, and one stored state of solution 1."""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, "..", ".."); OUT = os.path.join(HERE, "data", "mode_scalar_zero.csv")
MUT = next((v[9:] for v in sys.argv if v.startswith("--mutate=")), ""); ARG = [v for v in sys.argv[1:] if not v.startswith("--")]; cmd = ARG[0] if ARG else "read"; STATES = ARG[1] if len(ARG) > 1 else ""
A1 = {1: 3.032452167583, 2: -0.472663115}
CASES = [("s1_17_46_100", 1, 100, 2, "even", 46, 17)] + [(f"s2_21_{J0}_{D}", 2, D, l, c, J, 17) for J0, D in ((46, 10000), (54, 2002), (54, 1002), (54, 702), (54, 502))
         for l, c, J in ((2, "even", 46), (2, "even", 54), (2, "odd", 54), (3, "even", 54)) if D > 1500 or (l == 2 and c == "even")]


def run():
    sys.argv = ["mode_scalar.py"] + ([f"--mutate={MUT}"] if MUT else [])
    for p in ("solver/inner_pert", "solver/inner_conv"): sys.path.insert(0, os.path.join(R, p))
    import mode_scalar as ms
    rows = []
    for name, k, D, l, cls, J, M in CASES[:3] if MUT else CASES:
        bg, B, S = ms.case(os.path.join(STATES, name + ".npz"), l, J, M, cls); c = ms.candidates(S, shifts=[2 - l + 0.003], nev=24)
        good = [(abs(z - (2 - l)), z, max(r.values())) for z, r, v, w, ok in c if ok]
        if not good: print(f"FAIL: {name} l = {l} {cls}: no mode passes the constraints"); return 1
        d, z, r = min(good, key=lambda t: t[0])
        rows.append(dict(solution=k, D=D, l=l, parity=cls, J=J, M=M, rate=f"{z.real:.8f}", im=f"{z.imag:.1e}", rate_plus_l_minus_2_times_n=f"{(z.real + l - 2) * B.n:.5f}", constraint=f"{r:.1e}")); print(rows[-1], flush=True)
    if MUT: return 0 if abs(float(rows[1]["rate_plus_l_minus_2_times_n"]) - 0.443) < 0.05 else 1
    with open(OUT, "w", newline="") as f: w = csv.DictWriter(f, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
    return 0


def pair():
    sys.argv = ["mode_scalar.py"]
    for p in ("solver/inner_pert", "solver/inner_conv"): sys.path.insert(0, os.path.join(R, p))
    import mode_scalar as ms
    rows = []
    for D in (302, 202, 142):
        for J in ((46, 54) if D > 150 else (54,)):
            bg, B, S = ms.case(os.path.join(STATES, f"s2_21_54_{D}.npz"), 2, J, 17, "even"); c = [z for z, r, v, w, ok in ms.candidates(S, shifts=[0.12], nev=30) if ok]
            z = min(c, key=lambda q: abs(q - (0.2 + 1.187j))); rows.append(dict(solution=2, D=D, l=2, J=J, M=17, rate=f"{z.real:.5f}", im=f"{z.imag:.5f}")); print(rows[-1], flush=True)
    with open(os.path.join(HERE, "data", "mode_scalar_zero_pair.csv"), "w", newline="") as f: w = csv.DictWriter(f, list(rows[0]), lineterminator="\n"); w.writeheader(); w.writerows(rows)
    return 0


def read():
    r = [q for q in csv.DictReader(open(OUT)) if q["solution"] == "2"]; bad = 0; a1 = A1[1] if MUT == "a1" else A1[2]
    for l in (2, 3):
        p = {int(q["D"]): float(q["rate_plus_l_minus_2_times_n"]) for q in r if q["l"] == str(l) and q["parity"] == "even" and q["J"] == "54"}
        x1, x2 = 1 / 9998, 1 / 2000; y = p[10000] + (p[10000] - p[2002]) * x1 / (x2 - x1); want = -a1 * (l - 1); miss = y / want - 1; bad += abs(miss) > 0.01
        print(f"l = {l}: (rate - {2 - l}) n = {p[10000]:.4f} at D 10000, {p[2002]:.4f} at D 2002, {y:.4f} at 1/n = 0 by a line; predicted {want:.4f}; miss {100 * miss:+.2f} %")
    p = sorted((1 / (int(q["D"]) - 2), float(q["rate_plus_l_minus_2_times_n"]), q["D"]) for q in r if q["l"] == "2" and q["parity"] == "even" and q["J"] == "54")
    for a, b in zip(p, p[1:]):
        if a[1] > 0 > b[1]: print(f"the rate changes sign between D {b[2]} and {a[2]}, near D {2 + 1 / (a[0] + (b[0] - a[0]) * a[1] / (a[1] - b[1])):.0f}: it grows above")
    print("FAIL" if bad else "PASS"); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(run() if cmd == "run" else pair() if cmd == "pair" else read())
