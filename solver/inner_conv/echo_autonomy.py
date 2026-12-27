#!/usr/bin/env python3
"""echo_autonomy.py: is the linearization about an echoing solution autonomous in tau? (#1334; notes/THRESHOLD_THEOREM.md 3)

The mode system of proof/A_all_modes_second.md 3 is y' = A(theta) y with A = (C(theta) - D)/omega, C(theta) = sum_nu C_nu e^(i nu theta).
It has a semigroup with a fixed generator only if the coefficient fields of C do not depend on theta. They are the even-harmonic
fields c, c*c, G*Y and W*Y (the products of the operator K of A_all_modes.md 1: G I(Y h), c B(W I(Y h)), c B(c h)). For each field f,
mean = the mu = 0 column (the average over theta), osc = the other columns; the ratio is |osc| / |mean| in the norm sum |f[j, mu]|
over the powers j >= 1 (j = 0 of c is 1 exactly). A ratio near 0 would make the echo flow a semigroup to that accuracy.

    echo_autonomy.py CENTER NAME [--out=CSV] [--mutate=average]     D = infinity, float64; CENTER is a center json (inf130.json:
                                                                   first solution; centre_36_m131.json: second)
    --mutate=average drops the mu != 0 columns of every field before the ratios: every ratio is 0 and the check exits 1.

Writes data/echo_autonomy.csv with
    python3 solver/inner_conv/echo_autonomy.py inf130.json sol1 --out=solver/inner_conv/data/echo_autonomy.csv
    python3 solver/inner_conv/echo_autonomy.py centre_36_m131.json sol2 --out=solver/inner_conv/data/echo_autonomy.csv --append
The check passes (exit 0) when every ratio exceeds 1e-3. Same series as mode_disc_check.py Fields (c from c = 1 + (1/4) I(Y^2 c))."""
import csv
import json
import os
import sys
from fractions import Fraction

import numpy as np
from scipy.signal import fftconvolve

KW = {a[2:].split("=")[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
ARGS = [a for a in sys.argv[1:] if not a.startswith("--")]
JF, MF = 130, 60
FLOOR = 1e-3


def fields(path):
    d = json.load(open(path)); rho = float(Fraction(d["rho"])); om = float(d["omega"])
    Y = np.zeros((JF + 1, 2 * MF + 1), complex)
    for r in d["Y"]:
        if r[0] <= JF and abs(r[1]) <= MF: Y[r[0], r[1] + MF] = complex(r[2] + r[4], r[3] + r[5])
    mul = lambda a, b: fftconvolve(a, b)[:JF + 1, MF:3 * MF + 1]
    E = 0.5 * mul(Y, Y); c = np.zeros_like(Y); c[0, MF] = 1
    for j in range(1, JF + 1):
        acc = np.zeros(2 * MF + 1, complex)
        for m in range(1, j + 1): acc += np.convolve(E[m - 1], c[j - m])[MF:3 * MF + 1]
        c[j] = rho * acc / (2 * j)
    mu = np.arange(-MF, MF + 1)[None, :]; W = mul(c, Y); Z = np.zeros_like(Y)
    for j in range(JF): Z[j] = (2 * (j + 1) / rho) / (2 * j + 2 + 1j * mu[0] * om) * W[j + 1]
    G = mul(c, Z)
    return {"c": c, "c*c": mul(c, c), "G*Y": mul(G, Y), "W*Y": mul(W, Y)}, om


def ratio(f):
    mean = np.zeros_like(f); mean[:, MF] = f[:, MF]; osc = f - mean
    return float(np.sum(np.abs(osc[1:])) / np.sum(np.abs(mean[1:])))


def main():
    path, name = ARGS[0], ARGS[1]
    F, om = fields(path)
    if KW.get("mutate") == "average":
        for k in F: F[k] = np.where(np.arange(-MF, MF + 1)[None, :] == 0, F[k], 0)
    rows, bad = [], []
    for k, f in F.items():
        r = ratio(f); rows.append([name, k, f"{om:.10f}", f"{r:.6e}"]); ok = r > FLOOR; bad += [] if ok else [k]
        print(f"  [{'ok' if ok else 'FAIL'}] {name} {k}: osc/mean = {r:.4e}", flush=True)
    if "out" in KW:
        new = not os.path.exists(KW["out"]) or "append" not in KW
        with open(KW["out"], "w" if new else "a", newline="") as fh:
            w = csv.writer(fh)
            if new: w.writerow(["solution", "field", "omega", "osc_over_mean"])
            w.writerows(rows)
    print("exit", 1 if bad else 0); sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
