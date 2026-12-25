#!/usr/bin/env python3
"""trunc_cut_propagator.py: is the propagator e^(rho |E| / 2) of Lemma D needed in the cut system? (#361, proof/A_all_truncation_review2.md section 3)

Norms replaces |W| and |G| (the products that carry delta c) by e^(rho |E| / 2) |c| |Y| and e^(rho |E| / 2) |c| |Z|. Without the factor they would be |c| |Y| and |c| |Z|, the bound of the full system, where delta c = c I(delta E).
In the cut system delta c = I(Pi(delta c E + c delta E)) has no such form. This script takes the Y that maximizes sup over the unit columns d of |Pi(Y dc(d))| / ((rho / 2) |c| |Y|) (found by a Powell search, M = 1, 4 powers,
harmonics +-1, omega 3.8; the 16 numbers below) and scales it by s. The ratio is above 1 where the propagator is needed. It is printed with x = rho |E| / 2, to be compared with the largest x the program accepts (38, `Refused`).
    trunc_cut_propagator.py [--mutate=ratio]      exit 0 when the ratio is at most 1 at every s with x < 38 and above 1 at s = 1 (x = 150); --mutate=ratio multiplies it by 1.01: must exit 1
Result: the ratio is 1.045 at x = 150 and 1.013 at x = 96, and at most 0.9983 below x = 38: no Y with x < 38 that this search finds makes the propagator necessary, so no test of the true |Pi(Y dc)| can see a Norms without it."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.argv = [sys.argv[0]] + [v for v in sys.argv[1:] if v.startswith("--mutate")]
import trunc_cut_check2 as T

X = [-0.165914, -0.0489534, -119.04, -24.9529, 0.0633473, 0.0612598, -0.712114, -0.283248, -1.99741e-07, -1.44763e-07, -2.39566e-07, -2.09145e-09, 1.86706e-11, -2.06195e-10, 6.3903e-11, 6.47933e-12]


def main():
    rho = T.rho; ref = T.Ref(4, 1, rho, 3.8); Y0 = np.zeros((4, 2 * ref.H + 1), complex); k = 0
    for j in range(4):
        for m in (-1, 1): Y0[j, m + ref.H] = X[k] + 1j * X[k + 1]; k += 2
    bad = 0; low = 0.0; high = 0.0; fudge = 1.01 if "ratio" in str(T.MUT) else 1.0
    for s in (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2):
        Y = Y0 * s; F = ref.fields(Y); x = rho * np.abs(F["E"]).sum() / 2; dW, dG = T.lemma_d(ref, F, 0.0, 1.0); rW = fudge * dW / (np.abs(F["c"]).sum() * np.abs(Y).sum()); rG = fudge * dG / (np.abs(F["c"]).sum() * np.abs(F["Z"]).sum())
        print(f"s {s}: x = {x:.1f}, sup |Pi(Y dc)| / ((rho/2)|c||Y|) = {rW:.4f}, sup |Pi(Z dc)| / ((rho/2)|c||Z|) = {rG:.4f}"); (high := max(high, rW, rG)) if s == 1.0 else None
        if x < 38: low = max(low, rW, rG)
    ok = low <= 1.0 and high > 1.0; print(f"{'PASS' if ok else 'FAIL'}: largest ratio below x = 38: {low:.4f}; at x = 150: {high:.4f}"); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
