#!/usr/bin/env python3
"""Lemma J1 at M = 3 (proof/J1_lemma.md 7): what the crude gap bound of j1_h2.py would need there. Double precision, an estimate
(numerical evidence), not a bound: B5(1) is not certified at M = 3.

j1_h2's Groenwall estimate on the real gap (s0, u*] starting from B5(1)'s bound |W_Phi| <= x_Phi eps s0 at the real edge s0 = Z_max cos(kappa)
gives, for the Phi row at u*,
    x' := |W_Phi| / (eps u*)  =  ||V|| ||V^-1|| (u*/s0)^(mu - 1) e^{1/(2 s0) - 1/(2 u*)} x_Phi e^G (1 + D/A0),
the fast mode growing by e^{1/(2 s0) - 1/(2 u*)} across the gap (G, D/A0 as at M = 1). The bootstrap needs x' eps / s0 <= pad, with pad
5.5e-8 (B5(1)'s own, rho_W max(eps0, tau0)) or 1e-12 (j1_h2's default): ln n >= ln n_pad := ln(x' / (s0 pad)). The check reproduces
j1_h2_M1.json's x'_Phi (9.85e7) to 2 %. The M = 3 line uses Z_max(3, kappa = 0.3) = 0.0027738 (proof/B3_scope.md 7: B5(1)'s majorant
at M = 3), u* = 0.00855 (the cap of 1), mu_+ and ||V||, ||V^-1|| of n0_inner.py's M = 3 file, G and D/A0 of M = 1 held, and x_Phi
between the actual value at the M = 1 row (85) and B5(1)'s M = 1 certified one (3.4e5).

    python3 j1_m3.py [--inner=I364-sprite/inner_M3_u0.0081.json] [--mutate=exponent]
        --mutate=exponent   (u*/s0)^(mu - 1) -> (u*/s0)^(mu + 1): the M = 1 reproduction must fail (exit 1)
        exit 0 when the M = 1 reproduction holds.
"""
import json
import math

import la
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OPTS = {a.split("=", 1)[0][2:]: (a.split("=", 1)[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
MUT = OPTS.get("mutate")


def lnx(s0, u, mu, nV, nVi, x, G, dA, e=0.0):
    """ln of x' = |W_Phi| / (eps u*) at u*"""
    return la.flog(nV * nVi * la.fpow(u / s0, mu - 1 + e) * x) + 1 / (2 * s0) - 1 / (2 * u) + G + la.flog(1 + dA)


def main():
    h2 = json.load(open(os.path.join(HERE, "j1_h2_M1.json")))
    lab = json.load(open(os.path.join(HERE, "b5_labelflow_path_u0.00919681.json")))
    s0, u, x1 = h2["s0"], 0.00919681, 339088.7286
    e = 2.0 if MUT == "exponent" else 0.0
    dA = h2["D"] / h2["A0"]
    xp = la.fpow(math.e, lnx(s0, u, lab["mu_hi"], lab["V_norm"], lab["Vinv_norm"], x1, h2["G"], dA, e))
    ok = abs(xp / h2["x_new"]["F"] - 1) < 0.02
    print(f"M = 1 reproduction: x' = {xp:.4e} against j1_h2_M1.json's {h2['x_new']['F']:.4e}: {ok}")
    inner = json.load(open(OPTS.get("inner", os.path.join(HERE, "..", "..", "..", "choptuik-large-d-raw", "I364-sprite", "inner_M3_u0.0081.json"))))
    s3, u3 = 0.0027738 * la.fcos(0.3), 0.00855
    for nm, s, uu, mu, nV, nVi, x in (("M = 1", s0, u, lab["mu_hi"], lab["V_norm"], lab["Vinv_norm"], x1),
                                      ("M = 3", s3, u3, inner["mu_plus"], inner["V_norm"], inner["Vinv_norm"], 85.0),
                                      ("M = 3", s3, u3, inner["mu_plus"], inner["V_norm"], inner["Vinv_norm"], 3.39e5)):
        lx = lnx(s, uu, mu, nV, nVi, x, h2["G"], dA)
        print(f"{nm}: s0 = {s:.6f}, 1/(2 s0) - 1/(2 u*) = {1 / (2 * s) - 1 / (2 * uu):.2f}, x_Phi(s0) = {x:g}: ln x' = {lx:.1f}; "
              f"ln n_pad = {lx - la.flog(s * 5.5e-8):.1f} (pad 5.5e-8), {lx - la.flog(s * 1e-12):.1f} (pad 1e-12)")
    if MUT:
        print(f"MUTATION {MUT}: the reproduction must fail: {'caught' if not ok else 'NOT caught'}")
        return 1 if not ok else 0
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
