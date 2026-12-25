#!/usr/bin/env python3
"""trunc_norms.py: the numbers of the D = infinity center that proof/A_all_truncation.md needs, from a saved center (#361).

For the center Y of nk_point.py (a finite polynomial, powers <= Jc, harmonics <= Mc, coefficients scaled by rho^j) it writes
  * y_sigma = ||Y||_sigma and e_sigma = ||Y^2/2||_sigma, sums of moduli times e^(sigma |mu|), exact up to the fixed-point rounding of nk_fixed.py
    (each coefficient 2^-128, counted with its weight);
  * the norms at sigma = 0 of Y, E = Y^2/2, c, W = cY, Z = BW and G = cZ with nk_fixed.py's enclosures (the fields of nk_point.py at e = 0, N = Jc + 30, L = Mc + 44).
Nothing here is a bound of what the certificate proved: the certificate's own numbers are read from its log by trunc_bound.py.

    trunc_norms.py CENTER.json OUT.json [--Jc=130 --Mc=71 --rho=41/1024] [--sigmas=0.05,0.1,...] [--mutate=unweighted]
    trunc_norms.py ../../../choptuik-large-d-raw/I361-modes/center/inf130.json data/trunc_norms.json      from solver/inner_conv, the raw-data repository cloned beside this one (12 s)
Self check: y_sigma against the plain float64 sum over the saved coefficients (every sigma) and e_sigma against a float64 product (sigma <= 0.1, where its rounding is below 1e-6 relative); exit 1 on a miss.
--mutate=unweighted drops the weights (sigma = 0 values for every sigma): the self check exits 1."""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import acb, arb, ctx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nk_fixed import Fld, ULP, apply_B, exponential, integral, scale

ctx.prec = 128; Z0 = acb(0)
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); args = [v for v in sys.argv[1:] if not v.startswith("--")]


def unpacked(v): return acb(arb(v[2]) + (v[4] if len(v) > 4 else 0), arb(v[3]) + (v[5] if len(v) > 5 else 0)).mid()


def load(name, Jc, Mc):
    """Y as rows of acb (power, harmonic + Mc), real-symmetric as nk_point.Point.real makes it, and omega"""
    o = json.load(open(name)); w = arb(o["omega"]).mid(); full = [[Z0] * (2 * Mc + 1) for _ in range(Jc + 1)]
    for v in o["Y"]:
        if v[0] <= Jc and abs(v[1]) <= Mc: full[v[0]][v[1] + Mc] = unpacked(v)
    Y = [[((r[i] + r[2 * Mc - i].conjugate()) / 2) if (i - Mc) % 2 else Z0 for i in range(2 * Mc + 1)] for r in full]
    Y[0][Mc + 1] = (Y[0][Mc + 1] - Y[0][Mc + 1].conjugate()) / 2; Y[0][Mc - 1] = -Y[0][Mc + 1]; return Y, w, o


def weighted(f, sigma):
    """sum of moduli times e^(sigma |mu|), with the fixed-point rounding of every coefficient counted at its weight, and f.e at the largest weight"""
    m = f.moduli(); mu = np.abs(np.arange(-f.L, f.L + 1)); wt = np.exp(sigma * mu)[None]
    return float((m * wt).sum()) * (1 + 1e-10) + (f.N + 1) * (2 * f.L + 1) * ULP * float(np.exp(sigma * f.L)) * 4 + f.e * float(np.exp(sigma * f.L))


def selfcheck(o, out, Jc, Mc):
    """y_sigma and e_sigma from the saved coefficients in plain float64 (the center's file read again, symmetrized as load does)"""
    Y = np.zeros((Jc + 1, 2 * Mc + 1), complex)
    for v in o["Y"]:
        if v[0] <= Jc and abs(v[1]) <= Mc: Y[v[0], v[1] + Mc] = complex(v[2] + (v[4] if len(v) > 4 else 0), v[3] + (v[5] if len(v) > 5 else 0))
    Y = (Y + Y[:, ::-1].conj()) / 2; Y[:, (np.arange(2 * Mc + 1) - Mc) % 2 == 0] = 0; Y[0, Mc + 1] = 1j * Y[0, Mc + 1].imag; Y[0, Mc - 1] = -Y[0, Mc + 1]
    mu = np.abs(np.arange(-2 * Mc, 2 * Mc + 1)); bad = 0; wm = np.abs(np.arange(-Mc, Mc + 1)); P = np.zeros((2 * Jc + 1, 4 * Mc + 1), complex)
    for a in range(Jc + 1):
        for b in range(Jc + 1):
            if Y[a].any() and Y[b].any(): P[a + b] += np.convolve(Y[a], Y[b]) / 2
    for k, v in out["sigma"].items():
        s = float(k); y = float((np.abs(Y) * np.exp(s * wm)[None]).sum()); bad += abs(y - v["y"]) > 1e-8 * y + 1e-10
        if 0 < s <= 0.1: e = float((np.abs(P[:Jc + 1]) * np.exp(s * mu)[None]).sum()); bad += abs(e - v["e"]) > 1e-6 * e
    return int(bad)


def main():
    Jc, Mc = int(kw.get("Jc", 130)), int(kw.get("Mc", 71)); fr = Fraction(kw.get("rho", "41/1024")); rho = arb(fr.numerator) / fr.denominator; N, L = Jc + 30, Mc + 44
    sig = [float(v) for v in kw.get("sigmas", "0.05,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.6").split(",")]; t0 = time.time()
    rows, w, o = load(args[0], Jc, Mc); Fld.S = 4 * max(L, 2 * Mc) + 3; Y = Fld.of(rows, Mc); YY = Y * Y; E = scale(YY, arb(1) / 2); out = dict(rho=str(fr), omega=w.str(30, radius=False), Jc=Jc, Mc=Mc, sigma={})
    for s in [0.0] + sig:
        s_eff = 0.0 if kw.get("mutate") == "unweighted" else s; out["sigma"][repr(s)] = dict(y=weighted(Y, s_eff), e=weighted(E, s_eff)); print(f"[{time.time() - t0:4.0f} s] sigma {s}: |Y| {out['sigma'][repr(s)]['y']:.6g}  |E| {out['sigma'][repr(s)]['e']:.6g}", flush=True)
    Ec = scale((Y * Y).cut(N, L), arb(1) / 2); c = exponential(scale(integral(Ec, rho), arb(1) / 2), N, L); W = (c * Y).cut(N, L); Z = apply_B(W, w, rho); G = (c * Z).cut(N, L)
    out["norm0"] = {k: f.norm() for k, f in dict(Y=Y, E=Ec, c=c, W=W, Z=Z, G=G).items()}; out["remainder0"] = {k: f.e for k, f in dict(c=c, W=W, Z=Z, G=G).items()}
    bad = selfcheck(o, out, Jc, Mc); out["selfcheck_failed"] = bad
    print(f"[{time.time() - t0:4.0f} s] sigma 0 norms: " + " ".join(f"{k} {v:.6g}" for k, v in out["norm0"].items()), flush=True); json.dump(out, open(args[1], "w"), indent=1); print("self check:", "FAILED" if bad else "ok"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
