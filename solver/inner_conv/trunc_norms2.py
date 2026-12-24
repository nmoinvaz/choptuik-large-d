#!/usr/bin/env python3
"""trunc_norms2.py: the integral norms of the D = infinity center that proof/A_all_truncation2.md needs (#361), in python-flint balls.

For the center Y of nk_point.py (a polynomial, powers <= Jc, harmonics <= Mc, coefficients scaled by rho^j) and E = Y^2/2 (powers <= 2 Jc, fixed point of nk_fixed.py, the same fields
as trunc_norms.py) it writes, for sigma = 0 and every sigma of the list, an upper bound (arb, the whole error `e` of the field counted at the largest weight) of
  y, e      the sums of moduli times e^(sigma |mu|)                                     (as trunc_norms.py, which they must match to 1e-9),
  y1, e1    the sums over the powers k of (that sum of the power k) / (k + 1)             (the integral of the series of norms, divided by rho: proof/A_all_truncation2.md section 2).
The remainder e is a bound of the norm of what is missing, so it counts at most once in y1 and e1 (k + 1 >= 1). Every sum is in arb at 128 bits and the printed value is its upper end.
trunc_norms.py is not changed and its output is the same bit for bit.

    trunc_norms2.py CENTER.json OUT.json [--Jc=130 --Mc=71 --sigmas=...] [--old=trunc_norms.json] [--actual=0.3,0.425] [--mutate=unweighted|k0|noerr]
    trunc_norms2.py ../../../choptuik-large-d-raw/I361-modes/center/inf130.json data/trunc_norms2.json --old=data/trunc_norms.json --actual=0.3,0.425      from solver/inner_conv (15 s)
--actual adds the center's own ||c||_sigma and ||Z||_sigma (an estimate in section 7 of the note; no bound uses them)
Self check: y, e against trunc_norms.json (--old=data/trunc_norms.json: equal to 1e-9, except for the rounding term that sum adds, from sigma 0.45), y1 at every sigma and e1 at sigma <= 0.1 against a plain float64 sum over the saved coefficients, e1 below e
and above e / (2 Jc + 1) (a sum of 1/(k + 1) weights lies between); exit 1 on a miss.
--mutate=unweighted drops the weights, k0 divides by k instead of k + 1 (k = 0 by 1), noerr drops the remainder: each must exit 1 in the self check."""
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np
from flint import arb, ctx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trunc_norms as TN
from nk_fixed import ULP, Fld, scale

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); args = [v for v in sys.argv[1:] if not v.startswith("--")]; mutate = kw.get("mutate")
DEFAULT = ",".join(f"{0.025 * i:.3f}".rstrip("0").rstrip(".") for i in range(1, 25))


def weighted_sums(f, sigmas):
    """for each sigma (a string) the arb upper bounds of sum |f_(j,mu)| e^(sigma |mu|) and of sum_j (that over mu) / (j + 1), the error e counted at the largest weight"""
    a, b = f.lists(); S, L, N = f.S, f.L, f.N; two = arb(2) ** -128; mod = []
    for j in range(N + 1):
        row = []
        for i in range(2 * L + 1):
            x, y = a[j * S + i], b[j * S + i]
            if x or y: row.append((abs(i - L), ((arb(x) * arb(x) + arb(y) * arb(y)).sqrt() * two)))
        mod.append(row)
    out = {}
    for s in sigmas:
        sg = arb(s); wt = {}; tot = arb(0); tot1 = arb(0)
        for j, row in enumerate(mod):
            r = arb(0)
            for m, v in row:
                if m not in wt: wt[m] = (sg * m).exp()
                r += v * wt[m]
            tot += r; tot1 += r / ((j if mutate == "k0" and j else 1) if mutate == "k0" else j + 1)
        err = arb(0) if mutate == "noerr" else arb(f.e) * (sg * L).exp()
        out[s] = (float((tot + err).abs_upper()), float((tot1 + err).abs_upper()))
    return out


def float_sums(o, Jc, Mc, sigmas):
    """y, y1 (every sigma) and e1 (sigma <= 0.1) in plain float64 from the saved coefficients"""
    Y = np.zeros((Jc + 1, 2 * Mc + 1), complex)
    for v in o["Y"]:
        if v[0] <= Jc and abs(v[1]) <= Mc: Y[v[0], v[1] + Mc] = complex(v[2] + (v[4] if len(v) > 4 else 0), v[3] + (v[5] if len(v) > 5 else 0))
    Y = (Y + Y[:, ::-1].conj()) / 2; Y[:, (np.arange(2 * Mc + 1) - Mc) % 2 == 0] = 0; Y[0, Mc + 1] = 1j * Y[0, Mc + 1].imag; Y[0, Mc - 1] = -Y[0, Mc + 1]
    P = np.zeros((2 * Jc + 1, 4 * Mc + 1), complex)
    for a in range(Jc + 1):
        for b in range(Jc + 1):
            if Y[a].any() and Y[b].any(): P[a + b] += np.convolve(Y[a], Y[b]) / 2
    wy = np.abs(np.arange(-Mc, Mc + 1)); we = np.abs(np.arange(-2 * Mc, 2 * Mc + 1)); k1 = 1.0 / (np.arange(2 * Jc + 1) + 1); res = {}
    for s in sigmas:
        x = float(s); ny = (np.abs(Y) * np.exp(x * wy)[None]).sum(1); ne = (np.abs(P) * np.exp(x * we)[None]).sum(1)
        res[s] = dict(y=float(ny.sum()), y1=float((ny * k1[:Jc + 1]).sum()), e=float(ne.sum()), e1=float((ne * k1).sum()))
    return res


def main():
    Jc, Mc = int(kw.get("Jc", 130)), int(kw.get("Mc", 71)); sig = ["0"] + [v for v in kw.get("sigmas", DEFAULT).split(",") if float(v) > 0]; t0 = time.time(); ctx.prec = 128
    rows, w, o = TN.load(args[0], Jc, Mc); L = Mc + 44; Fld.S = 4 * max(L, 2 * Mc) + 3; Y = Fld.of(rows, Mc); E = scale(Y * Y, arb(1) / 2)
    assert Y.N == Jc and E.N == 2 * Jc and E.L == 2 * Mc, (Y.N, E.N, E.L)
    sy = weighted_sums(Y, [("0" if mutate == "unweighted" else s) for s in sig]); se = weighted_sums(E, [("0" if mutate == "unweighted" else s) for s in sig])
    out = dict(rho="41/1024", omega=w.str(30, radius=False), Jc=Jc, Mc=Mc, e_remainder_Y=Y.e, e_remainder_E=E.e, sigma={})
    for s in sig:
        k = "0" if mutate == "unweighted" else s; out["sigma"][repr(float(s))] = dict(y=sy[k][0], y1=sy[k][1], e=se[k][0], e1=se[k][1])
    if "actual" in kw:                                              # not used by any bound: the center's own fields c = exp((1/2) int E), W = cY, Z = BW at the weights, for the estimate of section 7 of the note
        from nk_fixed import apply_B, exponential, integral
        rho = arb(41) / 1024; N, Lc = Jc + 30, Mc + 44; Ec = scale((Y * Y).cut(N, Lc), arb(1) / 2); c = exponential(scale(integral(Ec, rho), arb(1) / 2), N, Lc); Wf = (c * Y).cut(N, Lc); Zf = apply_B(Wf, w, rho)
        out["actual"] = {s: dict(c=weighted_sums(c, [s])[s][0], Z=weighted_sums(Zf, [s])[s][0]) for s in kw["actual"].split(",")}
    print(f"[{time.time() - t0:4.0f} s] remainders: Y {Y.e:.3g}, E {E.e:.3g}", flush=True)
    bad = 0; fl = float_sums(o, Jc, Mc, sig); old = json.load(open(kw["old"]))["sigma"] if "old" in kw else {}
    for s in sig:
        v, f = out["sigma"][repr(float(s))], fl[s]
        c = [v["y"] >= f["y"] * (1 - 1e-12) and v["y"] <= f["y"] * (1 + 1e-9) + 1e-10, v["y1"] >= f["y1"] * (1 - 1e-12) and v["y1"] <= f["y1"] * (1 + 1e-9) + 1e-10, v["e1"] <= v["e"], v["e1"] >= v["e"] / (2 * Jc + 1)]
        if float(s) <= 0.1: c += [abs(v["e1"] - f["e1"]) <= 1e-6 * f["e1"], abs(v["e"] - f["e"]) <= 1e-6 * f["e"]]
        if old.get(repr(float(s))):                                  # the old sums add (N + 1)(2L + 1) ulp e^(sigma L) 4 on top, which only matters from sigma 0.45
            xs = lambda N, L: (N + 1) * (2 * L + 1) * ULP * float(np.exp(float(s) * L)) * 4 + 1e-9 * (v["y"] + v["e"]); o1 = old[repr(float(s))]
            c += [-1e-9 * v["y"] <= o1["y"] - v["y"] <= xs(Jc, Mc), -1e-9 * v["e"] <= o1["e"] - v["e"] <= xs(2 * Jc, 2 * Mc) + Y.e * 0]
        bad += c.count(False); print(f"sigma {s:>6}: y {v['y']:.8g} y1 {v['y1']:.8g}  e {v['e']:.8g} e1 {v['e1']:.8g}  checks {'ok' if all(c) else c}", flush=True)
    out["selfcheck_failed"] = bad; json.dump(out, open(args[1], "w"), indent=1); print("self check:", "FAILED" if bad else "ok", f"[{time.time() - t0:.0f} s]"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
