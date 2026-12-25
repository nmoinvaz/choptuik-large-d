#!/usr/bin/env python3
"""trunc_review_majorant.py: what the note's constants would be with the majorant exponential in place of e^(rho |E|/2) (review of proof/A_all_truncation.md, #361; an estimate, not a check of the note).

Lemma E bounds the solution of v' = (1/2)(v E + s) by e^(rho |E|/2), where it uses the integral of the series of norms of E, int_0^rho Ehat(t) dt <= rho Ehat(rho). The integral itself is
rho * sum_k |E_k| / (k + 1) (|E_k| the scaled norm of the power k), which is smaller by a factor 2 or more at the center. With C^(rho) = exp((rho/2) sum_k |E_k|_sigma / (k + 1)):
  * |c|_sigma, |c_M|_sigma <= C^ (not e^(rho eps / 2));
  * the linearized exponential: |delta c|_0 <= (rho/2) C^_0 |delta E|_0 (the majorant of c_M is below C^(s), and exp(int_s^rho Ehat/2) C^(s) = C^(rho)), so D_0 = (rho/2) C^_0 |Y|_0 in Lemma D;
  * Lemma V: a_c <= C^ rho eps_1 with eps_1 = sum_k |E_k|_sigma / (k + 1) (both sources are below C^(s) Ehat(s)), and Theta = 2 C^^2 y (eps_1 + 1/rho);
    at Y + t e (Lemma N): eps_1 + tau y_1 + tau^2/2 with y_1 = sum_k |Y_k|_sigma / (k + 1);
  * D_sigma = (rho/2) C^_sigma y_sigma and Omega_sigma = C^^2/rho + 2 C^ D_sigma y_sigma / rho in Lemma D.
The script builds trunc_bound.py's search with these replacements (a copy of its class, nothing in trunc_bound.py changes) and prints the least odd M with Z_M <= 0.95 for
  baseline  the note's constants (must give 261, as the note: exit 1 otherwise),
  D0        only D_0 of Lemma D replaced,
  all       D_0, D_sigma, Theta and the Lemma N shift replaced.
Everything is evaluated in float64 with the 1e-9 factors of trunc_bound.py; the numbers are an estimate of what the changed lemmas would give, not a proof: the changes have the derivation above and nothing else.

    trunc_review_majorant.py LOG NORMS.json CENTER.json [--Mmax=420]      exit 0 when the baseline gives M0 = 261"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
args = [v for v in sys.argv[1:] if not v.startswith("--")]; kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--"))
sys.argv = [sys.argv[0], args[0], args[1], "/dev/null"]
import trunc_bound as T


def moments(center, sigmas, Jc=130, Mc=71):
    """sum_k |E_k|_sigma / (k + 1) and sum_k |Y_k|_sigma / (k + 1) from the center's coefficients (direct float64 convolutions, every power of Y^2 and every harmonic)"""
    o = json.load(open(center)); Y = np.zeros((Jc + 1, 2 * Mc + 1), complex)
    for v in o["Y"]:
        if v[0] <= Jc and abs(v[1]) <= Mc: Y[v[0], v[1] + Mc] = complex(v[2] + v[4], v[3] + v[5])
    Y = (Y + Y[:, ::-1].conj()) / 2; Y[:, (np.arange(2 * Mc + 1) - Mc) % 2 == 0] = 0; E = np.zeros((2 * Jc + 1, 4 * Mc + 1), complex)
    for a in range(Jc + 1):
        for b in range(Jc + 1):
            if Y[a].any() and Y[b].any(): E[a + b] += np.convolve(Y[a], Y[b]) / 2
    we = np.abs(np.arange(-2 * Mc, 2 * Mc + 1)); wy = np.abs(np.arange(-Mc, Mc + 1)); out = {}
    for s in sigmas:
        nk = (np.abs(E) * np.exp(s * we)[None]).sum(1); ny = (np.abs(Y) * np.exp(s * wy)[None]).sum(1)
        out[s] = dict(m1E=float((nk / (np.arange(len(nk)) + 1)).sum()) * (1 + 1e-9), m1Y=float((ny / (np.arange(len(ny)) + 1)).sum()) * (1 + 1e-9))
    return out


class Variant(T.Bounds):
    def __init__(s, log, norms, mom, mode):
        super().__init__(log, norms); s.mode, s.m1 = mode, mom; s.Ch0 = math.exp(s.rho * mom[0.0]["m1E"] / 2)

    def theta2(s, sg, tau):
        m = s.m1[sg]; e1 = m["m1E"] + tau * m["m1Y"] + tau * tau / 2; Ch = math.exp(s.rho * e1 / 2); y = s.y[sg] + tau; a_c = Ch * s.rho * e1; a_W = a_c * y + Ch * y
        return 2 * Ch * Ch * y * (e1 + 1 / s.rho) * T.UP, Ch, a_c, a_W

    def rows(s, M, m, sg, tau=None):
        if s.mode != "all": return super().rows(M, m, sg, tau)
        th = s.theta2(sg, 0.0 if tau is None else tau)[0] / (1 if tau is None else tau); double = math.exp(-sg * (2 * M + 2 - s.Mb - m))
        return (math.exp(-sg * (M + 1 - m)) + s.XA * double) * th * T.UP

    def direct(s, M, m1, sg, sh):
        if s.mode == "baseline": return super().direct(M, m1, sg, sh)
        r, w, n0 = s.rho, s.w, s.n0; y, e = s.y[sg], s.e[sg]; damp = math.exp(-sg * (M + 1)) if M < math.inf else 0.0
        if s.mode == "all": th, g, a_c, a_W = s.theta2(sg, 0.0); Dsg = (r / 2) * g * y
        else: th, g, a_c, a_W = s.theta(y, e); Dsg = (r / 2) * g * g * y
        nc = n0["c"] + damp * a_c; nZ = n0["Z"] + damp * a_W / r; a = (m1 - sh) * w; gg = 1 / (2 * a) + 1 / a ** 2; D0 = (r / 2) * s.Ch0 * n0["Y"]
        Om = g * g / r + 2 * g * Dsg * y / r; tail = math.exp(-sg * sh) * Om + s.XA * math.exp(-sg * (m1 - s.Mb)) * Om
        return (gg * (nc * nc / r + nc * D0 * n0["Y"] / r) + D0 * nZ / a + tail) * T.UP


def first_M(B, Mmax, zcap=0.95):
    for M in range(B.L["M2"] + 2, Mmax + 1, 2):
        b = B.search(M)
        if b is None or b[0] > zcap: continue
        o = B.evaluate(M, b[1])
        if o["closes"]: return M, b[1], o
    return None


def main():
    log = T.read_log(args[0]); norms = json.load(open(args[1])); sig = sorted(float(k) for k in norms["sigma"]); mom = moments(args[2], sig); Mmax = int(kw.get("Mmax", 420)); res = {}
    for mode in ("baseline", "D0", "all"):
        B = Variant(log, norms, mom, mode)
        if mode == "all": B.sig = [s for s in B.sig if s in mom]
        f = first_M(B, Mmax); res[mode] = f
        print(mode, "no odd M closes up to" if f is None else f"M0 = {f[0]}, (sigma, tau, m0, sigma_d, shift) = {f[1]}, Z_M = {f[2]['Z_M']:.4f}, r_M = {f[2]['r']:.3g}, r_big = {f[2]['r_big']:.3g}")
    ok = res["baseline"] is not None and res["baseline"][0] == 261; print("baseline reproduces M0 = 261:", ok); return 0 if ok else 1


if __name__ == "__main__": sys.exit(main())
