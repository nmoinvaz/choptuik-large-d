#!/usr/bin/env python3
"""trunc_check.py: Lemmas V, N and the column of w of proof/A_all_truncation.md against the exact maps, on small instances (#361).

Random fields Y (harmonics up to 9, seven powers, amplitude 0.05 to 1, rho 0.05, w 3.8) and cuts M = 3, 5, 7. Phi is c Z with no cut, Phi_M with every product cut at |mu| <= M + 1 (trunc_fm.py's M-system).
  V: |Phi - Phi_M|_0 <= e^(-sigma (M+1)) Theta and |P_L (Phi - Phi_M)|_0 <= e^(-sigma (2M+2-L)) Theta, L = 1, 3, with Theta of trunc_bound.py (Lemma V);
  N: for the unit column e at (j, m), j <= 2, odd m <= M + 6, by central differences in a real step: |(K - K_M)e|_0 <= min over tau of e^(-sigma (M+1-m)) Theta(Y + t e)/tau, K the derivative of Phi;
  W: the derivative in w of A Phi against A Phi_M: |.|_0 <= e^(-sigma (M+1)) Theta / w.
sigma in 0.1, 0.2, 0.3. Every ratio of actual to bound must be at most 1, and the program reports the largest.
    trunc_check.py --center=CENTER.json [--mutate=tiny]      the same Lemma V at the real center (inf130.json of the raw-data repository, 130 powers, 71 harmonics; about 1 minute): |Phi - Phi_M|_0 at M = 61, 81, 101, 121 against
                                                              the least over sigma of e^(-sigma (M + 1)) Theta; tiny: the bound times 10^-14, which must fail
    trunc_check.py [--mutate=nosource|colshift|noprop|notail]     exit 1 when a ratio is above 1
    nosource: Theta without the terms of the cut products (1 - P)(c_M Y), (1 - P)(c_M Z_M);  colshift: the column of N taken 40 harmonics lower in the bound;
  D: Lemma D's near and tail bound (no landing term) against central differences at the columns of harmonic 13, 21, 31, M = 5, 7. Its mutations noprop (D0 without the factor e^(rho |E| / 2))
    and notail (no tail term) do NOT make it fail: the bound is 2000 times above the actual value on these instances, so this part is a consistency check, not a tight one."""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from trunc_fm import hmul

kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate")
RHO, W, H, J = 0.05, 3.8, 70, 6


def phi(Y, w, M, fields=False):
    """Phi = c Z (scaled by rho^j), powers 0 .. J - 1, with no cut (M None) or the cut of the M-system; with fields also c, Z and E (lists of harmonic vectors)"""
    mu = np.arange(-H, H + 1); n = J + 2; z = np.zeros(2 * H + 1, complex); L = [10 ** 9] * 4 if M is None else [M + 1] * 4
    E = [sum((hmul(Y[l], Y[k - l], H, L[0]) for l in range(k + 1)), z.copy()) / 2 for k in range(n)]; G = [z.copy() for _ in range(n)]; G[0][H] = 1
    for m in range(1, n):
        s = sum((hmul(G[l], E[m - 1 - l], H, 10 ** 9) for l in range(m)), z.copy()); s[np.abs(mu) > L[1]] = 0; G[m] = RHO * s / (2 * m)
    Wf = [sum((hmul(G[l], Y[j - l], H, L[2]) for l in range(j + 1)), z.copy()) for j in range(n)]; Zf = [2 * (j + 1) * Wf[j + 1] / (RHO * (2 * j + 2 + 1j * mu * w)) for j in range(n - 1)]
    out = np.array([sum((hmul(G[l], Zf[j - l], H, L[3]) for l in range(j + 1)), z.copy()) for j in range(n - 1)])[:J - 1]
    return (out, G, Zf, E) if fields else out


def apply_A(F, w): mu = np.arange(-H, H + 1); return F / (2 * np.arange(len(F))[:, None] + 1 + 1j * mu[None] * w)


def theta(y, eps):
    g = math.exp(RHO * eps / 2); a_c = RHO * g * g * eps; a_W = a_c * y + g * y
    if mutate == "nosource": return (a_c * g * y + g * a_c * y) / RHO
    return (a_c * g * y + g * a_W) / RHO + g * g * y / RHO


def norms(Y, sg):
    """|Y|_sigma and |Y^2/2|_sigma (exact products)"""
    mu = np.abs(np.arange(-H, H + 1)); wt = np.exp((0 if mutate == "nowt" else sg) * mu); z = np.zeros(2 * H + 1, complex)
    E = [sum((hmul(Y[l], Y[k - l], H, 10 ** 9) for l in range(k + 1)), z.copy()) / 2 for k in range(J + 1)]
    return sum(np.abs(Y[j]) @ wt for j in range(J + 1)), sum(np.abs(E[j]) @ wt for j in range(J + 1))


def field(rng, amp, hmax):
    Y = [np.zeros(2 * H + 1, complex) for _ in range(J + 2)]
    for j in range(J + 1):
        for m in range(1, hmax + 1, 2): v = amp * (rng.normal() + 1j * rng.normal()) * 0.5 ** j; Y[j][H + m] = v; Y[j][H - m] = np.conj(v)
    return Y


def center_test(path):
    """Lemma V at the center of the D = infinity certificate"""
    import json
    o = json.load(open(path)); global RHO, W, H, J
    RHO, W, H, J = 41 / 1024, 3.8221359049580500853896953748, 330, 130; Y = [np.zeros(2 * H + 1, complex) for _ in range(J + 2)]
    for v in o["Y"]:
        if v[0] <= J: Y[v[0]][H + v[1]] = complex(v[2] + (v[4] if len(v) > 4 else 0), v[3] + (v[5] if len(v) > 5 else 0))
    full = phi(Y, W, None); bad = 0
    for M in (61, 81, 101, 121):
        act = float(np.abs(full - phi(Y, W, M))[:J - 5].sum()); bnd = min(math.exp(-sg * (M + 1)) * theta(*norms(Y, sg)) for sg in (0.1, 0.2, 0.3)) * (1e-14 if mutate == "tiny" else 1.0)
        bad += act > bnd; print(f"M {M}: |Phi - Phi_M|_0 = {act:.3e}, bound {bnd:.3e}, ratio {act / bnd:.1e}", flush=True)
    print("PASS" if not bad else f"{bad} ratios above 1"); return 1 if bad else 0


def main():
    if "center" in kw: return center_test(kw["center"])
    worst = {"V": 0.0, "VL": 0.0, "N": 0.0, "W": 0.0}; bad = 0; mu = np.abs(np.arange(-H, H + 1))
    for seed, amp, hmax in ((1, 0.05, 9), (2, 0.3, 9), (3, 1.0, 7), (4, 0.1, 5)):
        Y = field(np.random.default_rng(seed), amp, hmax)
        for M in (3, 5, 7):
            d = phi(Y, W, None) - phi(Y, W, M)
            for sg in (0.1, 0.2, 0.3):
                y, eps = norms(Y, sg); Th = theta(y, eps)
                for name, act, bnd in (("V", np.abs(d).sum(), math.exp(-sg * (M + 1)) * Th), ("VL", max(np.abs(d[:, mu <= L]).sum() / (math.exp(-sg * (2 * M + 2 - L)) * Th) for L in (1, 3)), 1.0)):
                    r = act / bnd; worst[name] = max(worst[name], r); bad += r > 1
            h = 1e-4; sg = 0.2
            for j in range(3):
                for m in range(1, M + 7, 2):
                    dcol = col_pair(Y, j, m, h, M)
                    best = min(math.exp(-sg * ((M + 1 - m) + (40 if mutate == "colshift" else 0))) * theta(norms_t(Y, sg, tau)[0], norms_t(Y, sg, tau)[1]) / tau for tau in (0.1, 0.5, 1.0, 2.0))
                    r = dcol / best; worst["N"] = max(worst["N"], r); bad += r > 1
            hw = 1e-5; dw = np.abs((apply_A(phi(Y, W + hw, None), W + hw) - apply_A(phi(Y, W - hw, None), W - hw)) - (apply_A(phi(Y, W + hw, M), W + hw) - apply_A(phi(Y, W - hw, M), W - hw))).sum() / (2 * hw)
            for sg in (0.1, 0.3):
                y, eps = norms(Y, sg); r = dw / (math.exp(-sg * (M + 1)) * theta(y, eps) / W); worst["W"] = max(worst["W"], r); bad += r > 1
    for seed, amp in ((11, 0.3), (12, 1.0)):
        Y = field(np.random.default_rng(seed), amp, 9)
        for M in (5, 7):
            for mu in (13, 21, 31):
                act, bnd = lemma_d(Y, M, mu); worst["D"] = max(worst.get("D", 0.0), act / bnd); bad += act > bnd
    print("largest ratio actual / bound:", {k: f"{v:.2e}" for k, v in worst.items()}); print("PASS" if not bad else f"{bad} ratios above 1"); return 1 if bad else 0


def lemma_d(Y, M, mu):
    """|A dPhi_M e|_0 for the unit column e = e_(0, mu) by a central difference, against the near/tail bound of Lemma D (no landing term: there is no block here), the least over sigma and the shift s"""
    h = 1e-4; f = lambda sgn: apply_A(phi(shifted(Y, 0, mu, sgn * h), W, M), W); act = np.abs((f(1) - f(-1)) / (2 * h)).sum()
    _, G, Zf, E = phi(Y, W, M, True); nrm = lambda L: sum(float(np.abs(v).sum()) for v in L); nY = sum(np.abs(Y[j]).sum() for j in range(J + 1)); nE = nrm(E[:J + 1]); nc = nrm(G[:J + 1]); nZ = nrm(Zf[:J + 1]); best = np.inf
    for sg in (0.05, 0.1, 0.2, 0.3, 0.5):
        y, eps = norms(Y, sg)
        if RHO * eps / 2 > 600: continue
        g = math.exp(RHO * eps / 2); Ds = (RHO / 2) * g * g * y; Om = g * g / RHO + 2 * g * Ds * y / RHO; D0 = (RHO / 2) * (1 if mutate == "noprop" else math.exp(RHO * nE / 2)) * nc * nY
        for sh in range(1, mu - 1):
            a = (mu - sh) * W; gg = 1 / (2 * a) + 1 / a ** 2; best = min(best, gg * (nc * nc / RHO + nc * D0 * nY / RHO) + D0 * nZ / a + (0 if mutate == "notail" else math.exp(-sg * sh) * Om))
    return act, best


def shifted(Y, j, m, v):
    """a copy of Y with v added to the one coefficient (j, m): Phi is holomorphic in the coefficients, so a real step gives the derivative along the unit column"""
    Z = [y.copy() for y in Y]; Z[j][H + m] += v; return Z


def col_pair(Y, j, m, h, M):
    """|(K - K_M) e|_0 for the unit column e = e_(j, m): central difference of Phi - Phi_M"""
    f = lambda sgn: phi(shifted(Y, j, m, sgn * h), W, None) - phi(shifted(Y, j, m, sgn * h), W, M)
    return np.abs((f(1) - f(-1)) / (2 * h)).sum()


def norms_t(Y, sg, tau):
    """|Y + t e|_sigma and |(Y + t e)^2/2|_sigma bounds for |t| e^(sigma m) = tau (the column's weight is in the Cauchy radius)"""
    y, e = norms(Y, sg); return y + tau, e + y * tau + tau * tau / 2


if __name__ == "__main__": sys.exit(main())
