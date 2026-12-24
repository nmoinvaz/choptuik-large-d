#!/usr/bin/env python3
"""trunc_check2.py: the changed lemmas E', V', N', Omega' and D' of proof/A_all_truncation2.md against the exact maps, on random data (#361).

Same instances as trunc_check.py (its `phi`: Phi = c Z with no cut, Phi_M of trunc_fm.py's M-system; fields scaled by rho^j so that a norm is a plain sum over the powers), with the
integral norm eps1 = sum_k |E_k|_sigma / (k + 1) (E = Y^2/2, powers 0 .. J) in place of eps = |E|_sigma:
  E'  the series of the cut equation c_M = 1 + (1/2) int P(c_M E_M) and of the full c, and the sharp scalar case (E = a u^K, K = 40, where the bound is within 2% of exact): |v|_(rho) <= (rho/2) C^ |s|,
      |c_M|_sigma <= C^ = exp(rho eps1 / 2);
  V'  |c - c_M|_psi <= a_c = C^ rho eps1, |Z - Z_M|_psi <= a_W / rho, |Phi - Phi_M|_psi <= Theta' = 2 C^2 y (eps1 + 1/rho), and the two consequences of (psi2) at L = 1, 3;
  N'  the column bound: |(K - K_M) e|_0 <= e^(-sigma (M + 1 - m)) Theta'(y + tau, eps1 + y1 tau + tau^2/2) / tau  (central differences in a real step at the unit column e_(j, m));
  Om  the column of omega: |d_w (A Phi - A Phi_M)|_0 <= e^(-sigma (M + 1)) Theta' / w;
  D'  |delta c|_0 <= (rho/2) C^_0 |Y|_0 and |delta c|_sigma <= (rho/2) C^_sigma y_sigma for delta c = d c_M / d (the column e), the two facts of Lemma D' (central differences).
Every ratio of actual to bound must be at most 1; the largest of each is printed. Two instance families: rho 0.05 (as trunc_check.py) and rho 0.4 with amplitude up to 1.5, where C^ is 2 to 10.
    trunc_check2.py --center=CENTER.json [--mutate=tiny]      Lemma V' at the real center (about 1 minute; tiny: the bound times 1e-14, exit 1)
    trunc_check2.py [--mutate=halfint|intk|nosource|nopropD|colshift]   exit 1 when a ratio is above 1 (about 5 s)
    halfint: eps1 halved;  intk: 1/(k+2) in place of 1/(k+1);  nosource: Theta' without the cut-product sources;  nopropD: D'_0 without C^_0;  colshift: the column bound taken 40 harmonics lower.
    Each exits 1 (the center test: 66 s). The shift of Lemma N' (trunc_bound2.py --mutate=noshift) is not tested to fail here: the column bound is 50 times above the actual column on these instances (N' ratio 2e-2)."""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
_argv = sys.argv; sys.argv = [sys.argv[0]]
import trunc_check as tc
from trunc_fm import hmul

sys.argv = _argv; tc.mutate = None
kw = dict(v[2:].split("=", 1) for v in sys.argv[1:] if v.startswith("--")); mutate = kw.get("mutate")


def hweights(sg, M=None):
    """e^(sigma |mu|) over the harmonic vector, or the weights of the psi-norm of the cut at M"""
    mu = np.abs(np.arange(-tc.H, tc.H + 1)); return np.exp(sg * (mu if M is None else np.maximum(M + 1, 2 * M + 2 - mu)))


def nrm(L, sg, M=None):
    wt = hweights(sg, M); return float(sum(np.abs(v) @ wt for v in L))


def moments(Y, E, sg, tau):
    """y, eps1 of Y + t e with |t| |e|_sigma = tau: y_sigma + tau, e1 + y1 tau + tau^2/2 (e1, y1: the sums of the power's norm over k + 1; section 3)"""
    k0 = 2 if mutate == "intk" else 1; wt = hweights(sg); n = len(Y)
    y = sum(np.abs(Y[j]) @ wt for j in range(n)); y1 = sum(np.abs(Y[j]) @ wt / (j + k0) for j in range(n)); e1 = sum(np.abs(E[k]) @ wt / (k + k0) for k in range(len(E)))
    if mutate == "halfint": e1, y1 = e1 / 2, y1 / 2
    return y + tau, e1 + y1 * tau + tau * tau / 2, y, e1


def theta2(y, e1, rho):
    C = math.exp(rho * e1 / 2); a_c = rho * C * e1; a_W = a_c * y + C * y
    if mutate == "nosource": return (a_c * C * y + C * a_c * y) / rho, C, a_c, a_W
    return (a_c * C * y + C * a_W) / rho + C * C * y / rho, C, a_c, a_W


def full_E(Y, J):
    """E_k = (1/2) sum Y_l Y_(k-l), every power k <= 2J, no cut (scaled fields)"""
    z = np.zeros(2 * tc.H + 1, complex); return [sum((hmul(Y[l], Y[k - l], tc.H, 10 ** 9) for l in range(max(0, k - J), min(k, J) + 1)), z.copy()) / 2 for k in range(2 * J + 1)]


def scalar_sharp():
    """Lemma E' in the sharp case: E = a u^K (one harmonic, K = 40), s = 1; v' = (1/2)(v E + s) solved by the power series; the bound (rho/2) C^ against v(rho), and c = exp((1/2) int E)"""
    K, bad, worst = 40, 0, 0.0
    for x in (0.5, 1.5, 3.0, 5.0):
        eps1 = x; a = eps1 * (K + 1); v = np.zeros(K + 3)                     # scaled variable, rho = 1: E_K = a, eps1 = a / (K + 1) = x, and m v_m = (1/2) sum_l v_l E_(m-1-l) + (1/2) s_(m-1)
        s = np.zeros(K + 3); s[0] = 1.0
        for m in range(1, K + 3):
            acc = 0.5 * s[m - 1]
            if m - 1 - K >= 0: acc += 0.5 * v[m - 1 - K] * a
            v[m] = acc / m
        val = v.sum(); Ch = math.exp(eps1 / 2 * (0.5 if mutate == "halfint" else 1.0)); bnd = 0.5 * Ch; r = val / bnd; worst = max(worst, r); bad += r > 1
    return worst, bad


def center_test(path):
    """Lemma V' at the real center of the D = infinity certificate: |Phi - Phi_M|_0 at M = 61, 81, 101, 121 against the least over sigma of e^(-sigma (M + 1)) Theta' (about 1 minute)"""
    import json
    o = json.load(open(path)); tc.RHO, tc.W, tc.H, tc.J = 41 / 1024, 3.8221359049580500853896953748, 330, 130; Y = [np.zeros(2 * tc.H + 1, complex) for _ in range(tc.J + 2)]
    for v in o["Y"]:
        if v[0] <= tc.J: Y[v[0]][tc.H + v[1]] = complex(v[2] + (v[4] if len(v) > 4 else 0), v[3] + (v[5] if len(v) > 5 else 0))
    full = tc.phi(Y, tc.W, None); E = full_E(Y[:tc.J + 1], tc.J); bad = 0
    for M in (61, 81, 101, 121):
        act = float(np.abs(full - tc.phi(Y, tc.W, M))[:tc.J - 5].sum()); bnd = min(math.exp(-sg * (M + 1)) * theta2(*moments(Y[:tc.J + 1], E, sg, 0.0)[:2], tc.RHO)[0] for sg in (0.1, 0.2, 0.3, 0.4)) * (1e-14 if mutate == "tiny" else 1.0)
        bad += act > bnd; print(f"M {M}: |Phi - Phi_M|_0 = {act:.3e}, bound {bnd:.3e}, ratio {act / bnd:.1e}", flush=True)
    y0 = sum(float(np.abs(Y[j]).sum()) for j in range(tc.J + 1)); e10 = sum(float(np.abs(E[k]).sum()) / (k + 1) for k in range(len(E))); D0 = (tc.RHO / 2) * math.exp(tc.RHO * e10 / 2) * y0 * (1e-14 if mutate == "tiny" else 1.0)
    for m in (1, 31, 71):                                              # Lemma D': |delta c|_0 for the unit column at (0, m), M = 101 cut, central difference
        h = 1e-5; G1, G2 = (tc.phi(tc.shifted(Y, 0, m, s_ * h), tc.W, 101, True)[1] for s_ in (1, -1)); act = nrm([(G1[i] - G2[i]) / (2 * h) for i in range(len(G1))], 0.0)
        bad += act > D0; print(f"column (0, {m}): |delta c|_0 = {act:.3e}, D0 = {D0:.3e}, ratio {act / D0:.2e}", flush=True)
    print("PASS" if not bad else f"{bad} ratios above 1"); return 1 if bad else 0


def main():
    if "center" in kw: return center_test(kw["center"])
    worst, bad = {}, 0
    def note(name, r):
        nonlocal bad; worst[name] = max(worst.get(name, 0.0), r); bad += r > 1 + 1e-12
    r0, b0 = scalar_sharp(); note("E'sharp", r0); bad += 0
    for fam, (RHO, amps) in enumerate(((0.05, ((1, 0.05, 9), (2, 0.3, 9), (3, 1.0, 7), (4, 0.1, 5))), (0.4, ((5, 0.5, 9), (6, 1.0, 7), (7, 1.5, 5))))):
        tc.RHO = RHO; J = tc.J
        for seed, amp, hmax in amps:
            Y = tc.field(np.random.default_rng(seed), amp, hmax); E = full_E(Y, J)
            for M in (3, 5, 7):
                (Ph, Gf, Zf, Ef), (Pm, Gm, Zm, Em) = tc.phi(Y, tc.W, None, True), tc.phi(Y, tc.W, M, True); d = Ph - Pm; rho = RHO
                for sg in (0.1, 0.2, 0.3):
                    y, e1, y0, e10 = moments(Y, E, sg, 0.0); Th, C, a_c, a_W = theta2(y, e1, rho); n = min(len(Gf), len(Gm))
                    note("E'c", nrm(Gm, sg) / C); note("E'cfull", nrm(Gf, sg) / C)
                    note("V'a_c", nrm([Gf[i] - Gm[i] for i in range(n)], sg, M) / a_c); note("V'a_W", rho * nrm([Zf[i] - Zm[i] for i in range(len(Zf))], sg, M) / a_W)
                    note("V'Phi", nrm(list(d), sg, M) / Th)
                    for L in (1, 3):
                        keep = np.abs(np.arange(-tc.H, tc.H + 1)) <= L; note("V'L", nrm([v * keep for v in d], 0.0) / (math.exp(-sg * (2 * M + 2 - L)) * Th))
                    note("V'0", nrm(list(d), 0.0) / (math.exp(-sg * (M + 1)) * Th))
                sg = 0.2; h = 1e-4
                for j in range(3):
                    for m in range(1, M + 7, 2):
                        dcol = tc.col_pair(Y, j, m, h, M)
                        best = min(math.exp(-sg * ((M + 1 - m) + (40 if mutate == "colshift" else 0))) * theta2(*moments(Y, E, sg, 0.0 if mutate == "noshift" else tau)[:2], rho)[0] / tau for tau in (0.1, 0.5, 1.0, 2.0))
                        note("N'", dcol / best)
                hw = 1e-5; dw = np.abs((tc.apply_A(tc.phi(Y, tc.W + hw, None), tc.W + hw) - tc.apply_A(tc.phi(Y, tc.W - hw, None), tc.W - hw)) - (tc.apply_A(tc.phi(Y, tc.W + hw, M), tc.W + hw) - tc.apply_A(tc.phi(Y, tc.W - hw, M), tc.W - hw))).sum() / (2 * hw)
                for sg in (0.1, 0.3):
                    y, e1, _, _ = moments(Y, E, sg, 0.0); note("Om'", dw / (math.exp(-sg * (M + 1)) * theta2(y, e1, rho)[0] / tc.W))
                # D': delta c for the unit column at (0, m) of harmonic m, M cut: c_M from phi's G with the column added (central difference)
                for m in (1, 3, 5):
                    G1, G2 = (tc.phi(tc.shifted(Y, 0, m, s_ * h), tc.W, M, True)[1] for s_ in (1, -1)); dc = [(G1[i] - G2[i]) / (2 * h) for i in range(len(G1))]
                    Ye = [np.zeros(2 * tc.H + 1, complex) for _ in range(1)]; Ye[0][tc.H + m] = 1.0; dE0 = 1.0                         # |delta E|_0 <= |Y|_0 |e|_0 = |Y|_0
                    y0 = sum(float(np.abs(Y[j]).sum()) for j in range(len(Y))); e10 = sum(float(np.abs(E[k]).sum()) / (k + 1) for k in range(len(E))) * (0.5 if mutate == "halfint" else 1.0)
                    C0 = 1.0 if mutate == "nopropD" else math.exp(rho * e10 / 2); note("D'0", nrm(dc, 0.0) / ((rho / 2) * C0 * y0))
                    for sg in (0.1, 0.3):
                        y, e1, _, _ = moments(Y, E, sg, 0.0); note("D'sigma", nrm(dc, sg) / ((rho / 2) * math.exp(rho * e1 / 2) * y * math.exp(sg * m)))
    print("largest ratio actual / bound:", {k: f"{v:.10g}" for k, v in worst.items()}); print("PASS" if not bad else f"{bad} ratios above 1"); return 1 if bad else 0


if __name__ == "__main__": sys.exit(main())
