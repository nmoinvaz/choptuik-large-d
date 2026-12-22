#!/usr/bin/env python3
"""P6 route 3: the two parts of (H2') that no bound covered, in the unit of (H2') (notes/P6_route3.md section 10.12, #361).

UNIT OF (H2').  U_nu = nu Xbar_{nu-2}, Xbar_mu = sup_l |x_{mu,l}| / |T^mu_l| (section 10.4, (H1); attained at l = 0, so
Xbar_mu = |x_{mu,0}|; Xbar_1 = 1).  (H2') asks |Delta R_j / K_nu| <= C_2(nu) U_nu / j^2 for j >= j0 = max(2 nu, 10), with C_2(nu)
growing by at most 4.36 = e^{2 x 0.736} per step of 2 in nu.  Every table of this script is in this unit unless its caption says
"late" (U = nu Xlate, the late maximum of the same ratio over [J/2, J]) or "local".  Heads are sums over j < j0 of
|Delta R_j / K_nu|, divided by U_nu.

THE EXACT LIST (written before any computation; items below are definitions, the identity is what --identity tests)
Setting of section 10.10.1: nu odd >= 3, the first tuned order (nu, nu), T = T^nu, rho_j = T^1_j / T^nu_j, K = K_nu.  Inputs: the
top-degree tables x_m, s_m (m odd <= nu - 2), the lapses g^(k) (k even <= nu - 1, g_0 = 0), channel (k, m = nu - k), the
de-mixing constants E_k = E^(k)[k] (E = exp(-P), P_k = 2 g_1^(k) / (i k w)), c_j = (2j + 2 + i nu w) / (4 (j + 1)), no psi term.
Per channel, with Ss_{m,l} = sum_{k'} sum_{i=1}^{l} g^(k')_i s_{m',l-i}, s_{m,l} = (2l + 1 + i m w) x_{m,l} - Ss_{m,l}:
    Delta R_j / K = near_j + dem_j + rest_j                                                           (exact, all j >= 0)
    near_j = -(1/T_{j+1}) sum_k g^(k)_1 (c_j s_{m,j-1} + x_{m,j})        the i = 1 terms of Ss_j and Sd_{j+1} (s_{m,-1} := 0, j = 0)
    dem_j  = sum_k E_k (x_{m,j+1}/T_{j+1} - x_{m,j}/T_j)                  the de-mixing
    rest_j = -(1/T_{j+1}) sum_k [c_j sum_{i=2}^{j} g_i s_{m,j-i} + sum_{i=2}^{j+1} g_i x_{m,j+1-i}]       i >= 2: section 10.10's rest
Late form u_m(l) = x_{m,l} / T^1_l, q_m = q_1 [e^{m-1}] e^P exact (q_1 = -i), delta_m(l) = u_m(l) - q_m, Theta_m(l) = Ss_{m,l} / T^1_l,
a^lam_j = (j + alpha)(j + beta)/(j + 1), alpha = (1 + i lam w)/2, beta = (2 + i lam w)/2, P_j = (a^1_j - a^nu_j)/a^nu_j,
Phi_j(m) = c_j (2j - 1 + i m w) / a^1_{j-1}, nu1_j(m) = (Phi_j(m) + 1)/a^nu_j - 2/j, mu1_j = P_j - i w (1 - nu)/j.
  (1/j part)  A_j = (rho_j / j) [ -2 sum_k g_1^(k) q_m + i w (1 - nu) sum_k E_k q_m ]  = near lead + dem lead, and = 0 (section 10.9)
  (rest)      rest_j, bounded by B8, B8s, B9 (section 10.10) for j >= j0
  (the list)  the six terms no bound covers, together near_j + dem_j - A_j, per channel:
    N1_j = - rho_j g_1 q_m nu1_j(m)                           the rational part of the near end (exact q_m, no delta)
    N2_j = - rho_j g_1 Phi_j(m) delta_m(j-1) / a^nu_j         the 1/l correction of u at j - 1
    N3_j = - rho_j g_1 delta_m(j) / a^nu_j                    the 1/l correction of u at j
    N4_j = + rho_j g_1 c_j Theta_m(j-1) / (a^1_{j-1} a^nu_j)  the i >= 2 part of Ss at the near end
    M1_j = + rho_j E_k q_m mu1_j                              the rational part of the de-mixing
    M2_j = + rho_j E_k P_j delta_m(j+1)                       the cross term of the de-mixing
    M3_j = + rho_j E_k (u_m(j+1) - u_m(j))                    the difference of u: the q'_m part (section 10.9.6 item 2)
  Identity (j >= 1):  Delta R_j / K = A_j + rest_j + sum_k (N1 + N2 + N3 + N4 + M1 + M2 + M3)_k.
  The first five N, M terms and M3 are "the i = 1 near-end and de-mixing j^-2 terms" of the issue; N1, M1 are rational in j times
  the exact constants; N2, N3, M2 need delta_m = O(1/l); M3 needs u_m(l+1) - u_m(l) = O(l^-2); N4 needs |Theta_m| bounded (B8s).
  Nothing else: there is no far end beyond rest (i = j + 1 of Sd is in rest), no psi term, no i = 2 near end outside rest.
  Counting twice or dropping: --mutate=drop_N4, drop_M2, dup_N3, rest_i1 (rest from i = 1, double-counting the near end),
  drop_Ldem (the de-mixing lead left out of A_j).  Each must make --identity exit 1.

MODES
    --dump F K J     tables (x, s, g, dR) of amp_flint_par (phys fit, 640 bits, K = 13, J = 800) with 75-digit strings
    --identity F     item 1: the identity above against the dump's Delta R_j (route3_tuned's exact recursion), nu = 3..11, 2 <= j <= 200;
                     near + dem + rest against R_{j+1}/K - R_j/K from the table x_nu for 0 <= j <= 200; A_j = 0
    --lemmas         the hand inequalities of section 10.12 at small numbers (nu = 3, 5; j = 1, 5, 10), directions named
    --bound F        item 2: majorants of the list for j >= j0, constants C^end_nu in the unit of (H2'), their per-step factors
    --head F         item 3: the head j < j0 (truth, the bound the lemmas give as they stand, the bound with the early coefficients)
    --truth F        item 4: the actual sums and maxima of every part, nu = 3..13, J = 800, in the unit of (H2')
    --verdict F      item 5: the table of the parts, bounds, truths and per-step factors against 4.36
    --planted        the readers (per-step factor, slope) on synthetic data with known answers

RULES (written before any run)
 1. Identity (gating).  For every odd nu = 3..11 and 2 <= j <= 200: |Delta R_j(dump) - [A + rest + list]| <= 10^-30 |Delta R_j(dump)|.
    The same for near + dem + rest.  For 0 <= j <= 200 near + dem + rest equals the increment of R_j/K = (x_nu + sum E x_m)_j / T^nu_j
    to 10^-30 of |Delta R_j| (j = 0, 1 are not in the dump's Delta R).  |A_j| <= 10^-30 |near lead|.  Tables at 200 bits from 75 digits.
 2. Envelopes are named hypotheses, measured: eps_m(nu) = max_{l >= j0-1} (l+1) |delta_m(l)|, d_m(nu) = max_{l >= j0-1} (l+1)(l+2) |u_m(l+1) - u_m(l)|
    over l < J; they are valid by construction on l < J.  Gate: the max over l < J/2 is at least 0.9 of the max over l < J (the two-part form
    has settled), else the row is flagged and not read.  Theta_m is bounded by varsigma_m of B8s (proved), not measured.
 3. Majorants of the list for j0 <= j < J (rho-bar = |rho_{j0}|, |rho_j| <= rho-bar by B2(i)); each bound must be >= the exact |term| at
    every (nu, j) (gating; violation: |actual| > bound (1 + 1e-9)):
       |N1 + M1|  <= rho-bar | sum_k g_1 q nu1_j(m) - sum_k E_k q mu1_j | (exact complex sums over k first, then the modulus; a bound, not an estimate)
       |N2| <= rho-bar sum |g_1| |Phi_j(m)| eps_m / (j |a^nu_j|),   |N3| <= rho-bar sum |g_1| eps_m / ((j+1) |a^nu_j|),
       |N4| <= rho-bar sum |g_1| |c_j| varsigma_m / (|a^1_{j-1}| |a^nu_j|),
       |M2| <= rho-bar sum |E_k| |P_j| eps_m / (j + 2),   |M3| <= rho-bar sum |E_k| d_m / ((j+1)(j+2)).
    C^end_nu = max over j0 <= j < J of j^2 (sum of these bounds) / U_nu.  j >= J is a named gap: the scaled bound at j = J - 2 against its
    maximum is printed.
 4. Per-step factors f(nu) = c(nu) / c(nu - 2) at nu = 7, 9, 11, 13 (c a constant in the unit of (H2')), read against 4.36.  A part passes if
    every step is at most 4.36.  Slope s of ln c on nu over nu = 5..13 is printed (c = e^{2s} per step).  The late unit is printed beside it.
 5. Head: the three numbers truth (exact), H_X (B8, B8s, B9 per-j form and B7h with the peak X_m; every lemma holds for every j as stated, with
    exact finite sums for U_j, V'_j, V_j: proved in 10.12) and H_e (the same with the envelope that keeps the first 16 coefficients exact,
    section 10.11's L2e, which is a hypothesis).  A bound below the truth is a defect (gating).
 6. Small numbers (printed, directions named): nu = 3, 5 and j = 1, 5, 10: exact |near|, |dem|, |rest| against their bounds.
 7. Planted: synthetic parts with a known C_2(nu) fixed / growing like 5^(nu/2) / falling; the reader must give bounded / growing / falling.
 8. Controls (each exits 1): the identity mutations of the list above; --mutate=Esmall (eps/3: rule 3 fires), --mutate=dsmall (d/3),
    --mutate=varsmall (varsigma/20: N4 fires), --mutate=plant (3 x the bound added to the exact list at five j), --planted --mutate=nonu.
 9. Every number quoted comes from this script's output; times from `date -u`; the dump of the run is written to ~/out361g.
 10. Status words as in AGENTS.md.  Directions of every inequality are named in section 10.12 and tested in --lemmas.
FORECASTS: ~/out361g/forecast.md (written before the runs).
"""
import json
import math
import os
import sys
import time

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import mpmath as mp                                                    # noqa: E402
import numpy as np                                                     # noqa: E402
from flint import acb, acb_poly, arb, ctx                              # noqa: E402

import route3_late as RL                                               # noqa: E402
import route3_rest as RR                                               # noqa: E402

STEP_BAR = math.exp(2 * 0.736)                                         # 4.36
DIGITS = 75


# ---------------------------------------------------------------------------------------------- the dump

def run_dump(K, J, out):
    import route3_tuned as RT
    t0 = time.time()
    mp.mp.dps = 80
    A = RT.Seq(1.0, K, J, prec=640, dps=80, fit="phys")
    A.run(verbose=False)
    print(f"[{time.time() - t0:.0f} s] expansion", flush=True)
    H = A.H

    def cs(z):
        v = RT.AF.to_mp(z)
        return [mp.nstr(v.real, DIGITS), mp.nstr(v.imag, DIGITS)]
    rec = {"K": K, "J": J, "w": mp.nstr(A.wmp, 80), "digits": DIGITS}
    rec["x"] = {m: [cs(row[H + m]) for row in A.d[m]] for m in range(1, K + 1, 2) if m in A.d}
    rec["s"] = {m: [cs(row[H + m]) for row in A.s[m]] for m in range(1, K - 1, 2) if m in A.s}
    rec["g"] = {k: [cs(row[H + k]) for row in A.g[k]] for k in range(2, K, 2) if k in A.g}
    rec["dR"] = {}
    for nu in range(3, K + 1, 2):
        ys, invK, errs = A.R_seq(nu, nu)
        inc = [(ys[j - 1] - ys[j - 2]) * invK for j in range(2, len(ys) + 1)]       # index j - 2: DR_j / K_nu, j = 2..J-1
        rec["dR"][nu] = [[mp.nstr(z.real, DIGITS), mp.nstr(z.imag, DIGITS)] for z in inc]
    json.dump(rec, open(out, "w"))
    print(f"[{time.time() - t0:.0f} s] wrote {out}")
    return True


def main():
    if "--dump" in sys.argv:
        i = sys.argv.index("--dump")
        return run_dump(int(sys.argv[i + 2]), int(sys.argv[i + 3]), sys.argv[i + 1])
    raise SystemExit("modes not written yet")


if __name__ == "__main__":
    good = main()
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
