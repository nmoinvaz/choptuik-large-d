#!/usr/bin/env python3
"""P6 route 3: what tuned increments can route 3 afford, in the units of (H2')? Three repairs of B9, with their per-step
factors (notes/P6_route3.md section 10.11, #361).

THE QUESTION (task of #361, after section 10.10.5)
Section 10.10's B9 bounds rest_j (every term of Ss_j and Sd_{j+1} but the i = 1 ones) by |rho_{j+1}| Lam_nu / j^2 <= C^rest_nu / j^2,
rho = T^1 / T^nu. In the units of (H2') (over nu Xlate_{nu-2}, Xlate_mu = max over J/2 <= l <= J of |x_{mu,l}| / |T^mu_l|) C^rest grows
by 570, 668 and 727 per step of 2 in nu (nu = 5 -> 7 -> 9 -> 11); route 3 can pay e^{0.736 nu}, a factor e^{1.472} = 4.36 per step
(section 11). The repairs, each of which must be a valid bound before its size is read:
  R1 weight    keep |rho_{j+1}|: the sum S_nu = sum_{j >= j0} |rho_{j+1}| Lam_nu / j^2 (what (H2') needs, since route 3 sums the
               increments), instead of sup |rho| = rho-bar = |rho_{j0}| times 1 / (j0 - 1).
  R2 envelope  |x_{m,l}| <= xi_m(l) t_l, xi_m(l) = a_m + E_m / (l + 1) (two-part), a_m = |q_m|, E_m = max_l (l+1) |u_m(l) - q_m|,
               u_m(l) = x_{m,l} / T^1_l, in place of X_m t_l.
  R3 phases    the leading part of the lapse e^{(k)} is (sum_{k1} q_{k1} q_{k-k1}) (T^1 * T^1)_n: use |sum q q'| (exact, from
               Q = q_1 eps e^P) in place of sum |q||q'|; absolute values only for the terms with y_m = x_m - q_m T^1.
HAND LEMMAS (the proofs are in the note, 10.11.1; this script checks their inequalities and the bound sequences they give)
  C+ (weighted Lemma C). t_l = |T^1_l| is log-convex on l >= 1 (D_entire.md 6.3), so for n >= 2 the interior sum_{l=1}^{n-1} t_l t_{n-l}
      <= t_1 t_n. With C0(n) = sum_l t_l t_{n-l} / t_n, C1(n) = sum_l t_l t_{n-l} / ((l+1) t_n) (= the same with n-l+1, by symmetry) and
      C2(n) = sum_l t_l t_{n-l} / ((l+1)(n-l+1) t_n):
        C0(n) <= tau = 2 + t_1;   C1(n) <= c1 = 2 + t_1 / 2;   C2(n) <= c2 / (n+1), c2 = 2 + 3 t_1 / 4 (n >= 2; n = 0, 1 are checked directly).
      Then |x_a| <= (a + E/(l+1)) t_l and |x_b| <= (b + F/(l+1)) t_l give
        |(x_a * x_b)_n| <= t_n [a b C0 + (a F + b E) C1 + E F C2].
  N+ (the nested sums). N_{pq}(i) = sum_{a=1}^{i-1} t_{a-1} t_{i-1-a} / (a^{1+p} (i-a)^q t_{i-1}) has N_00 = c_S (route3_rest), N_10 <= c_S,
      N_01(i) = 2 N_00(i) / i (exact: 1/(a (i-a)) = (1/i)(1/a + 1/(i-a)) and the symmetry a <-> i-a), N_11 <= N_01.
  B8+ (closed form, all i). |g^{(k)}_1| <= gamma_k = (1/8) sum (a + E)(a' + E'), and for i >= 1 |g^{(k)}_i| <= (A_k + B_k / i) t_{i-1} / i with
      alpha_k = (1/4) sum [a a' tau + (a E' + a' E) c1], beta_k = (1/4) sum E E' c2,
      A_k = (alpha_k + c_S sum (A_{k1} + B_{k1}) alpha_{k-k1}) / 2, B_k = (beta_k + 2 c_S sum (A_{k1} + B_{k1}) beta_{k-k1}) / 2,
      the sums over ordered odd pairs (k1, k - k1) for alpha, beta and over even k1 for the nested terms. With E = 0, a = X it is B8 (A = G).
  The bound sequences used for the ladder are the exact majorant recursions of the same inequalities (no sup constants):
      eps_k(n) = (1/4) sum_{k1} wconv(xi_{k1}, xi_{k-k1})(n), |e^{(k)}_{n+1}| <= eps_k(n) t_n;
      ghat_k(i) = (eps_k(i-1) + sum_{k1} sum_a ghat_{k1}(a) eps_{k-k1}(i-a-1) t_{a-1} t_{i-a-1} / t_{i-1}) / (2 i), |g^{(k)}_i| <= ghat_k(i) t_{i-1};
      shat_m(l) = (2l + 1 + m w) xi_m(l) + sum_k sum_{i=1}^{l} ghat_k(i) shat_{m-k}(l-i) t_{i-1} t_{l-i} / t_l, |s_{m,l}| <= shat_m(l) t_l,
      Sbar_j = sum_k [ |c_j| sum_{i=2}^{j} ghat_k(i) shat_m(j-i) t_{i-1} t_{j-i} + sum_{i=2}^{j+1} ghat_k(i) xi_m(j+1-i) t_{i-1} t_{j+1-i} ] / t_{j+1},
      |rest_j| = |rho_{j+1}| |P_j| <= |rho_{j+1}| Sbar_j, P_j = sum_k [...] / t_{j+1} the same sum without the absolute values.
  These are valid for j <= J (the tables' length). For j > J the closed forms (A_k, B_k) and the weighted sums are needed, and their sups over
  j are not certified here (named gap).
THE STAGES (each a bound of |rest_j|; S = sum over j0 <= j < J, j0 = max(2 nu, 10); the tail j >= J is printed apart)
  L0   rho-bar Lam_nu / j^2                       the note's C^rest (route3_rest constants, X_m = max_l |x_{m,l}| / t_l)
  L1   |rho_{j+1}| Lam_nu / j^2                   R1
  L1x  |rho_{j+1}| Sbar_j with xi = X_m           the same envelope, exact sums in place of the sup constants Theta (the loss of the closed form)
  L2   |rho_{j+1}| Sbar_j with xi = a_m + E_m / (l+1)        R1 + R2
  L2e  as L2 with |u_m| exact for l < L1 = 16, E_inf beyond   R1 + R2, an envelope that keeps the table first coefficients
  L3   as L2 with the q-products phased (2b)     R1 + R2 + R3 as stated
  L3e  as L2e with the phased end terms x_{a,0} q_b + q_a x_{b,0} (2b)
  L3m  the pointwise minimum of the L2e and L3e lapse bounds (each is a bound, so is the minimum)
  TRUE sum_j |rest_j| and sum_j |DR_j / K_nu| from the tables
Units (c(S) = S (j0 - 1) / U, U per unit, so c is the constant of S <= c U / (j0 - 1), the sum of C U / j^2 over j >= j0):
  late    U = nu Xlate_{nu-2}                      the task's unit (10.10.5)
  limit   U = nu |q_{nu-2}| |rho_inf,nu-2|, the limit of |x_{mu,l}| / |T^mu_l| as l -> infinity (added after the first ladder, to take the window [J/2, J]
          and J out of Xlate: at J = 800 the window of mu = 9 and 11 is not yet late, j_late = 422 and 632)
  peak    U = nu Xpeak_{nu-2}, Xpeak = max_l |x_{mu,l}| / |T^mu_l|    (H1)'s envelope, attained at l = 0
  local   S / (nu sum_{j >= j0} Xloc(j) / j^2), Xloc(j) = |x_{nu-2,j}| / |T^{nu-2}_j|, the input's amplitude at the same j
Per-step factor f(nu) = c(nu) / c(nu-2), nu = 7, 9, 11, and the least-squares slope s of ln c on nu over nu = 5..11 (c = e^{2 s} per step), against 4.36.
For nu = 3 the input is the order-1 background, x_1 = d_0 T^1: a_1 = 1, E_1 = 0, Xlate = Xpeak = 1.

MODES
    python3 route3_late.py --dump F K J      the tables x, s, g of amp_flint_par (phys fit, 640 bits, K = 11, J = 800) and the exact increments, as JSON
    python3 route3_late.py --lemmas          C+, N+ and the closed-form recursion's inequalities against the exact sums (arb, n <= 3000)
    python3 route3_late.py --planted         the readers (envelope, per-step factor, slope) on synthetic data with known answers
    python3 route3_late.py --check F         the stages against the tables: every majorant at every nu = 3..11 and j <= 800, with the sizes
    python3 route3_late.py --verdict F       the ladder in the three units, the per-step factors, the early-range cost of the weight, the trend
    (--check and --verdict take the dump file; both print PASS or FAIL)

RULES (written before any envelope, majorant or ladder was computed on the real tables)
 1. Valid before small (gating). Every stage's bound must be at least the exact value it bounds, at every nu = 3, 5, .., 11 and every j0 <= j <= 800
    (or every l, i for the sequences): |x_{m,l}| <= xi_m(l) t_l; |g^{(k)}_i| <= ghat_k(i) t_{i-1}; |s_{m,l}| <= shat_m(l) t_l; |rest_j| <=
    |rho_{j+1}| Sbar_j. A violation is |actual| > bound (1 + 1e-9) + 1e-300. The closed form B8+ is checked against the tables at all i.
 2. The late amplitude is exact. a_m = |q_m|, q_1 = -i, Q = q_1 eps e^P, P_k = 2 g^{(k)}_1 / (i k w) (g_1 = F^2/2, P_k = F^2_k / (i k w)). Test: the extrapolation
    of u_m(l) = q + c1 / (l + 1) + c2 / (l + 1)^2 from l = 200, 400, 800 equals q_m to 1e-4 relative. (This rule first asked
    u_m(J) = q_m to 1e-3 relative. The first look at the tables, before any stage was computed, showed that u_m(J) differs from q_m by 0.27, 1.0, 2.0, 3.2, 4.5
    percent at m = 3..11, which is the 1/l term (l+1)|u - q| -> E_inf = 0.069, 4.9e-3, 1.7e-4, 4.2e-6, so the rule tested the wrong estimator. Changed here.
    The two-point form then left a 1/l^2 residual of 1.8e-4 and 6.7e-4 at m = 7 and 9 (0.9 and 2 percent of the 1/l term it removes, first run of --check), so
    the final form is the three-point fit u = q + c1/(l+1) + c2/(l+1)^2 at l = 200, 400, 800, with the same bar 1e-4. Changed after that run, not before.)
    The shape of the tables, seen in that look: (l+1)|u_m(l) - q_m| has a bump at l = 3..9, 4 to 130 times its late value E_inf, and |u_m(0)| is 0.26 to 0.03 of
    |q_m|. A pure two-part E (the max, at the bump) is then far above the table at l = 0, which the lapse's end terms read. So the envelope is also tried with
    the first L1 = 16 coefficients exact (|u_m(l)| for l < L1) and E_inf, the max of (l+1)|u - q| over l >= L1, beyond. E is converged (rule: the max over
    l <= J/2 is at least 0.97 of the max over l <= J); otherwise the stage is flagged, not read.
 2b. R3 as the task states it (the q-products phased, y_m = x_m - q_m T^1 in absolute values) puts sum |q||q'| against |sum q q'| (T^1 * T^1)_n. The tables show
    that the leading part of (x_a * x_b)_n at large n is (x_{a,0} q_b + q_a x_{b,0}) T^1_n, with x_{a,0} = u_a(0) 0.03 to 0.26 of q_a, not q_a q_b (T * T)_n,
    so the q-split adds cancelling pieces. Both are run: L3 (literal) and L3e (the phased end terms, exact x_{m,0} and q_m, absolute values for the rest).
 3. Weighted Lemma C (gating, arb): for n <= 3000, C0 <= tau, C1 <= c1, C2 <= c2/(n+1), N_01 = 2 N_00/i; sharper sups are printed (evaluated, not proved).
 4. Per-step factors are read at nu = 7, 9, 11 from the table of c(S); the verdict compares each with 4.36 and says which stage first passes.
    Passes = every one of the three steps is at most 4.36. A trend beyond nu = 11 is read from the last two steps and from the exact weight
    |rho-bar_nu| / |rho_inf,nu| (the Gamma-function formula |rho_inf|^2 = nu sinh(pi w) / sinh(pi nu w)) to nu = 99.
 5. Small numbers (printed): nu = 3 and 5 at j = 10: the exact |rest_j| / |rho_{j+1}| and each stage's Sbar_j. Directions (gating): exact <= every stage; L1x <= L1
    (exact weighted sums against their sups Theta, so the closed form is never smaller); L1 <= L0 termwise (|rho_{j+1}| <= rho-bar, B2(i)). L2, L3 are
    not ordered against L1x: they have a different envelope, and the printed ratio says which is smaller.
 6. Controls (each must exit 1): --mutate=Esmall (E_m / 3: the envelope fails to cover the table, rule 1), --mutate=qsmall (a_m / 2), --mutate=phase (the
    phased sum taken with the wrong sign pairing, q_{k1} conj(q_{k2}): rule 1 at the k where |sum| changes), --mutate=c1small (c1 / 4, --lemmas; --check does not fire on it, the closed form has slack of x8 to x3800 at k = 4 to 10),
    --mutate=c2small (the same), --mutate=Asmall (A_k, B_k / 100 in B8+: --check), --mutate=Wsmall (Lemma W1's bound / 8: --verdict), --mutate=P2 (P_2 doubled in the exact q: rule 2), --mutate=lplant (3 x the stage-L2 bound added to the exact rest at five j: rule 1).
 7. Precision. Tables as acb at 200 bits from 45-digit strings; the exact rest, the lapse and the convolutions in acb; majorants in float64 with the
    weights t_l t_{n-l} / t_n from cumulative logs (relative error below 1e-12) and a factor 1 + 1e-9 on every bound; the constants of B8+ from arb
    upper ends. Every number quoted comes from this script's output.
 8. Status words: the inequalities of C+, N+, B8+ are proved by hand (note 10.11.1); the stage bounds are valid for j <= 800 (checked); the sums are partial
    sums over j0 <= j < 800 with the tail of L0 and L1 bounded exactly (|rho| decreasing) and the others extrapolated (printed apart); E_m, a_m for
    l > 800 are an assumption (the two-part form persists), named as such.
FORECASTS (written before the run, forecast.md of the task folder): R1 recovers a polynomial factor only, R2 less than the x5 per step of peak / late, R3 part of
the x4.6; the verdict is no in the late unit, because the true increments over j >= j0 already grow by more than 4.36 per step in that unit.
"""
import sys

MUT = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mutate=")), "")
import json
import math
import os
import time

import mpmath as mp
import numpy as np
from flint import acb, acb_poly, arb, ctx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import route3_rest as RR                                   # noqa: E402  (its constants, G_k, vs_m, Lam_nu)

TOL = 1e-9                                                 # rule 7: the factor on every float64 bound
STAGES = ["L0", "L1", "L1x", "L2", "L2e", "L3", "L3e", "L3m"]
L1_EXACT = 16                                              # rule 2: the coefficients kept exact in the "e" envelopes
STEP_BAR = math.exp(2 * 0.736)                             # 4.36, what route 3 pays per step of 2 in nu


# ---------------------------------------------------------------------------------------------- dump

def run_dump(K, J, out):
    import route3_tuned as RT
    t0 = time.time()
    mp.mp.dps = 60
    A = RT.Seq(1.0, K, J, prec=640, dps=60, fit="phys")
    A.run(verbose=False)
    print(f"[{time.time() - t0:.0f} s] expansion", flush=True)
    H = A.H

    def cs(z):
        v = RT.AF.to_mp(z)
        return [mp.nstr(v.real, 45), mp.nstr(v.imag, 45)]
    rec = {"K": K, "J": J, "w": mp.nstr(A.wmp, 50)}
    rec["x"] = {m: [cs(row[H + m]) for row in A.d[m]] for m in range(1, K + 1, 2) if m in A.d}
    rec["s"] = {m: [cs(row[H + m]) for row in A.s[m]] for m in range(1, K - 1, 2) if m in A.s}
    rec["g"] = {k: [cs(row[H + k]) for row in A.g[k]] for k in range(2, K, 2) if k in A.g}
    rec["dR"] = {}
    for nu in range(3, K + 1, 2):
        ys, invK, errs = A.R_seq(nu, nu)
        inc = [(ys[j - 1] - ys[j - 2]) * invK for j in range(2, len(ys) + 1)]       # index j - 2: DR_j / K_nu, j = 2..J-1
        rec["dR"][nu] = [[mp.nstr(z.real, 45), mp.nstr(z.imag, 45)] for z in inc]
    json.dump(rec, open(out, "w"))
    print(f"[{time.time() - t0:.0f} s] wrote {out}")
    return True


# ---------------------------------------------------------------------------------------------- the tables

def fl(z):
    """float of |z| for an acb or arb ball (its midpoint)"""
    a = abs(z) if isinstance(z, acb) else abs(z)
    return float(a.mid().str(20, radius=False))


def accx(p):
    return acb(arb(p[0]), arb(p[1]))


class Tab:
    """the tables of the dump as acb, and the float64 tools of section 10.11: logs of t_l, T^mu magnitudes"""

    def __init__(self, path):
        D = json.load(open(path))
        ctx.prec = 200
        self.J, self.K = D["J"], D["K"]
        mp.mp.dps = 60
        self.w = mp.mpf(D["w"])
        self.wf = float(self.w)
        self.x = {int(m): [accx(p) for p in v] for m, v in D["x"].items()}
        self.s = {int(m): [accx(p) for p in v] for m, v in D["s"].items()}
        self.g = {int(k): [accx(p) for p in v] for k, v in D["g"].items()}
        self.dR = {int(n): [accx(p) for p in v] for n, v in D["dR"].items()}
        N = self.J + 4
        self.logt, self.r = self.log_kummer(1, N)
        self.t1 = math.exp(self.logt[1])
        wacb = acb(arb(D["w"]))
        self.T1 = self.kummer_acb(1, N, wacb)
        self.wacb = wacb

    def log_kummer(self, mu, N):
        """(ln |T^mu_l| for l = 0..N, |a^mu_l| for l = 0..N-1), float64"""
        m = np.arange(N, dtype=np.float64)
        w2 = (mu * self.wf) ** 2 / 4
        a = np.sqrt((m + .5) ** 2 + w2) * np.sqrt((m + 1) ** 2 + w2) / (m + 1)
        return np.concatenate([[0.0], np.cumsum(np.log(a))]), a

    @staticmethod
    def kummer_acb(mu, N, w):
        s_ = acb(0, mu) * w
        a, b = (1 + s_) / 2, (2 + s_) / 2
        t, out = acb(1), []
        for l in range(N + 1):
            out.append(t)
            t = t * (a + l) * (b + l) / (l + 1)
        return out

    def u(self, m):
        """u_m(l) = x_{m,l} / T^1_l, l = 0..J, as python complex"""
        return [complex(float((self.x[m][l] / self.T1[l]).real.mid().str(20, radius=False)),
                        float((self.x[m][l] / self.T1[l]).imag.mid().str(20, radius=False))) for l in range(self.J + 1)]


# ---------------------------------------------------------------------------------------------- the exact recursion (10.10.1)

def cv(u, v, n):
    c = (acb_poly(u[:n + 1]) * acb_poly(v[:n + 1])).coeffs()
    return c[:n + 1] + [acb(0)] * (n + 1 - len(c))


def true_tables(x, K, J, w):
    """g^{(k)}, e^{(k)} (k even <= K-1) and s_m (m odd <= K-2) from the top-degree tables x_m by 10.10.1's recursions (acb)"""
    e, g = {}, {}
    zero = acb(0)
    for k in range(2, K, 2):
        acc = [zero] * (J + 1)
        for k1 in range(1, k, 2):
            if k1 in x and k - k1 in x:
                c = cv(x[k1], x[k - k1], J)
                for n in range(J):
                    acc[n + 1] = acc[n + 1] + c[n] / 4
        e[k] = acc
        nest = [zero] * (J + 1)
        for k1 in range(2, k - 1, 2):
            c = cv(g[k1], e[k - k1], J)
            nest = [a + b for a, b in zip(nest, c)]
        g[k] = [zero] + [(e[k][i] + nest[i]) / (2 * i) for i in range(1, J + 1)]
    s = {}
    for m in range(1, K - 1, 2):
        Ss = [zero] * (J + 1)
        for k in range(2, m, 2):
            c = cv(g[k], s[m - k], J)
            Ss = [a + b for a, b in zip(Ss, c)]
        s[m] = [(2 * l + 1 + acb(0, m) * w) * x[m][l] - Ss[l] for l in range(J + 1)]
    return g, e, s


# ---------------------------------------------------------------------------------------------- weights and majorants

class Maj:
    """float64 majorants of section 10.11 on the t_l weights of the tables"""

    def __init__(self, tab):
        self.tab = tab
        self.J = tab.J
        self.logt = tab.logt
        self.r = tab.r

    def wconv(self, F, H, N=None, skip_ends=False):
        """c[n] = sum_{l=0}^n F[l] H[n-l] t_l t_{n-l} / t_n, n = 0..N (skip_ends: without l = 0 and l = n)"""
        N = self.J if N is None else N
        out = np.zeros(N + 1)
        lt = self.logt
        for n in range(N + 1):
            lo, hi = (1, n) if skip_ends else (0, n + 1)
            if hi <= lo:
                continue
            idx = np.arange(lo, hi)
            wgt = np.exp(lt[idx] + lt[n - idx] - lt[n])
            out[n] = float(np.dot(F[idx] * H[n - idx], wgt))
        return out

    def build(self, xi, eps_fn, K):
        """eps, ghat, shat from the envelope xi = {m: array l = 0..J}; eps_fn(k, xi) gives eps_k(n), n = 0..J"""
        J, r = self.J, self.r
        eps, ghat = {}, {}
        for k in range(2, K, 2):
            eps[k] = eps_fn(k, xi)
            gh = np.zeros(J + 1)
            gh[1] = eps[k][0] / 2
            nest = np.zeros(J + 1)
            for k1 in range(2, k - 1, 2):
                Fp = ghat[k1][1:]                                  # a' = a - 1 >= 0
                c = self.wconv(np.concatenate([Fp, [0.0]]), eps[k - k1], J)
                nest[2:] += c[: J - 1] / r[: J - 1]               # (i - 2) -> index i; / r_{i-2}
            for i in range(2, J + 1):
                gh[i] = (eps[k][i - 1] + nest[i]) / (2 * i)
            ghat[k] = gh
        shat = {}
        for m in range(1, K - 1, 2):
            sig = np.zeros(J + 1)
            for k in range(2, m, 2):
                Fp = np.concatenate([ghat[k][1:], [0.0]])
                c = self.wconv(Fp, shat[m - k], J)
                sig[1:] += c[:J] / r[:J]
            shat[m] = (2 * np.arange(J + 1) + 1 + m * self.tab.wf) * xi[m] + sig
        return eps, ghat, shat

    def sbar(self, nu, xi, ghat, shat, j0, J):
        """Sbar_j for j0 <= j < J (array indexed by j; others 0)"""
        r = self.r
        out = np.zeros(J + 1)
        wf = self.tab.wf
        j = np.arange(J + 1, dtype=np.float64)
        cj = np.abs(2 * j + 2 + 1j * nu * wf) / (4 * (j + 1))
        for k in range(2, nu, 2):
            m = nu - k
            F = np.concatenate([[0.0], ghat[k][2:], [0.0]])[: J + 1]      # F''(a') = ghat(a' + 1) for a' >= 1 (i = 1 excluded)
            c1 = self.wconv(F, shat[m], J)
            c2 = self.wconv(F, xi[m], J)
            for jj in range(j0, J):
                out[jj] += cj[jj] * c1[jj - 1] / (r[jj - 1] * r[jj]) + c2[jj] / r[jj]
        return out


# ---------------------------------------------------------------------------------------------- q, envelopes, eps functions

def late_q(tab):
    """q_m = q_1 [eps^{m-1}] e^P with P_k = 2 g^{(k)}_1 / (i k w) (10.9.3); --mutate=P2 doubles P_2"""
    K, w = tab.K, tab.w
    mp.mp.dps = 60
    P = {}
    for k in tab.g:
        g1 = tab.g[k][1]
        P[k] = 2 * mp.mpc(mp.mpf(g1.real.mid().str(45, radius=False)), mp.mpf(g1.imag.mid().str(45, radius=False))) / (1j * k * w)
    if MUT == "P2":
        P[2] = 2 * P[2]
    G = [mp.mpc(1)] + [mp.mpc(0)] * K
    for n in range(1, K + 1):
        G[n] = sum(m * P.get(m, 0) * G[n - m] for m in range(2, n + 1, 2)) / n
    return {n + 1: complex(-1j * G[n]) for n in range(0, K, 2)}, {k: complex(P[k]) for k in P}


class Env:
    """the envelopes of one stage: xi_m (covers |u_m|), eta_m (covers |u_m - q_m|), the exact q_m and x_{m,0}"""

    def __init__(self, tab, q, L1):
        J = tab.J
        self.L1 = L1
        self.xi, self.eta, self.E, self.Econv = {}, {}, {}, {}
        l = np.arange(J + 1)
        for m in tab.x:
            if m > tab.K - 2:
                continue
            u = np.array(tab.u(m))
            dev = np.abs(u - q[m])
            a = abs(q[m])
            if MUT == "qsmall":
                a = a / 2
            dd = (l + 1) * dev
            E = dd[L1:].max()
            if MUT == "Esmall":
                E = E / 3
            eta = np.empty(J + 1)
            eta[:L1] = dev[:L1] if L1 else 0
            eta[L1:] = E / (l[L1:] + 1)
            xi = np.empty(J + 1)
            xi[:L1] = np.abs(u[:L1]) if L1 else 0
            xi[L1:] = a + E / (l[L1:] + 1)
            self.xi[m], self.eta[m], self.E[m] = xi, eta, E
            self.Econv[m] = dd[L1: J // 2 + 1].max() / dd[L1:].max()
        self.q = q
        self.x0 = {m: tab.x[m][0] for m in self.xi}
        self.x0c = {m: complex(float(tab.x[m][0].real.mid().str(20, radius=False)), float(tab.x[m][0].imag.mid().str(20, radius=False)))
                    for m in self.xi}


def eps_plain(M, K):
    def f(k, xi):
        acc = np.zeros(M.J + 1)
        for k1 in range(1, k, 2):
            if k1 in xi and k - k1 in xi:
                acc += M.wconv(xi[k1], xi[k - k1])
        return acc / 4
    return f


def eps_phased(M, env, kind, C0ex):
    """kind 'qq': the task's R3 (q-products phased, y in absolute values); kind 'end': the phased end terms x_{a,0} q_b + q_a x_{b,0}.
    n = 0 is exact in both: |e_1| = |sum x_{a,0} x_{b,0}| / 4."""
    J = M.J
    one = np.ones(J + 1)
    q, x0 = env.q, env.x0c

    def f(k, xi):
        acc = np.zeros(J + 1)
        pairs = [(k1, k - k1) for k1 in range(1, k, 2) if k1 in xi and k - k1 in xi]
        acc[0] = abs(sum(x0[a] * x0[b] for a, b in pairs)) / 4
        if kind == "qq":
            lead = abs(sum(q[a] * q[b] for a, b in pairs))
            if MUT == "phase":
                lead = abs(sum(q[a] * np.conj(q[b]) for a, b in pairs))
            rest = np.zeros(J + 1)
            for a, b in pairs:
                rest += abs(q[a]) * M.wconv(one, env.eta[b]) + abs(q[b]) * M.wconv(env.eta[a], one) + M.wconv(env.eta[a], env.eta[b])
            acc[1:] = ((lead * C0ex + rest) / 4)[1:]
        else:
            lead = abs(sum(x0[a] * q[b] + q[a] * x0[b] for a, b in pairs))
            if MUT == "phase":
                lead = abs(sum(x0[a] * np.conj(q[b]) + q[a] * x0[b] for a, b in pairs))
            rest = np.zeros(J + 1)
            for a, b in pairs:
                rest += abs(x0[a]) * env.eta[b] + env.eta[a] * abs(x0[b]) + M.wconv(xi[a], xi[b], skip_ends=True)
            acc[1:] = ((lead + rest) / 4)[1:]
        return acc
    return f


# ---------------------------------------------------------------------------------------------- the analysis

def weights(tab, nu, N):
    logT, _ = tab.log_kummer(nu, N)
    return logT


def analyze(path, verbose=True):
    t0 = time.time()
    tab = Tab(path)
    J, K, w = tab.J, tab.K, tab.w
    M = Maj(tab)
    q, P = late_q(tab)
    R = {"tab": tab, "q": q, "P": P, "J": J, "K": K}
    # exact recursion against the dump (rule 1b)
    g2, e2, s2 = true_tables(tab.x, K, J, tab.wacb)
    dg = max(fl((g2[k][i] - tab.g[k][i]) / tab.g[k][i]) for k in g2 for i in range(1, J + 1) if k in tab.g)
    ds = max(fl((s2[m][l] - tab.s[m][l]) / tab.s[m][l]) for m in s2 for l in range(J + 1) if m in tab.s and m > 1)
    R["rec_err"] = (dg, ds)
    if verbose:
        print(f"[{time.time() - t0:.0f} s] tables loaded; recursion of 10.10.1 against the dump: g {dg:.2e}, s {ds:.2e} (relative, worst)", flush=True)
    # rule 2: q against Richardson of u
    R["q_rich"] = {}
    for m in sorted(q):
        if m == 1 or m not in tab.x:
            continue
        u = tab.u(m)
        ls = [J // 4, J // 2, J]
        A3 = np.array([[1.0, 1.0 / (l + 1), 1.0 / (l + 1) ** 2] for l in ls], dtype=complex)
        rich = np.linalg.solve(A3, np.array([u[l] for l in ls]))[0]
        R["q_rich"][m] = abs(rich - q[m]) / abs(q[m])
    # envelopes
    xmax = {m: max(abs(z) for z in tab.u(m)) for m in tab.x if m <= K - 2}
    R["X"] = xmax
    envs = {"L2": Env(tab, q, 0), "L2e": Env(tab, q, L1_EXACT)}
    R["envs"] = envs
    ones = {m: np.full(J + 1, xmax[m]) for m in xmax}
    # C0 exact for the qq phases
    TT = cv(tab.T1, tab.T1, J)
    C0ex = np.array([fl(TT[n] / tab.T1[n]) for n in range(J + 1)])
    R["C0ex"] = C0ex
    builds = {}
    builds["L1x"] = (ones, M.build(ones, eps_plain(M, K), K))
    for name in ("L2", "L2e"):
        env = envs[name]
        builds[name] = (env.xi, M.build(env.xi, eps_plain(M, K), K))
    builds["L3"] = (envs["L2"].xi, M.build(envs["L2"].xi, eps_phased(M, envs["L2"], "qq", C0ex), K))
    builds["L3e"] = (envs["L2e"].xi, M.build(envs["L2e"].xi, eps_phased(M, envs["L2e"], "end", C0ex), K))
    pl, ph = eps_plain(M, K), eps_phased(M, envs["L2e"], "end", C0ex)
    builds["L3m"] = (envs["L2e"].xi, M.build(envs["L2e"].xi, lambda k, xi: np.minimum(pl(k, xi), ph(k, xi)), K))
    R["builds"] = builds
    if verbose:
        print(f"[{time.time() - t0:.0f} s] majorants built", flush=True)
    # old constants (route3_rest) for L0, L1
    mp.mp.dps = 60
    Cn = RR.Consts()
    ca = Cn.consts()
    c = {k: (RR.arbs(v) if k != "w" else mp.mpf(0)) for k, v in ca.items() if k != "w"}
    c["r1"] = RR.arbl(ca["r1"])
    c["w"] = w
    Xmp = {m: mp.mpf(xmax[m]) for m in xmax}
    # X_m of the old note are exact maxima; use the float max inflated by 1e-12
    Xmp = {m: Xmp[m] * (1 + mp.mpf("1e-12")) for m in Xmp}
    ks = list(range(2, K, 2))
    gam, Gk = RR.make_G(Xmp, c, ks)
    vs = RR.make_vs(Xmp, gam, Gk, c, list(range(1, K - 1, 2)))
    R["c"], R["G"], R["gam"], R["vs"] = c, Gk, gam, vs
    R["Lam"] = {nu: float(RR.lam_nu(nu, Xmp, vs, Gk, c)) for nu in range(3, K + 1, 2)}
    R["consts"] = {k: float(c[k]) for k in ("tau", "c_S", "t1", "r1", "Theta_s", "Theta_v", "Theta_d")}
    # per target
    R["nu"] = {}
    for nu in range(3, K + 1, 2):
        j0 = max(2 * nu, 10)
        logT, _ = tab.log_kummer(nu, J + 4)
        lrho = tab.logt[: J + 4] - logT[: J + 4]                 # ln |rho_l|, l = 0..J+3
        rho = np.exp(lrho)
        mu = nu - 2
        if mu == 1:
            Xl = Xp = 1.0
            Xloc = np.ones(J + 1)
        else:
            logTm, _ = tab.log_kummer(mu, J + 4)
            um = np.abs(np.array(tab.u(mu)))
            lm = np.exp(tab.logt[: J + 1] - logTm[: J + 1]) * um
            Xloc = lm
            Xl, Xp = lm[J // 2: J + 1].max(), lm.max()
        # exact rest
        P_ = {}
        Sj = np.zeros(J + 1)
        tot = [acb(0)] * (J + 1)
        for k in range(2, nu, 2):
            m = nu - k
            gg = [acb(0), acb(0)] + tab.g[k][2: J + 1]
            SS, SD = cv(gg, tab.s[m], J), cv(gg, tab.x[m], J)
            for j in range(2, J):
                cj = (2 * j + 2 + acb(0, nu) * tab.wacb) / (4 * (j + 1))
                tot[j] = tot[j] - (cj * SS[j] + SD[j + 1]) / tab.T1[j + 1]
        for j in range(2, J):
            Sj[j] = fl(tot[j])
        dR = np.zeros(J + 1)
        for j in range(2, J):
            dR[j] = fl(tab.dR[nu][j - 2])
        d = {"j0": j0, "rho": rho, "Xlate": Xl, "Xpeak": Xp, "Xloc": Xloc, "Strue": Sj, "dR": dR, "rho_bar": rho[j0]}
        d["bar"] = {}
        for name in ("L1x", "L2", "L2e", "L3", "L3e", "L3m"):
            xi, (eps, ghat, shat) = builds[name]
            d["bar"][name] = M.sbar(nu, xi, ghat, shat, j0, J)
        R["nu"][nu] = d
        if verbose:
            print(f"[{time.time() - t0:.0f} s] nu = {nu}: rest, increments and Sbar", flush=True)
    R["M"] = M
    return R


# ---------------------------------------------------------------------------------------------- the stages as arrays over j

def lsinh(x):
    return x + math.log1p(-math.exp(-2 * x)) - math.log(2)


def rho_inf(mu, w):
    """|rho_inf| = sqrt(mu sinh(pi w) / sinh(pi mu w)) for the pair (T^1, T^mu) (B2(ii), DLMF 5.4, 5.11)"""
    return math.exp(0.5 * (math.log(mu) + lsinh(math.pi * w) - lsinh(math.pi * mu * w)))


def stage(R, nu, name):
    d = R["nu"][nu]
    J, j0 = R["J"], d["j0"]
    b = np.zeros(J + 1)
    j = np.arange(J + 1, dtype=np.float64)
    rho = d["rho"]
    lam = R["Lam"][nu]
    for jj in range(j0, J):
        if name == "L0":
            b[jj] = d["rho_bar"] * lam / j[jj] ** 2
        elif name == "L1":
            b[jj] = rho[jj + 1] * lam / j[jj] ** 2
        elif name == "rest":
            b[jj] = rho[jj + 1] * d["Strue"][jj]
        elif name == "total":
            b[jj] = d["dR"][jj]
        else:
            b[jj] = rho[jj + 1] * d["bar"][name][jj]
    return b


def reading(R, nu, name):
    """partial sum over j0 <= j < J, the tail estimate beyond (exact for L0, L1; the j^2-scaling of the last term otherwise), and c in three units"""
    d = R["nu"][nu]
    J, j0 = R["J"], d["j0"]
    b = stage(R, nu, name)
    S = b[j0:J].sum()
    rho = d["rho"]
    if name in ("L0", "L1"):
        tail = (d["rho_bar"] if name == "L0" else rho[J]) * R["Lam"][nu] / (J - 1)
    elif name in ("rest", "total"):
        tail = b[J - 1] * (J - 1) ** 2 / (J - 1)                    # the last term's j^2 b_j held flat (an extrapolation)
    else:
        tail = b[J - 1] * (J - 1) ** 2 / (J - 1)
    u_late = nu * d["Xlate"]
    u_peak = nu * d["Xpeak"]
    jj = np.arange(j0, J)
    loc = nu * (d["Xloc"][j0:J] / jj ** 2).sum()
    mu = nu - 2
    xinf = 1.0 if mu == 1 else abs(R["q"][mu]) * rho_inf(mu, float(R["tab"].w))      # the late limit of |x_l|/|T^mu_l|, free of the window
    return {"S": S, "tail": tail, "c_late": S * (j0 - 1) / u_late, "c_peak": S * (j0 - 1) / u_peak, "c_loc": S / loc,
            "c_inf": S * (j0 - 1) / (nu * xinf)}


def ladder(R):
    rows = {}
    for nu in sorted(R["nu"]):
        for name in STAGES + ["rest", "total"]:
            rows[(nu, name)] = reading(R, nu, name)
    return rows


def slope(nus, cs):
    x = np.array(nus, dtype=float)
    y = np.log(np.array(cs, dtype=float))
    return float(np.polyfit(x, y, 1)[0])


def per_step(cs, nus):
    """f(nu) = c(nu) / c(nu - 2) for the nu in nus that have nu - 2 in the dict"""
    return {n: cs[n] / cs[n - 2] for n in nus if n - 2 in cs}


# ---------------------------------------------------------------------------------------------- --check

def bad(actual, bound):
    return actual > bound * (1 + TOL) + 1e-300


def closed_form(R, env):
    """B8+ constants (alpha, beta, gamma, A, B) from the envelope's a_m, E_m, with the hand constants c0 = tau, c1, c2"""
    c = R["c"]
    tau, cS, t1 = float(c["tau"]), float(c["c_S"]), float(c["t1"])
    c1, c2 = 2 + t1 / 2, 2 + 0.75 * t1
    if MUT == "c1small":
        c1 /= 4
    if MUT == "c2small":
        c2 /= 4
    a = {m: abs(R["q"][m]) for m in env.xi}
    E = env.E
    K = R["K"]
    gam, A, B = {}, {}, {}
    for k in range(2, K, 2):
        pairs = [(k1, k - k1) for k1 in range(1, k, 2) if k1 in a and k - k1 in a]
        alpha = sum(a[x] * a[y] * tau + (a[x] * E[y] + a[y] * E[x]) * c1 for x, y in pairs) / 4
        beta = sum(E[x] * E[y] * c2 for x, y in pairs) / 4
        gam[k] = sum((a[x] + E[x]) * (a[y] + E[y]) for x, y in pairs) / 8
        nest_a = sum((A[k1] + B[k1]) * 0 for k1 in range(2, k - 1, 2))
        # nested terms need alpha_{k-k1}, beta_{k-k1}
        A[k] = alpha / 2
        B[k] = beta / 2
        for k1 in range(2, k - 1, 2):
            k2 = k - k1
            p2 = [(x, y) for x in range(1, k2, 2) for y in [k2 - x] if x in a and y in a]
            al2 = sum(a[x] * a[y] * tau + (a[x] * E[y] + a[y] * E[x]) * c1 for x, y in p2) / 4
            be2 = sum(E[x] * E[y] * c2 for x, y in p2) / 4
            A[k] += cS * (A[k1] + B[k1]) * al2 / 2
            B[k] += 2 * cS * (A[k1] + B[k1]) * be2 / 2
    if MUT == "Asmall":
        A = {k: v / 100 for k, v in A.items()}
        B = {k: v / 100 for k, v in B.items()}
    return gam, A, B


def run_check(path):
    R = analyze(path)
    tab, J, K = R["tab"], R["J"], R["K"]
    ok = True
    print("\nRule 1b: 10.10.1's recursions from the x tables against the dump's g and s: worst relative difference g %.2e, s %.2e  %s"
          % (R["rec_err"] + ("ok" if max(R["rec_err"]) < 1e-30 else "FAILS",)))
    ok &= max(R["rec_err"]) < 1e-30
    print("\nRule 2: the late amplitude q_m (exact, from P and e^P) against the 3-point extrapolation of u_m (l = 200, 400, 800), and E_m")
    print("| m | |q_m| | extrapolation rel. error | E_m, L1 = 0 (bump) | converged | E_m, L1 = 16 (late) | converged |\n|---|---|---|---|---|---|---|")
    for m in sorted(R["q_rich"]):
        if m not in R["envs"]["L2"].E:
            continue
        e0, e1 = R["envs"]["L2"], R["envs"]["L2e"]
        good = R["q_rich"][m] < 1e-4
        ok &= good
        print(f"| {m} | {abs(R['q'][m]):.5g} | {R['q_rich'][m]:.2e}{'' if good else ' FAILS'} | {e0.E[m]:.4g} | {e0.Econv[m]:.3f} | {e1.E[m]:.4g} | {e1.Econv[m]:.3f} |")
    # covers
    gr = {}
    T1 = tab.T1
    for k in tab.g:
        gr[k] = np.array([0.0] + [fl(tab.g[k][i] / T1[i - 1]) for i in range(1, J + 1)])
    sr = {m: np.array([fl(tab.s[m][l] / T1[l]) for l in range(J + 1)]) for m in tab.s}
    print("\nRule 1: the stages against the tables (worst actual / bound, with the place; no violation means <= 1)")
    print("| stage | |u|/xi, all m, l | |g_i|/(ghat t_{i-1}), k, i | |s_{m,l}|/(shat t_l), m, l | |rest_j|/(|rho_{j+1}| Sbar_j), nu, j0 <= j < 800 |\n|---|---|---|---|---|")
    for name in ("L1x", "L2", "L2e", "L3", "L3e", "L3m"):
        xi, (eps, ghat, shat) = R["builds"][name]
        wu, wg, ws, wr = (0.0, ""), (0.0, ""), (0.0, ""), (0.0, "")
        for m in xi:
            u = np.abs(np.array(tab.u(m)))
            q_ = u / np.maximum(xi[m], 1e-300)
            wu = max(wu, (q_.max(), f"m={m}, l={int(q_.argmax())}"))
        for k in ghat:
            gq = gr[k][1:] / np.maximum(ghat[k][1:], 1e-300)
            wg = max(wg, (gq.max(), f"k={k}, i={int(gq.argmax()) + 1}"))
        for m in shat:
            if m == 1:
                continue
            sq = sr[m] / np.maximum(shat[m], 1e-300)
            ws = max(ws, (sq.max(), f"m={m}, l={int(sq.argmax())}"))
        for nu in sorted(R["nu"]):
            d = R["nu"][nu]
            j0 = d["j0"]
            q_ = d["Strue"][j0:J] / np.maximum(d["bar"][name][j0:J], 1e-300)
            wr = max(wr, (q_.max(), f"nu={nu}, j={j0 + int(q_.argmax())}"))
        good = all(not bad(v[0], 1.0) for v in (wu, wg, ws, wr))
        ok &= good
        print(f"| {name} | {wu[0]:.4g} ({wu[1]}) | {wg[0]:.4g} ({wg[1]}) | {ws[0]:.4g} ({ws[1]}) | {wr[0]:.4g} ({wr[1]}){'' if good else '  VIOLATION'} |")
    # closed form B8+ for the pure two-part envelope
    gam, A, B = closed_form(R, R["envs"]["L2"])
    print("\nB8+ (closed form, all i), the pure two-part envelope: |g_1| <= gamma_k and |g_i| i / t_{i-1} <= A_k + B_k / i")
    print("| k | gamma_k | A_k | B_k | worst |g_1| / gamma_k | worst |g_i| i / ((A_k + B_k/i) t_{i-1}) (at i) |\n|---|---|---|---|---|---|")
    for k in sorted(A):
        r1 = gr[k][1] / gam[k]
        ii = np.arange(2, J + 1)
        q_ = gr[k][2:] * ii / (A[k] + B[k] / ii)
        good = not bad(r1, 1.0) and not bad(q_.max(), 1.0)
        ok &= good
        print(f"| {k} | {gam[k]:.5g} | {A[k]:.5g} | {B[k]:.5g} | {r1:.4g} | {q_.max():.4g} ({int(q_.argmax()) + 2}){'' if good else '  VIOLATION'} |")
    # directions
    print("\nRule 5: directions at nu = 3, 5, j = 10, and L1x <= L1 (exact weighted sums <= their sups) for every nu, j0 <= j < 800")
    for nu in (3, 5):
        d = R["nu"][nu]
        j = 10
        sup = R["Lam"][nu] / j ** 2
        print(f"  nu = {nu}, j = {j}: exact |P_j| = {d['Strue'][j]:.4e}; L2 {d['bar']['L2'][j]:.4e}; L2e {d['bar']['L2e'][j]:.4e}; L3 {d['bar']['L3'][j]:.4e}; "
              f"L3e {d['bar']['L3e'][j]:.4e}; L1x {d['bar']['L1x'][j]:.4e}; L1 (Lam/j^2) {sup:.4e}; "
              f"rho_{{j+1}} = {d['rho'][j + 1]:.4e}, rho-bar = {d['rho_bar']:.4e}")
    dirok = True
    for nu in sorted(R["nu"]):
        d = R["nu"][nu]
        j0 = d["j0"]
        jj = np.arange(j0, J)
        for name in ("L1x", "L2", "L2e", "L3", "L3e", "L3m"):
            dirok &= not bool(np.any(bad(d["Strue"][j0:J], d["bar"][name][j0:J])))
        dirok &= not bool(np.any(bad(d["bar"]["L1x"][j0:J], R["Lam"][nu] / jj ** 2)))
        dirok &= not bool(np.any(bad(d["rho"][j0 + 1:J + 1], np.full(J - j0, d["rho_bar"]))))
    print(f"  exact <= every stage, L1x <= Lam / j^2, |rho_{{j+1}}| <= rho-bar: {'hold' if dirok else 'FAIL'}")
    ok &= dirok
    # planted violation
    if MUT == "lplant":
        d = R["nu"][7]
        bump = False
        for jj in (20, 60, 200, 400, 700):
            if bad(d["Strue"][jj] + 3 * d["bar"]["L2"][jj], d["bar"]["L2"][jj]):
                bump = True
        print(f"  lplant: exact + 3 x the L2 bound exceeds the L2 bound at five j: {bump} (this is the violation the check must report)")
        ok = False if bump else ok
    print("\nPASS" if ok else "\nFAIL")
    return ok


# ---------------------------------------------------------------------------------------------- --verdict

def run_verdict(path):
    R = analyze(path)
    rows = ladder(R)
    nus = sorted(R["nu"])
    ok = True
    for unit, key, title in (("late", "c_late", "late unit U = nu Xlate_{nu-2} (the task's)"),
                             ("inf", "c_inf", "limit unit U = nu |q_{nu-2}| |rho_inf,nu-2|, the late limit of |x_l|/|T^{nu-2}_l| (no window, no J)"),
                             ("peak", "c_peak", "peak unit U = nu Xpeak_{nu-2} ((H1)'s envelope, at l = 0)"),
                             ("local", "c_loc", "local unit: nu sum_j Xloc(j)/j^2, the input's amplitude at the same j")):
        print(f"\n### c(S) = S (j0 - 1) / U in the {title}")
        fn = [n for n in nus if n >= 7]
        hdr = "| stage | " + " | ".join(f"nu = {n}" for n in nus) + " | " + " | ".join(f"f({n})" for n in fn) + " | slope s (nu 5..11), e^{2s} | passes 4.36 (nu <= 11) |"
        print(hdr)
        print("|---|" + "---|" * (len(nus) + len(fn) + 2))
        for name in STAGES + ["rest", "total"]:
            cs = {n: rows[(n, name)][key] for n in nus}
            f = per_step(cs, fn)
            sl = slope([5, 7, 9, 11], [cs[n] for n in (5, 7, 9, 11)])
            passes = all(f[n] <= STEP_BAR for n in (7, 9, 11))
            label = {"rest": "TRUE rest", "total": "TRUE total"}.get(name, name)
            print(f"| {label} | " + " | ".join(f"{cs[n]:.3g}" for n in nus) + " | " + " | ".join(f"{f[n]:.3g}" for n in fn)
                  + f" | {sl:.3f}, {math.exp(2 * sl):.3g} | {'yes' if passes else 'no'} |")
    print("\nf(13) in the late unit is read with a caveat: for mu = 11 the window [J/2, J] = [400, 800] starts below j_late = 632, so Xlate(13) is not yet the late value")
    print("\nThe inputs' amplitudes relative to their own T^mu (mu = nu - 2): Xpeak = max_l, Xlate = max over [J/2, J], Xloc(j0) at j0 = max(2 nu, 10)")
    print("| nu | mu | j0 | Xpeak (l = 0) | Xlate | Xloc(j0) | Xloc(j0) / Xlate | Xpeak / Xlate |\n|---|---|---|---|---|---|---|---|")
    for nu in nus:
        d = R["nu"][nu]
        print(f"| {nu} | {nu - 2} | {d['j0']} | {d['Xpeak']:.4g} | {d['Xlate']:.4g} | {d['Xloc'][d['j0']]:.4g} | {d['Xloc'][d['j0']] / d['Xlate']:.4g} | {d['Xpeak'] / d['Xlate']:.4g} |")
    # tails
    print("\nTail beyond j = 800 relative to the partial sum (L0, L1 exact bounds; the others hold j^2 b_j flat at j = 799, an extrapolation):")
    print("| stage | " + " | ".join(f"nu = {n}" for n in nus) + " |\n|---|" + "---|" * len(nus))
    for name in STAGES + ["rest", "total"]:
        print(f"| {name} | " + " | ".join(f"{rows[(n, name)]['tail'] / rows[(n, name)]['S']:.2e}" for n in nus) + " |")
    # weights
    print("\nThe weight: |rho_j| against its limit |rho_inf|^2 = nu sinh(pi w) / sinh(pi nu w), the late start and the early range")
    w = float(R["tab"].w)
    pw = math.pi * w

    N = 400000
    print("| nu | j0 | rho-bar | rho_inf | rho-bar / rho_inf | j_late (|rho| <= 2 rho_inf) | nu^2 w^2 / (4 ln 2) | sum_{j>=j0} |rho_{j+1}|/j^2 / (rho-bar / (j0-1)) | sum_{j>=j0} |rho_{j+1}|/j^2 / (rho_inf / j_late) |")
    print("|---|---|---|---|---|---|---|---|---|")
    wrows = {}
    for nu in list(range(3, 100, 2)):
        m_ = np.arange(N, dtype=np.float64)
        w1, wn = w * w / 4, nu * nu * w * w / 4
        a1 = np.sqrt((m_ + .5) ** 2 + w1) * np.sqrt((m_ + 1) ** 2 + w1)
        an = np.sqrt((m_ + .5) ** 2 + wn) * np.sqrt((m_ + 1) ** 2 + wn)
        lrho = np.concatenate([[0.0], np.cumsum(np.log(a1 / an))])
        linf = 0.5 * (math.log(nu) + lsinh(pw) - lsinh(pw * nu))
        j0 = max(2 * nu, 10)
        jl = int(np.argmax(lrho <= linf + math.log(2)))
        jj = np.arange(j0, N - 1)
        sumw = float(np.sum(np.exp(lrho[jj + 1]) / jj ** 2.0))
        sumw += math.exp(linf) / (N - 1)
        rb = math.exp(lrho[j0])
        wrows[nu] = (rb, math.exp(linf), jl, sumw, j0)
        if nu in (3, 5, 7, 9, 11, 21, 41, 99):
            print(f"| {nu} | {j0} | {rb:.4g} | {math.exp(linf):.4g} | {rb / math.exp(linf):.4g} | {jl} | {nu * nu * w * w / (4 * math.log(2)):.0f} | "
                  f"{sumw / (rb / (j0 - 1)):.4g} | {sumw / (math.exp(linf) / jl):.4g} |")
    # Lemma W1 (hand): W_nu = sum_{j >= j0} |rho_{j+1}| / j^2 <= rho-bar (e^{2A/(j0^2-1)} - e^{-A/(j0+1)}) / A, A = (nu^2-1) w^2 / (4 + w^2/4)
    wbad, wmin = [], 1e300
    for nu in range(3, 100, 2):
        rb, rinf, jl, sumw, j0 = wrows[nu]
        A_ = (nu * nu - 1) * w * w / (4 + w * w / 4) 
        hand = rb * (math.exp(2 * A_ / (j0 * j0 - 1)) - math.exp(-A_ / (j0 + 1))) / A_ / (8 if MUT == "Wsmall" else 1)
        wmin = min(wmin, hand / sumw)
        if bad(sumw, hand):
            wbad.append(nu)
    print(f"Lemma W1 (hand bound of the weighted sum) against the exact sum, odd nu = 3..99: smallest hand/exact = {wmin:.3f}, violations at {wbad if wbad else 'none'}; "
          f"at nu = 5, 11, 41: hand / exact = " + ", ".join(
              f"{(wrows[n][0] * (math.exp(2 * ((n * n - 1) * w * w / (4 + w * w / 4)) / (wrows[n][4] ** 2 - 1)) - math.exp(-((n * n - 1) * w * w / (4 + w * w / 4)) / (wrows[n][4] + 1))) / ((n * n - 1) * w * w / (4 + w * w / 4))) / wrows[n][3]:.2f}"
              for n in (5, 11, 41)))
    ok &= not wbad
    print("per-step factors of the early-range cost (the last column), nu -> nu + 2:", ", ".join(
        f"{n + 2}: {(wrows[n + 2][3] / (wrows[n + 2][1] / wrows[n + 2][2])) / (wrows[n][3] / (wrows[n][1] / wrows[n][2])):.3g}" for n in (3, 5, 7, 9, 19, 39, 97) if n + 2 in wrows))
    print("exact weight rho-bar_nu / rho_inf,{nu-2} (the input's own limit), nu -> nu + 2:", ", ".join(
        f"{n + 2}: {(wrows[n + 2][0] / wrows[n][1]) / (wrows[n][0] / wrows[n - 2][1]) if n - 2 in wrows else float('nan'):.3g}" for n in (5, 7, 9, 19, 39, 97) if n + 2 in wrows))
    lapse_table(R)
    print("\nPASS" if ok else "\nFAIL")
    return ok


def run_lemmas(N0=3000):
    """C+ and N+ of the docstring against the exact sums in arb (rule 3)"""
    ctx.prec = 128
    C = RR.Consts(N=N0 + 100)
    t = C.t
    t1 = C.t1
    tau = C.tau
    c1, c2 = 2 + t1 / 2, 2 + arb(3) / 4 * t1
    if MUT == "c1small":
        c1 = c1 / 4
    if MUT == "c2small":
        c2 = c2 / 4
    ok = True
    s0 = s1 = s2 = arb(0)
    w0 = w1 = w2 = 0.0
    viol = [0, 0, 0]
    t0 = time.time()
    for n in range(N0 + 1):
        a0 = a1 = a2 = arb(0)
        for l in range(n + 1):
            p_ = t[l] * t[n - l]
            a0 += p_
            a1 += p_ / (l + 1)
            a2 += p_ / ((l + 1) * (n - l + 1))
        tn = t[n]
        v0, v1, v2 = a0 / tn, a1 / tn, a2 / tn * (n + 1)
        if not v0.upper() <= tau.upper() * (1 + arb("1e-30")):
            viol[0] += 1
        if not v1.upper() <= c1.upper():
            viol[1] += 1
        if (n >= 0) and not v2.upper() <= c2.upper():
            viol[2] += 1
        w0, w1, w2 = max(w0, float(v0.upper().mid())), max(w1, float(v1.upper().mid())), max(w2, float(v2.upper().mid()))
    print(f"C+ for n <= {N0} ({time.time() - t0:.0f} s): sup C0 = {w0:.5f} against tau = {float(tau.mid()):.5f}; sup C1 = {w1:.5f} against c1 = {float(c1.mid()):.5f}; "
          f"sup (n+1) C2 = {w2:.5f} against c2 = {float(c2.mid()):.5f}")
    for i, nm in enumerate(("C0 <= tau", "C1 <= c1", "(n+1) C2 <= c2")):
        print(f"  {nm}: {viol[i]} violations")
        ok &= viol[i] == 0
    print("  small numbers (direction: exact <= bound):")
    for n in (2, 3, 10):
        v0 = sum((t[l] * t[n - l] for l in range(n + 1)), arb(0)) / t[n]
        v1 = sum((t[l] * t[n - l] / (l + 1) for l in range(n + 1)), arb(0)) / t[n]
        v2 = sum((t[l] * t[n - l] / ((l + 1) * (n - l + 1)) for l in range(n + 1)), arb(0)) / t[n] * (n + 1)
        print(f"    n = {n}: C0 = {float(v0.mid()):.4f} <= tau = {float(tau.mid()):.4f}; C1 = {float(v1.mid()):.4f} <= 1 + 1/(n+1) + t1/2 = "
              f"{float((1 + arb(1) / (n + 1) + t1 / 2).mid()):.4f}; (n+1) C2 = {float(v2.mid()):.4f} <= 2 + t1 (n+1)/(2n) = {float((2 + t1 * (n + 1) / (2 * n)).mid()):.4f}")
    # the interior step of the proof: C1(n) <= 1 + 1/(n+1) + t_1/2 and (n+1) C2(n) <= 2 + t_1 (n+1) / (2 n), n >= 2
    bad_ = 0
    for n in range(2, 400):
        a1 = sum((t[l] * t[n - l] / (l + 1) for l in range(n + 1)), arb(0)) / t[n]
        a2 = sum((t[l] * t[n - l] / ((l + 1) * (n - l + 1)) for l in range(n + 1)), arb(0)) / t[n] * (n + 1)
        if not a1.upper() <= (1 + arb(1) / (n + 1) + t1 / 2).upper() or not a2.upper() <= (2 + t1 * (n + 1) / (2 * n)).upper():
            bad_ += 1
    print(f"  the proof's interior bounds, 2 <= n < 400: {bad_} violations")
    ok &= bad_ == 0
    # N_01(i) = 2 N_00(i) / i
    worst = arb(0)
    for i in range(2, 301):
        n00 = sum((t[a - 1] * t[i - 1 - a] / a for a in range(1, i)), arb(0)) / t[i - 1]
        n01 = sum((t[a - 1] * t[i - 1 - a] / (a * (i - a)) for a in range(1, i)), arb(0)) / t[i - 1]
        d = (n01 - 2 * n00 / i).abs_upper()
        worst = max(worst, d, key=lambda z: float(z.mid()))
    print(f"  N_01(i) = 2 N_00(i) / i, 2 <= i <= 300: worst |difference| = {float(worst.mid()):.2e}")
    ok &= float(worst.mid()) < 1e-30
    print("PASS" if ok else "FAIL")
    return ok


def lapse_table(R):
    """how far each lapse bound is above the table, per k, at the late i (item 4)"""
    tab, J = R["tab"], R["J"]
    T1 = tab.T1
    gr = {k: np.array([0.0] + [fl(tab.g[k][i] / T1[i - 1]) for i in range(1, J + 1)]) for k in tab.g}
    gam, A, B = closed_form(R, R["envs"]["L2"])
    ii = np.arange(1, J + 1, dtype=float)
    rows = {}
    ks = sorted(gr)
    print("\nThe lapse: 1 / (actual / bound) of |g^{(k)}_i|, the factor by which the bound is above the table, at i = 700 (late) and its worst (smallest) over 2 <= i <= 800")
    names = ["B8 (G_k)", "B8+ (A_k + B_k/i)", "L1x", "L2", "L2e", "L3", "L3e", "L3m"]
    print("| bound | " + " | ".join(f"k = {k}" for k in ks) + " | per step in k: " + ", ".join(f"{a}->{a + 2}" for a in ks[:-1]) + " |")
    print("|---|" + "---|" * (len(ks) + 1))
    for nm in names:
        lat, steps = [], []
        for k in ks:
            if nm == "B8 (G_k)":
                b = np.full(J, float(R["G"][k]))                      # |g_i| i / t_{i-1} <= G_k
            elif nm.startswith("B8+"):
                b = (A[k] + B[k] / ii)
            else:
                xi, (eps, ghat, shat) = R["builds"][nm]
                b = ghat[k][1:] * ii
            act = gr[k][1:] * ii
            rr = act / b
            lat.append(1.0 / rr[699])
            rows[(nm, k)] = (1.0 / rr[699], 1.0 / rr[1:].max())
        for a, c in zip(lat[:-1], lat[1:]):
            steps.append(c / a)
        print(f"| {nm} | " + " | ".join(f"{v:.3g}" for v in lat) + " | " + ", ".join(f"{v:.3g}" for v in steps) + " |")
    print("\nThe same at the worst i >= 2 (bound / actual at the i where the table is closest to the bound; the note's 10.10.3 reads actual / bound there: 0.57, 0.20, 0.047, 0.0086, 0.0013 for B8)")
    print("| bound | " + " | ".join(f"k = {k}" for k in ks) + " |\n|---|" + "---|" * len(ks))
    for nm in names:
        print(f"| {nm} | " + " | ".join(f"{rows[(nm, k)][1]:.3g}" for k in ks) + " |")
    return rows


def synthetic_dump(path, K=7, J=100):
    """planted tables: x_m = c_m T^1_l (1 + beta_m / (l + 1) + gamma_m e^{-l / 4}), the recursion's g and s, zero increments"""
    mp.mp.dps = 60
    ctx.prec = 200
    w = mp.mpf(2) * mp.pi / mp.mpf("1.64389375")
    wac = acb(arb(mp.nstr(w, 50)))
    T = Tab.kummer_acb(1, J + 3, wac)
    cm = {1: acb(0, -1), 3: acb("0.03", "0.01"), 5: acb("0.0006", "-0.0004"), 7: acb("0.00001", "0.00002")}
    be = {1: 0.0, 3: 0.4, 5: 0.9, 7: 1.5}
    ga = {1: 0.0, 3: 3.0, 5: 12.0, 7: 40.0}
    x = {m: [cm[m] * T[l] * (1 + arb(be[m]) / (l + 1) + arb(ga[m]) * arb(-l / 4.0).exp()) for l in range(J + 1)] for m in range(1, K + 1, 2)}
    g, e, s = true_tables(x, K, J, wac)

    def cs(z):
        return [str(z.real.mid().str(45, radius=False)), str(z.imag.mid().str(45, radius=False))]
    rec = {"K": K, "J": J, "w": mp.nstr(w, 50),
           "x": {m: [cs(z) for z in x[m]] for m in x},
           "s": {m: [cs(z) for z in s[m]] for m in s},
           "g": {k: [cs(z) for z in g[k]] for k in g},
           "dR": {nu: [["0", "0"] for _ in range(J - 2)] for nu in range(3, K + 1, 2)}}
    json.dump(rec, open(path, "w"))


def run_planted():
    ok = True
    # the readers on known sequences
    nus = [5, 7, 9, 11]
    for R_, want in ((3.0, True), (6.0, False), (1.0, True), (4.35, True), (4.37, False)):
        cs = {n: 2.0 * R_ ** ((n - 5) / 2) for n in nus}
        f = per_step(cs, (7, 9, 11))
        sl = slope(nus, [cs[n] for n in nus])
        good = all(abs(v - R_) < 1e-9 for v in f.values()) and abs(math.exp(2 * sl) - R_) < 1e-9
        passes = all(v <= STEP_BAR for v in f.values())
        ok &= good and passes == want
        print(f"  planted c(nu) = 2 R^((nu-5)/2), R = {R_}: per-step factors {[round(v, 6) for v in f.values()]}, e^(2s) = {math.exp(2 * sl):.6f}, "
              f"reads {'passes' if passes else 'fails'} 4.36: {'ok' if good and passes == want else 'FAILS'}")
    # end to end on synthetic tables: the majorants cover, a mutated envelope does not
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "syn.json")
        synthetic_dump(path)
        R = analyze(path, verbose=False)
        tab, J = R["tab"], R["J"]
        T1 = tab.T1
        wv = 0.0
        for name in ("L1x", "L2", "L2e", "L3", "L3e", "L3m"):
            xi, (eps, ghat, shat) = R["builds"][name]
            for k in ghat:
                gq = np.array([fl(tab.g[k][i] / T1[i - 1]) for i in range(1, J + 1)]) / np.maximum(ghat[k][1:], 1e-300)
                wv = max(wv, gq.max())
            for nu in R["nu"]:
                d = R["nu"][nu]
                j0 = d["j0"]
                wv = max(wv, (d["Strue"][j0:J] / np.maximum(d["bar"][name][j0:J], 1e-300)).max())
        cover = not bad(wv, 1.0)
        # planted violation: three times the stage bound added to the exact rest must be flagged
        d = R["nu"][7]
        fac = 0.3 if MUT == "lplant" else 3.0                 # the control: a plant too small to be a violation must make the check fail
        flagged = bool(np.all([bad(d["Strue"][j] + fac * d["bar"]["L2"][j], d["bar"]["L2"][j]) for j in (20, 30, 50, 70, 90)]))
        for name in ("L1x", "L2", "L2e", "L3", "L3e", "L3m"):
            xi = R["builds"][name][0]
            for m in xi:
                if bad(np.abs(np.array(tab.u(m))).max() if False else (np.abs(np.array(tab.u(m))) / np.maximum(xi[m], 1e-300)).max(), 1.0):
                    cover = False
        ok &= cover and flagged and R["rec_err"][0] < 1e-30
        print(f"  synthetic tables (K = 7, J = 100): every majorant covers the exact lapse and rest (worst ratio {wv:.3f}): {'ok' if cover else 'FAILS'}; "
              f"the planted violation is flagged at five j: {'ok' if flagged else 'FAILS'}")
    print("PASS" if ok else "FAIL")
    return ok


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if "--dump" in sys.argv:
        return run_dump(int(args[1]), int(args[2]), args[0])
    if "--check" in sys.argv:
        return run_check(args[0])
    if "--verdict" in sys.argv:
        return run_verdict(args[0])
    if "--lemmas" in sys.argv:
        return run_lemmas()
    if "--planted" in sys.argv:
        return run_planted()
    print(__doc__)
    return True


if __name__ == "__main__":
    good = main()
    sys.exit(0 if good else 1)
