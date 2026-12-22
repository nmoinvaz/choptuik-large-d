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
  TRUE sum_j |rest_j| and sum_j |DR_j / K_nu| from the tables
Units (c(S) = S (j0 - 1) / U, U per unit, so c is the constant of S <= c U / (j0 - 1), the sum of C U / j^2 over j >= j0):
  late    U = nu Xlate_{nu-2}                      the task's unit (10.10.5)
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
 2. The late amplitude is exact. a_m = |q_m|, q_1 = -i, Q = q_1 eps e^P, P_k = 2 g^{(k)}_1 / (i k w) (g_1 = F^2/2, P_k = F^2_k / (i k w)). Test: the Richardson
    extrapolation u_m(l) = q + c / (l + 1) from l = 400 and 800, (801 u(800) - 401 u(400)) / 400, equals q_m to 1e-4 relative. (This rule first asked
    u_m(J) = q_m to 1e-3 relative. The first look at the tables, before any stage was computed, showed that u_m(J) differs from q_m by 0.27, 1.0, 2.0, 3.2, 4.5
    percent at m = 3..11, which is the 1/l term (l+1)|u - q| -> E_inf = 0.069, 4.9e-3, 1.7e-4, 4.2e-6, so the rule tested the wrong estimator. Changed here.)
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
    phased sum taken with the wrong sign pairing, q_{k1} conj(q_{k2}): rule 1 at the k where |sum| changes), --mutate=c1small (c1 / 4 in B8+, --lemmas),
    --mutate=c2small, --mutate=P2 (P_2 doubled in the exact q: rule 2), --mutate=lplant (3 x the stage-L2 bound added to the exact rest at five j: rule 1).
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
