import Mathlib
import DSS.EchoFreeUnif

/-!
# Theorem 1, step 3: the pole of C(N) at a whole k (proof/FORMAL.md rows 86 and 87; #1329)

Near a whole k ≥ 2 the slow series' coefficient a_k = R_k(N)/(2 (N − k)) is large, and its radius `slowRho` shrinks, so the deviation of
`DSS/EchoFreeUnif.lean` is not uniform in N. Here the center's plane curve ψ_c is compared with the reference curve
Φ = P + a_k (w^k − w^N), P = Σ_(i<k) a_i w^i, which is regular at N = k, instead of with the slow curve.

* `one_sub_rpow_bound`: |1 − w^τ| ≤ 4 |τ| w^(−1/2) for 0 < w ≤ 1, |τ| ≤ 1/4.
* `theta`, `theta_deriv`, `theta_resonance`, `theta_bound`, `theta'_bound`: θ = a_k (w^k − w^N) has R_k w^k + 2 w θ′ − 2 N θ = 0,
  |θ| ≤ 2 |R| w^k w^(−1/2) and |θ′| ≤ (|R|/2)(1 + 4|N|) w^(k−1) w^(−1/2).
* `Ppoly`, `Epoly`, `coe_Epoly`, `Eser_trunc_low`, `Eser_trunc_k`, `Eser_trunc_high`, `Epoly_resid`: the residual of the plane system at the
  polynomial P = Σ_(i<k) a_i w^i is R_k w^k + O(w^(k+1)), uniformly in N (the coefficients below k vanish by the recursion of `echoA`, the one at
  k is `Rj n N a k`, and from 3 k on they vanish).
* `EPhi_abstract`: the residual of Φ = P + θ is at most M₅ w^(k+1) w^(−1/2).
* `forced_bound`, `rderiv_forced`: q = (ψ_c − Φ)/w^N has q′ = h q + f with |h| ≤ L w^(ε−1), |f| ≤ M w^(−3/4), so q stays bounded.
* `tail_bound`: ψ₀ − P − a_k w^k = O(w^(k+1)) for fixed N, so C(N) + a_k(N) = lim q (`pole_one`).
* `pole_bound_at`: |C(N) + a_K(N)| ≤ M near a whole K ≥ 2 (uniform constants from `DSS/EchoFreeCont.lean`, `EchoFreeFlow.lean`).
* `pole_limit`: C(N) (N − K) → −R_K/2 as N → K, N ≠ K, from both sides.
* `normalFormData_Cc`: row 57's hypothesis `NormalFormData n (Cc n) k₀` as a theorem (1 < n < 4, k₀ ≥ 2), and `echoFree_zeros_center`:
  the zeros of the center's constant, one in every (k, k + 1), k ≥ k₀.

No hypothesis.
-/

namespace DSS.EchoFreeUnif

open Set PowerSeries DSS.CentreSeries DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeNode DSS.EchoFreeDecay DSS.EchoFreeCone DSS.EchoFreeSigns DSS.EchoFreeAlgebra DSS.EchoFreeCapstone
open scoped PowerSeries Topology
open Filter

noncomputable section

/-! ### The pole: the reference curve Φ = P + a_k (w^k − w^N) -/

/-- **(1 − w^τ)/τ is at most 4 w^(−1/2)** for 0 < w ≤ 1 and 0 < |τ| ≤ 1/4. -/
theorem one_sub_rpow_bound {w τ : ℝ} (hw : 0 < w) (hw1 : w ≤ 1) (hτ0 : τ ≠ 0) (hτ : |τ| ≤ 1 / 4) :
    |1 - w ^ τ| ≤ 4 * |τ| * w ^ (-(1 / 2 : ℝ)) := by
  set L : ℝ := -Real.log w with hL
  have hL0 : 0 ≤ L := by rw [hL]; linarith [Real.log_nonpos hw.le hw1]
  have hwτ : w ^ τ = Real.exp (-(τ * L)) := by
    rw [Real.rpow_def_of_pos hw, hL]; congr 1; ring
  have hLb : L ≤ 4 * w ^ (-(1 / 4 : ℝ)) := by
    have h1 := Real.log_le_sub_one_of_pos (Real.rpow_pos_of_pos hw (-(1 / 4 : ℝ)))
    rw [Real.log_rpow hw] at h1
    rw [hL]; linarith
  have hw4 : w ^ (-|τ|) ≤ w ^ (-(1 / 4 : ℝ)) :=
    Real.rpow_le_rpow_of_exponent_ge hw hw1 (by linarith)
  have hsq : w ^ (-(1 / 4 : ℝ)) * w ^ (-(1 / 4 : ℝ)) = w ^ (-(1 / 2 : ℝ)) := by
    rw [← Real.rpow_add hw]; norm_num
  have hwt : 0 < w ^ (-(1 / 4 : ℝ)) := Real.rpow_pos_of_pos hw _
  rcases lt_or_gt_of_ne hτ0 with hneg | hpos
  · -- τ < 0: w^τ = exp(|τ| L) ≥ 1
    have hy : 0 ≤ -τ * L := by nlinarith
    have hexp : w ^ τ = Real.exp (-τ * L) := by rw [hwτ]; congr 1; ring
    have hge : 1 ≤ w ^ τ := by rw [hexp]; exact Real.one_le_exp hy
    have h2 : Real.exp (-τ * L) - 1 ≤ (-τ * L) * Real.exp (-τ * L) := by
      have := Real.add_one_le_exp (-(-τ * L))
      have h3 : 0 < Real.exp (-τ * L) := Real.exp_pos _
      have h4 : Real.exp (-(-τ * L)) * Real.exp (-τ * L) = 1 := by rw [← Real.exp_add]; simp
      nlinarith
    have h5 : Real.exp (-τ * L) = w ^ (-|τ|) := by
      rw [← hexp, abs_of_neg hneg, neg_neg]
    rw [abs_of_nonpos (by linarith), abs_of_neg hneg]
    have : w ^ τ - 1 ≤ (-τ * L) * w ^ τ := by rw [hexp]; exact h2
    have hwτ' : w ^ τ = w ^ (-|τ|) := by rw [← h5, hexp]
    calc -(1 - w ^ τ) = w ^ τ - 1 := by ring
      _ ≤ (-τ * L) * w ^ τ := this
      _ = (-τ) * (L * w ^ (-|τ|)) := by rw [hwτ']; ring
      _ ≤ (-τ) * (4 * w ^ (-(1 / 4 : ℝ)) * w ^ (-(1 / 4 : ℝ))) := by
          apply mul_le_mul_of_nonneg_left _ (by linarith)
          exact mul_le_mul hLb hw4 (Real.rpow_pos_of_pos hw _).le (by positivity)
      _ = 4 * (-τ) * w ^ (-(1 / 2 : ℝ)) := by rw [← hsq]; ring
  · -- τ > 0: 0 ≤ 1 − w^τ ≤ τ L
    have hy : 0 ≤ τ * L := by positivity
    have h1 : 1 - τ * L ≤ Real.exp (-(τ * L)) := by linarith [Real.add_one_le_exp (-(τ * L))]
    have h2 : Real.exp (-(τ * L)) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
    rw [hwτ, abs_of_pos hpos, abs_of_nonneg (by linarith)]
    have hw3 : 1 ≤ w ^ (-(1 / 4 : ℝ)) := Real.one_le_rpow_of_pos_of_le_one_of_nonpos hw hw1 (by norm_num)
    calc 1 - Real.exp (-(τ * L)) ≤ τ * L := by linarith
      _ ≤ τ * (4 * w ^ (-(1 / 4 : ℝ)) * w ^ (-(1 / 4 : ℝ))) := by
          apply mul_le_mul_of_nonneg_left _ hpos.le
          nlinarith
      _ = 4 * τ * w ^ (-(1 / 2 : ℝ)) := by rw [← hsq]; ring


/-- θ(w) = R/(2 (N − k)) (w^k − w^N): the resonant part a_k (w^k − w^N) of the reference curve (R = R_k(N)). -/
def theta (R N : ℝ) (k : ℕ) (w : ℝ) : ℝ := R / (2 * (N - k)) * (w ^ k - w ^ N)

/-- Its derivative. -/
def theta' (R N : ℝ) (k : ℕ) (w : ℝ) : ℝ := R / (2 * (N - k)) * ((k : ℝ) * w ^ (k - 1) - N * w ^ (N - 1))

theorem theta_deriv (R N : ℝ) (k : ℕ) {w : ℝ} (hw : 0 < w) : HasDerivAt (theta R N k) (theta' R N k w) w := by
  have h1 := hasDerivAt_pow k w
  have h2 := Real.hasDerivAt_rpow_const (p := N) (x := w) (Or.inl hw.ne')
  exact (h1.sub h2).const_mul (R / (2 * (N - k)))

/-- R w^k + 2 w θ′ − 2 N θ = 0: the resonant term cancels the first residual of the polynomial part. -/
theorem theta_resonance {R N : ℝ} {k : ℕ} (hk : 1 ≤ k) (hNk : N ≠ k) {w : ℝ} (hw : 0 < w) :
    R * w ^ k + 2 * w * theta' R N k w - 2 * N * theta R N k w = 0 := by
  have hτ : N - k ≠ 0 := sub_ne_zero.2 hNk
  have e1 : w * w ^ (k - 1) = w ^ k := by
    rw [← pow_succ']; congr 1; omega
  have e2 : w * w ^ (N - 1) = w ^ N := by
    rw [Real.rpow_sub_one hw.ne']; field_simp
  unfold theta theta'
  have : 2 * w * (R / (2 * (N - k)) * ((k : ℝ) * w ^ (k - 1) - N * w ^ (N - 1))) =
      R / (2 * (N - k)) * (2 * k * (w * w ^ (k - 1)) - 2 * N * (w * w ^ (N - 1))) := by ring
  rw [this, e1, e2]
  field_simp
  ring

theorem theta_bound {R N : ℝ} {k : ℕ} (hNk : N ≠ k) (hτ : |N - k| ≤ 1 / 4) {w : ℝ} (hw : 0 < w) (hw1 : w ≤ 1) :
    |theta R N k w| ≤ 2 * |R| * w ^ k * w ^ (-(1 / 2 : ℝ)) := by
  have hτ0 : N - k ≠ 0 := sub_ne_zero.2 hNk
  have e : w ^ N = w ^ k * w ^ (N - k) := by
    rw [← Real.rpow_natCast, ← Real.rpow_add hw]; congr 1; ring
  have h := one_sub_rpow_bound hw hw1 hτ0 hτ
  unfold theta
  rw [e, show w ^ k - w ^ k * w ^ (N - k) = w ^ k * (1 - w ^ (N - k)) by ring, abs_mul, abs_mul, abs_div,
    abs_of_pos (pow_pos hw k)]
  have hτa : 0 < |N - k| := abs_pos.2 hτ0
  have : |2 * (N - k)| = 2 * |N - k| := by rw [abs_mul, abs_two]
  rw [this]
  calc |R| / (2 * |N - k|) * (w ^ k * |1 - w ^ (N - k)|) ≤ |R| / (2 * |N - k|) * (w ^ k * (4 * |N - k| * w ^ (-(1 / 2 : ℝ)))) := by
        gcongr
    _ = 2 * |R| * w ^ k * w ^ (-(1 / 2 : ℝ)) := by field_simp; ring

theorem theta'_bound {R N : ℝ} {k : ℕ} (hk : 1 ≤ k) (hNk : N ≠ k) (hτ : |N - k| ≤ 1 / 4) {w : ℝ} (hw : 0 < w) (hw1 : w ≤ 1) :
    |theta' R N k w| ≤ |R| / 2 * (1 + 4 * |N|) * w ^ (k - 1) * w ^ (-(1 / 2 : ℝ)) := by
  have hτ0 : N - k ≠ 0 := sub_ne_zero.2 hNk
  have e : w ^ (N - 1) = w ^ (k - 1) * w ^ (N - k) := by
    rw [← Real.rpow_natCast, ← Real.rpow_add hw]
    congr 1
    have : ((k - 1 : ℕ) : ℝ) = (k : ℝ) - 1 := by rw [Nat.cast_sub hk]; simp
    rw [this]; ring
  have h := one_sub_rpow_bound hw hw1 hτ0 hτ
  have hw0 : (1 : ℝ) ≤ w ^ (-(1 / 2 : ℝ)) := Real.one_le_rpow_of_pos_of_le_one_of_nonpos hw hw1 (by norm_num)
  have hτa : 0 < |N - k| := abs_pos.2 hτ0
  have key : theta' R N k w = -(R / 2) * w ^ (k - 1) + R * N / (2 * (N - k)) * (w ^ (k - 1) * (1 - w ^ (N - k))) := by
    unfold theta'
    rw [e]
    field_simp
    ring
  rw [key]
  have hp : 0 < w ^ (k - 1) := pow_pos hw _
  have h1 : |R * N / (2 * (N - k)) * (w ^ (k - 1) * (1 - w ^ (N - k)))| ≤ |R| * |N| * 2 * w ^ (k - 1) * w ^ (-(1 / 2 : ℝ)) := by
    simp only [abs_mul, abs_div, abs_two, abs_of_pos hp]
    calc |R| * |N| / (2 * |N - k|) * (w ^ (k - 1) * |1 - w ^ (N - k)|)
        ≤ |R| * |N| / (2 * |N - k|) * (w ^ (k - 1) * (4 * |N - k| * w ^ (-(1 / 2 : ℝ)))) := by gcongr
      _ = |R| * |N| * 2 * w ^ (k - 1) * w ^ (-(1 / 2 : ℝ)) := by field_simp; ring
  have h2 : |-(R / 2) * w ^ (k - 1)| ≤ |R| / 2 * w ^ (k - 1) * w ^ (-(1 / 2 : ℝ)) := by
    rw [abs_mul, abs_neg, abs_div, abs_two, abs_of_pos hp]
    have hq := mul_nonneg (mul_nonneg (abs_nonneg R) hp.le) (sub_nonneg.2 hw0)
    nlinarith [hq]
  calc _ ≤ |-(R / 2) * w ^ (k - 1)| + |R * N / (2 * (N - k)) * (w ^ (k - 1) * (1 - w ^ (N - k)))| := abs_add_le _ _
    _ ≤ |R| / 2 * w ^ (k - 1) * w ^ (-(1 / 2 : ℝ)) + |R| * |N| * 2 * w ^ (k - 1) * w ^ (-(1 / 2 : ℝ)) := add_le_add h2 h1
    _ = |R| / 2 * (1 + 4 * |N|) * w ^ (k - 1) * w ^ (-(1 / 2 : ℝ)) := by ring


/-- **The residual of the reference curve Φ = P + θ is small.** In the variables a = w^(k−1) (a ≤ w for k ≥ 2) and s = w^(−1/2)
(s ≥ 1, w s² = 1): if E(P) = (w (w + 2) + κ (w + P)²) P′ − 2N ((1 + w) P − w) satisfies |E(P) − R w a| ≤ M_res w² a,
|P| ≤ M_p w, |P′| ≤ M_p′, |θ| ≤ c₀ w a s, |θ′| ≤ c₁ a s and R w a + 2 w θ′ − 2 N θ = 0, then
|E(P + θ)| ≤ M₅ w² a s with M₅ explicit. -/
theorem EPhi_abstract {w a s κ N R Mp Mp' Mres c0 c1 P P' θ θ' Eres : ℝ} (hw : 0 < w) (hw1 : w ≤ 1) (ha : 0 < a) (haw : a ≤ w)
    (hs : 1 ≤ s) (hws : w * s ^ 2 = 1) (hκ : 0 ≤ κ) (hMres : 0 ≤ Mres) (hMp : 0 ≤ Mp) (hc0 : 0 ≤ c0)
    (hc1 : 0 ≤ c1)
    (hP : |P| ≤ Mp * w) (hP' : |P'| ≤ Mp') (hθ : |θ| ≤ c0 * (w * a) * s) (hθ' : |θ'| ≤ c1 * a * s)
    (hEres : Eres = (w * (w + 2) + κ * (w + P) ^ 2) * P' - 2 * N * ((1 + w) * P - w))
    (hres : |Eres - R * (w * a)| ≤ Mres * (w ^ 2 * a))
    (hθres : R * (w * a) + 2 * w * θ' - 2 * N * θ = 0) :
    |(w * (w + 2) + κ * (w + (P + θ)) ^ 2) * (P' + θ') - 2 * N * ((1 + w) * (P + θ) - w)| ≤
      (Mres + (1 + κ * (1 + Mp) ^ 2) * c1 + 2 * |N| * c0 + 2 * κ * (1 + Mp) * c0 * (Mp' + c1) + κ * c0 ^ 2 * (Mp' + c1)) *
        (w ^ 2 * a) * s := by
  have hid : (w * (w + 2) + κ * (w + (P + θ)) ^ 2) * (P' + θ') - 2 * N * ((1 + w) * (P + θ) - w) =
      (Eres - R * (w * a)) + (R * (w * a) + 2 * w * θ' - 2 * N * θ) + (w ^ 2 + κ * (w + P) ^ 2) * θ' - 2 * N * w * θ +
        κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ') := by
    rw [hEres]; ring
  rw [hid, hθres, add_zero]
  have has : a * s ≤ 1 := by
    have h1 : w * s ≤ 1 := by nlinarith [mul_pos hw (by linarith : (0 : ℝ) < s)]
    nlinarith
  have hPw : |w + P| ≤ (1 + Mp) * w := by
    calc |w + P| ≤ |w| + |P| := abs_add_le _ _
      _ ≤ w + Mp * w := by rw [abs_of_pos hw]; linarith
      _ = (1 + Mp) * w := by ring
  have hPt : |P' + θ'| ≤ Mp' + c1 := by
    calc |P' + θ'| ≤ |P'| + |θ'| := abs_add_le _ _
      _ ≤ Mp' + c1 * a * s := add_le_add hP' hθ'
      _ ≤ Mp' + c1 := by nlinarith [mul_le_mul_of_nonneg_left has hc1]
  have hws2 : 0 ≤ w ^ 2 * a * s := by positivity
  -- the five terms
  have t0 : |Eres - R * (w * a)| ≤ Mres * (w ^ 2 * a) * s := by
    calc _ ≤ Mres * (w ^ 2 * a) := hres
      _ ≤ Mres * (w ^ 2 * a) * s := by
          have : 0 ≤ Mres * (w ^ 2 * a) := by positivity
          nlinarith
  have t1 : |(w ^ 2 + κ * (w + P) ^ 2) * θ'| ≤ (1 + κ * (1 + Mp) ^ 2) * c1 * (w ^ 2 * a) * s := by
    rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ w ^ 2 + κ * (w + P) ^ 2)]
    have hq : (w + P) ^ 2 ≤ ((1 + Mp) * w) ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) hPw 2
    have hD : w ^ 2 + κ * (w + P) ^ 2 ≤ (1 + κ * (1 + Mp) ^ 2) * w ^ 2 := by nlinarith [mul_le_mul_of_nonneg_left hq hκ]
    calc (w ^ 2 + κ * (w + P) ^ 2) * |θ'| ≤ ((1 + κ * (1 + Mp) ^ 2) * w ^ 2) * (c1 * a * s) :=
          mul_le_mul hD hθ' (abs_nonneg _) (by positivity)
      _ = (1 + κ * (1 + Mp) ^ 2) * c1 * (w ^ 2 * a) * s := by ring
  have t2 : |2 * N * w * θ| ≤ 2 * |N| * c0 * (w ^ 2 * a) * s := by
    rw [abs_mul, abs_mul, abs_mul, abs_two, abs_of_pos hw]
    calc 2 * |N| * w * |θ| ≤ 2 * |N| * w * (c0 * (w * a) * s) := by gcongr
      _ = 2 * |N| * c0 * (w ^ 2 * a) * s := by ring
  have t3 : |κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ')| ≤
      (2 * κ * (1 + Mp) * c0 * (Mp' + c1) + κ * c0 ^ 2 * (Mp' + c1)) * (w ^ 2 * a) * s := by
    have hθ2 : θ ^ 2 ≤ c0 ^ 2 * (w ^ 2 * a) * s := by
      have h1 : θ ^ 2 ≤ (c0 * (w * a) * s) ^ 2 := by
        rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) hθ 2
      calc θ ^ 2 ≤ (c0 * (w * a) * s) ^ 2 := h1
        _ = c0 ^ 2 * (w * a ^ 2 * (w * s ^ 2)) := by ring
        _ = c0 ^ 2 * (w * a ^ 2) := by rw [hws]; ring
        _ ≤ c0 ^ 2 * (w ^ 2 * a * s) := by
            apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
            have h1 : w * a ^ 2 ≤ w ^ 2 * a := by
              calc w * a ^ 2 = (w * a) * a := by ring
                _ ≤ (w * a) * w := mul_le_mul_of_nonneg_left haw (by positivity)
                _ = w ^ 2 * a := by ring
            have h2 : w ^ 2 * a ≤ w ^ 2 * a * s := le_mul_of_one_le_right (by positivity) hs
            linarith
        _ = c0 ^ 2 * (w ^ 2 * a) * s := by ring
    have hin : |2 * (w + P) * θ + θ ^ 2| ≤ 2 * (1 + Mp) * c0 * (w ^ 2 * a) * s + c0 ^ 2 * (w ^ 2 * a) * s := by
      calc |2 * (w + P) * θ + θ ^ 2| ≤ |2 * (w + P) * θ| + |θ ^ 2| := abs_add_le _ _
        _ ≤ 2 * (1 + Mp) * c0 * (w ^ 2 * a) * s + c0 ^ 2 * (w ^ 2 * a) * s := by
            refine add_le_add ?_ (by rw [abs_of_nonneg (sq_nonneg θ)]; exact hθ2)
            rw [abs_mul, abs_mul, abs_two]
            calc 2 * |w + P| * |θ| ≤ 2 * ((1 + Mp) * w) * (c0 * (w * a) * s) := by gcongr
              _ = 2 * (1 + Mp) * c0 * (w ^ 2 * a) * s := by ring
    rw [abs_mul, abs_mul, abs_of_nonneg hκ]
    calc κ * |2 * (w + P) * θ + θ ^ 2| * |P' + θ'| ≤ κ * (2 * (1 + Mp) * c0 * (w ^ 2 * a) * s + c0 ^ 2 * (w ^ 2 * a) * s) * (Mp' + c1) := by
          gcongr
      _ = (2 * κ * (1 + Mp) * c0 * (Mp' + c1) + κ * c0 ^ 2 * (Mp' + c1)) * (w ^ 2 * a) * s := by ring
  calc _ ≤ |Eres - R * (w * a)| + |(w ^ 2 + κ * (w + P) ^ 2) * θ'| + |2 * N * w * θ| +
        |κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ')| := by
        have e : Eres - R * (w * a) + (w ^ 2 + κ * (w + P) ^ 2) * θ' - 2 * N * w * θ +
            κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ') = (Eres - R * (w * a)) + (w ^ 2 + κ * (w + P) ^ 2) * θ' +
            (-(2 * N * w * θ)) + κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ') := by ring
        rw [e]
        calc _ ≤ |(Eres - R * (w * a)) + (w ^ 2 + κ * (w + P) ^ 2) * θ' + (-(2 * N * w * θ))| +
              |κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ')| := abs_add_le _ _
          _ ≤ |(Eres - R * (w * a)) + (w ^ 2 + κ * (w + P) ^ 2) * θ'| + |-(2 * N * w * θ)| +
              |κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ')| := by gcongr; exact abs_add_le _ _
          _ ≤ |Eres - R * (w * a)| + |(w ^ 2 + κ * (w + P) ^ 2) * θ'| + |-(2 * N * w * θ)| +
              |κ * (2 * (w + P) * θ + θ ^ 2) * (P' + θ')| := by gcongr; exact abs_add_le _ _
          _ = _ := by rw [abs_neg]
    _ ≤ Mres * (w ^ 2 * a) * s + (1 + κ * (1 + Mp) ^ 2) * c1 * (w ^ 2 * a) * s + 2 * |N| * c0 * (w ^ 2 * a) * s +
        (2 * κ * (1 + Mp) * c0 * (Mp' + c1) + κ * c0 ^ 2 * (Mp' + c1)) * (w ^ 2 * a) * s := by
        linarith
    _ = _ := by ring


/-- **A linear equation with an integrable forcing stays bounded.** If q′ = h q + f on (0, v) with |h| ≤ L w^(ε−1) and
|f| ≤ M w^(−3/4), then q(w)² ≤ (1 + q(u)²) exp (2 (L/ε) u^ε + 4 M u^(1/4)) for 0 < w < u < v. -/
theorem forced_bound {q h f : ℝ → ℝ} {v L M ε : ℝ} (hε : 0 < ε) (hL : 0 ≤ L) (hM : 0 ≤ M)
    (hd : ∀ w ∈ Set.Ioo 0 v, HasDerivAt q (h w * q w + f w) w)
    (hh : ∀ w ∈ Set.Ioo 0 v, |h w| ≤ L * w ^ (ε - 1))
    (hf : ∀ w ∈ Set.Ioo 0 v, |f w| ≤ M * w ^ (-(3 / 4 : ℝ))) :
    ∀ u ∈ Set.Ioo 0 v, ∀ w ∈ Set.Ioo 0 u,
      q w ^ 2 ≤ (1 + q u ^ 2) * Real.exp (2 * (L / ε * u ^ ε) + 4 * M * u ^ (1 / 4 : ℝ)) := by
  set G : ℝ → ℝ := fun w => 2 * (L / ε * w ^ ε) + 4 * M * w ^ (1 / 4 : ℝ) with hG
  have hGd : ∀ w ∈ Set.Ioo 0 v, HasDerivAt G (2 * L * w ^ (ε - 1) + M * w ^ (-(3 / 4 : ℝ))) w := by
    intro w hw
    have h1 := ((Real.hasDerivAt_rpow_const (p := ε) (x := w) (Or.inl hw.1.ne')).const_mul (L / ε)).const_mul 2
    have h2 := (Real.hasDerivAt_rpow_const (p := (1 / 4 : ℝ)) (x := w) (Or.inl hw.1.ne')).const_mul (4 * M)
    refine (h1.add h2).congr_deriv ?_
    have : (1 / 4 : ℝ) - 1 = -(3 / 4) := by norm_num
    rw [this]
    field_simp
  set Y : ℝ → ℝ := fun w => (1 + q w ^ 2) * Real.exp (G w) with hY
  have hYd : ∀ w ∈ Set.Ioo 0 v, HasDerivAt Y (Real.exp (G w) * (2 * q w * (h w * q w + f w) +
      (1 + q w ^ 2) * (2 * L * w ^ (ε - 1) + M * w ^ (-(3 / 4 : ℝ))))) w := by
    intro w hw
    have h1 := (((hd w hw).pow 2).const_add 1).mul (hGd w hw).exp
    refine h1.congr_deriv ?_
    simp only [Pi.pow_apply]
    ring
  have hmono : MonotoneOn Y (Set.Ioo 0 v) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 v) (fun w hw => (hYd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hYd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hYd w hw).deriv]
      refine mul_nonneg (Real.exp_pos _).le ?_
      have hp1 : 0 ≤ w ^ (ε - 1) := Real.rpow_nonneg hw.1.le _
      have hp2 : 0 ≤ w ^ (-(3 / 4 : ℝ)) := Real.rpow_nonneg hw.1.le _
      have h1 := hh w hw
      have h2 := hf w hw
      have hq := sq_nonneg (q w)
      have e1 : h w * q w ^ 2 ≥ -(L * w ^ (ε - 1)) * q w ^ 2 := by
        have := (abs_le.mp h1).1
        nlinarith
      have e2 : f w * q w ≥ -(M * w ^ (-(3 / 4 : ℝ))) * ((1 + q w ^ 2) / 2) := by
        have h4 : |q w| ≤ (1 + q w ^ 2) / 2 := by nlinarith [sq_nonneg (|q w| - 1), sq_abs (q w)]
        have h6 : |f w * q w| ≤ (M * w ^ (-(3 / 4 : ℝ))) * ((1 + q w ^ 2) / 2) := by
          rw [abs_mul]; exact mul_le_mul h2 h4 (abs_nonneg _) (by positivity)
        have := neg_abs_le (f w * q w)
        linarith
      nlinarith [mul_nonneg hL hp1, mul_nonneg hM hp2, mul_nonneg (mul_nonneg hM hp2) hq]
  intro u hu w hw
  have hw' : w ∈ Set.Ioo 0 v := ⟨hw.1, hw.2.trans hu.2⟩
  have h1 := hmono hw' hu hw.2.le
  simp only [hY] at h1
  have hGw : 0 ≤ G w := by
    simp only [hG]
    have := Real.rpow_nonneg hw.1.le ε
    have := Real.rpow_nonneg hw.1.le (1 / 4 : ℝ)
    positivity
  calc q w ^ 2 ≤ (1 + q w ^ 2) * Real.exp (G w) := by
        have : 1 ≤ Real.exp (G w) := Real.one_le_exp hGw
        nlinarith [sq_nonneg (q w)]
    _ ≤ (1 + q u ^ 2) * Real.exp (G u) := h1


/-- **r = (ψ − Φ)/w^N for a solution ψ and an approximate solution Φ with residual E.** r′ = r h + f with h = H − N/w and
f = −E/(D w^N), D the bracket at ψ. -/
theorem rderiv_forced {κ N w E : ℝ} {ψ0 ψ0' ψ ψ' : ℝ → ℝ} (hwp : 0 < w) (h0 : HasDerivAt ψ0 (ψ0' w) w)
    (e0 : (w * (w + 2) + κ * (w + ψ0 w) ^ 2) * ψ0' w = 2 * N * ((1 + w) * ψ0 w - w) + E)
    (h1 : HasDerivAt ψ (ψ' w) w)
    (e1 : (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hD1 : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2) :
    HasDerivAt (fun w => (ψ w - ψ0 w) / w ^ N)
      (((ψ w - ψ0 w) / w ^ N) * ((2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
        (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2) - N / w) +
        (-E / ((w * (w + 2) + κ * (w + ψ w) ^ 2) * w ^ N))) w := by
  have hz' := h1.sub h0
  have hp := Real.hasDerivAt_rpow_const (p := N) (x := w) (Or.inl hwp.ne')
  have hA : 0 < w ^ N := Real.rpow_pos_of_pos hwp N
  have hq := hz'.div hp hA.ne'
  refine hq.congr_deriv ?_
  have key : (w * (w + 2) + κ * (w + ψ w) ^ 2) * (ψ' w - ψ0' w) =
      (ψ w - ψ0 w) * (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) - E := by
    linear_combination e1 - e0
  have hsum : (w + ψ0 w) + (ψ w - ψ0 w) = w + ψ w := by ring
  have hDne := hD1.ne'
  have hzp : ψ' w - ψ0' w = (ψ w - ψ0 w) * ((2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
      (w * (w + 2) + κ * (w + ψ w) ^ 2)) - E / (w * (w + 2) + κ * (w + ψ w) ^ 2) := by
    field_simp
    linarith [key]
  have hpow : w ^ (N - 1) = w ^ N / w := Real.rpow_sub_one hwp.ne' N
  simp only [Pi.sub_apply, hsum]
  rw [hpow, show (ψ' w - ψ0' w) = _ from hzp]
  field_simp
  ring


/-! ### The polynomial part P = Σ_(i<k) a_i w^i and its residual -/

/-- The sequence cut below k. -/
def trunc' (k : ℕ) (a : ℕ → ℝ) : ℕ → ℝ := fun j => if j < k then a j else 0

/-- The polynomial Σ_(i<k) a_i X^i. -/
def Ppoly (k : ℕ) (a : ℕ → ℝ) : Polynomial ℝ := ∑ i ∈ Finset.range k, Polynomial.C (a i) * Polynomial.X ^ i

/-- The residual of the plane system at the polynomial P. -/
def Epoly (n N : ℝ) (k : ℕ) (a : ℕ → ℝ) : Polynomial ℝ :=
  (Polynomial.X * (Polynomial.X + 2) + Polynomial.C (kap n N) * (Polynomial.X + Ppoly k a) ^ 2) *
      Polynomial.derivative (Ppoly k a) - Polynomial.C (2 * N) * ((1 + Polynomial.X) * Ppoly k a - Polynomial.X)

theorem coe_Ppoly (k : ℕ) (a : ℕ → ℝ) : ((Ppoly k a : Polynomial ℝ) : ℝ⟦X⟧) = ser (trunc' k a) := by
  ext j
  rw [Polynomial.coeff_coe, ser, coeff_mk]
  simp only [Ppoly, Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul_X_pow, trunc']
  rw [Finset.sum_ite_eq]
  simp [Finset.mem_range]

theorem coe_Epoly (n N : ℝ) (k : ℕ) (a : ℕ → ℝ) : ((Epoly n N k a : Polynomial ℝ) : ℝ⟦X⟧) = Eser n N (trunc' k a) := by
  unfold Epoly Eser
  simp only [Polynomial.coe_sub, Polynomial.coe_mul, Polynomial.coe_add, Polynomial.coe_pow, Polynomial.coe_C,
    Polynomial.coe_X, Polynomial.coe_one, ← PowerSeries.derivative_coe, coe_Ppoly]
  rw [show ((2 : Polynomial ℝ) : ℝ⟦X⟧) = 2 from map_ofNat Polynomial.coeToPowerSeries.ringHom 2]


theorem coeff_Eser_congr {n N : ℝ} {a b : ℕ → ℝ} (ha0 : a 0 = 0) (hb0 : b 0 = 0) {j : ℕ} (h : ∀ i ≤ j, a i = b i) :
    coeff j (Eser n N a) = coeff j (Eser n N b) := by
  obtain ⟨a0, a1, ag⟩ := coeff_ser (n := n) (N := N) ha0
  obtain ⟨b0, b1, bg⟩ := coeff_ser (n := n) (N := N) hb0
  rcases j with _ | _ | j
  · rw [a0, b0]
  · rw [a1, b1, h 1 le_rfl]
  · rw [ag (j + 2) (by omega), bg (j + 2) (by omega), h (j + 2) le_rfl, h (j + 2 - 1) (by omega),
      cub_congr (fun i hi => h i (by omega))]

/-- Below k the residual of the cut slow series vanishes (the recursion of `echoA`). -/
theorem Eser_trunc_low {n N : ℝ} {k : ℕ} (hN : N ≠ 1) (hNj : ∀ i : ℕ, i < k → (i : ℝ) ≠ N) {j : ℕ} (hj : j < k) :
    coeff j (Eser n N (trunc' k (echoA n N))) = 0 := by
  have hb0 : trunc' k (echoA n N) 0 = 0 := by simp [trunc', echoA_zero]
  rw [coeff_Eser_congr (a := trunc' k (echoA n N)) (b := echoA n N) hb0 (echoA_zero n N) (fun i hi => by simp [trunc', show i < k by omega])]
  exact coeff_ser_echoA hN j (hNj j hj)

/-- At order k the residual of the cut series is R_k = `Rj n N a k`. -/
theorem Eser_trunc_k {n N : ℝ} {k : ℕ} (hk : 2 ≤ k) (a : ℕ → ℝ) (ha0 : a 0 = 0) :
    coeff k (Eser n N (trunc' k a)) = Rj n N a k := by
  have hb0 : trunc' k a 0 = 0 := by simp [trunc', ha0]
  obtain ⟨-, -, hg⟩ := coeff_ser (n := n) (N := N) hb0
  rw [hg k hk]
  unfold Rj
  have e1 : trunc' k a k = 0 := by simp [trunc']
  have e2 : trunc' k a (k - 1) = a (k - 1) := by simp [trunc', show k - 1 < k by omega]
  rw [e1, e2, cub_congr (a := trunc' k a) (b := a) (fun i hi => by simp [trunc', hi])]
  ring

theorem tt_trunc_zero {k : ℕ} (hk : 2 ≤ k) (a : ℕ → ℝ) {i : ℕ} (hi : k ≤ i) : DSS.EchoFreeSigns.tt (trunc' k a) i = 0 := by
  unfold DSS.EchoFreeSigns.tt trunc'
  have h1 : ¬ i < k := by omega
  have h2 : ¬ i = 1 := by omega
  simp [h1, h2]

theorem sq2_trunc_zero {k : ℕ} (hk : 2 ≤ k) (a : ℕ → ℝ) {m : ℕ} (hm : 2 * k ≤ m) : DSS.EchoFreeSigns.sq2 (trunc' k a) m = 0 := by
  unfold sq2
  refine Finset.sum_eq_zero fun i hi => ?_
  rw [Finset.mem_Ioo] at hi
  by_cases h : k ≤ i
  · rw [tt_trunc_zero hk a h, zero_mul]
  · rw [tt_trunc_zero hk a (by omega : k ≤ m - i), mul_zero]

/-- From order 3 k on the residual of the cut series vanishes: it is a polynomial of degree < 3 k. -/
theorem Eser_trunc_high {n N : ℝ} {k : ℕ} (hk : 2 ≤ k) (a : ℕ → ℝ) (ha0 : a 0 = 0) {j : ℕ} (hj : 3 * k ≤ j) :
    coeff j (Eser n N (trunc' k a)) = 0 := by
  have hb0 : trunc' k a 0 = 0 := by simp [trunc', ha0]
  obtain ⟨-, -, hg⟩ := coeff_ser (n := n) (N := N) hb0
  rw [hg j (by omega)]
  have e1 : trunc' k a j = 0 := by simp [trunc', show ¬ j < k by omega]
  have e2 : trunc' k a (j - 1) = 0 := by simp [trunc', show ¬ j - 1 < k by omega]
  have e3 : cub (trunc' k a) j = 0 := by
    unfold cub
    refine Finset.sum_eq_zero fun m hm => ?_
    rw [Finset.mem_Icc] at hm
    by_cases h : 2 * k ≤ m
    · rw [sq2_trunc_zero hk a h, zero_mul]
    · have : trunc' k a (j - m + 1) = 0 := by simp [trunc', show ¬ j - m + 1 < k by omega]
      rw [this]; ring
  rw [e1, e2, e3]; ring


/-- The values of the polynomial P = Σ_(i<k) a_i w^i and of its derivative. -/
def Pv (k : ℕ) (a : ℕ → ℝ) (w : ℝ) : ℝ := ∑ i ∈ Finset.range k, a i * w ^ i

def Pd (k : ℕ) (a : ℕ → ℝ) (w : ℝ) : ℝ := ∑ i ∈ Finset.range k, a i * ((i : ℝ) * w ^ (i - 1))

theorem Pv_deriv (k : ℕ) (a : ℕ → ℝ) (w : ℝ) : HasDerivAt (Pv k a) (Pd k a w) w := by
  unfold Pv Pd
  exact HasDerivAt.fun_sum (u := Finset.range k) (A := fun i x => a i * x ^ i) (A' := fun i => a i * ((i : ℝ) * w ^ (i - 1)))
    (x := w) (fun i _ => (hasDerivAt_pow i w).const_mul (a i))

theorem eval_Ppoly (k : ℕ) (a : ℕ → ℝ) (w : ℝ) :
    Polynomial.eval w (Ppoly k a) = Pv k a w ∧ Polynomial.eval w (Polynomial.derivative (Ppoly k a)) = Pd k a w := by
  constructor
  · simp [Ppoly, Pv, Polynomial.eval_finsetSum]
  · simp [Ppoly, Pd, Polynomial.eval_finsetSum, Polynomial.derivative_X_pow]

theorem eval_Epoly (n N : ℝ) (k : ℕ) (a : ℕ → ℝ) (w : ℝ) :
    Polynomial.eval w (Epoly n N k a) =
      (w * (w + 2) + kap n N * (w + Pv k a w) ^ 2) * Pd k a w - 2 * N * ((1 + w) * Pv k a w - w) := by
  obtain ⟨h1, h2⟩ := eval_Ppoly k a w
  simp [Epoly, h1, h2]

theorem Epoly_coeff (n N : ℝ) (k : ℕ) (a : ℕ → ℝ) (j : ℕ) :
    (Epoly n N k a).coeff j = coeff j (Eser n N (trunc' k a)) := by
  rw [← coe_Epoly, Polynomial.coeff_coe]

/-- **The residual of the polynomial part.** For 0 < w ≤ 1: |E(P)(w) − R_k w^k| ≤ M_res w^(k+1) with R_k = `Rj n N a k` and
M_res = Σ_(k < j < 3k) |coeff_j|, the coefficients of the residual of the cut series (those below k vanish by the recursion). -/
theorem Epoly_resid {n N : ℝ} {k : ℕ} (hk : 2 ≤ k) (hN : N ≠ 1) (hNj : ∀ i : ℕ, i < k → (i : ℝ) ≠ N)
    (a : ℕ → ℝ) (ha0 : a 0 = 0) (hak : a = echoA n N) {w : ℝ} (hw : 0 < w) (hw1 : w ≤ 1) :
    |(w * (w + 2) + kap n N * (w + Pv k a w) ^ 2) * Pd k a w - 2 * N * ((1 + w) * Pv k a w - w) - Rj n N a k * w ^ k| ≤
      (∑ j ∈ Finset.Ico (k + 1) (3 * k), |coeff j (Eser n N (trunc' k a))|) * w ^ (k + 1) := by
  rw [← eval_Epoly]
  have hdeg : (Epoly n N k a).natDegree < 3 * k := by
    have : (Epoly n N k a).natDegree ≤ 3 * k - 1 := by
      rw [Polynomial.natDegree_le_iff_coeff_eq_zero]
      intro j hj
      rw [Epoly_coeff]
      exact Eser_trunc_high hk a ha0 (by omega)
    omega
  rw [Polynomial.eval_eq_sum_range' hdeg]
  have hsplit : ∑ j ∈ Finset.range (3 * k), (Epoly n N k a).coeff j * w ^ j =
      ∑ j ∈ Finset.range k, (Epoly n N k a).coeff j * w ^ j + ∑ j ∈ Finset.Ico k (3 * k), (Epoly n N k a).coeff j * w ^ j :=
    (Finset.sum_range_add_sum_Ico _ (by omega)).symm
  have hlow : ∑ j ∈ Finset.range k, (Epoly n N k a).coeff j * w ^ j = 0 := by
    refine Finset.sum_eq_zero fun j hj => ?_
    rw [Epoly_coeff, hak, Eser_trunc_low hN hNj (Finset.mem_range.mp hj), zero_mul]
  have hk' : ∑ j ∈ Finset.Ico k (3 * k), (Epoly n N k a).coeff j * w ^ j =
      (Epoly n N k a).coeff k * w ^ k + ∑ j ∈ Finset.Ico (k + 1) (3 * k), (Epoly n N k a).coeff j * w ^ j :=
    Finset.sum_eq_sum_Ico_succ_bot (by omega) _
  rw [hsplit, hlow, zero_add, hk', Epoly_coeff, Eser_trunc_k hk a ha0, add_sub_cancel_left]
  calc |∑ j ∈ Finset.Ico (k + 1) (3 * k), (Epoly n N k a).coeff j * w ^ j|
      ≤ ∑ j ∈ Finset.Ico (k + 1) (3 * k), |(Epoly n N k a).coeff j * w ^ j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ j ∈ Finset.Ico (k + 1) (3 * k), |coeff j (Eser n N (trunc' k a))| * w ^ (k + 1) := by
        refine Finset.sum_le_sum fun j hj => ?_
        rw [Finset.mem_Ico] at hj
        rw [abs_mul, abs_of_pos (pow_pos hw j), Epoly_coeff]
        exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hw.le hw1 hj.1) (abs_nonneg _)
    _ = _ := by rw [← Finset.sum_mul]

/-- |P(w)| ≤ M_p w and |P′(w)| ≤ M_p′ for 0 < w ≤ 1 and a₀ = 0. -/
theorem Pv_bound (k : ℕ) (a : ℕ → ℝ) (ha0 : a 0 = 0) {w : ℝ} (hw : 0 < w) (hw1 : w ≤ 1) :
    |Pv k a w| ≤ (∑ i ∈ Finset.range k, |a i|) * w ∧ |Pd k a w| ≤ ∑ i ∈ Finset.range k, |a i| * i := by
  constructor
  · unfold Pv
    calc |∑ i ∈ Finset.range k, a i * w ^ i| ≤ ∑ i ∈ Finset.range k, |a i * w ^ i| := Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ i ∈ Finset.range k, |a i| * w := by
          refine Finset.sum_le_sum fun i hi => ?_
          rw [abs_mul, abs_of_pos (pow_pos hw i)]
          rcases Nat.eq_zero_or_pos i with rfl | hi0
          · simp [ha0]
          · exact mul_le_mul_of_nonneg_left (by simpa using pow_le_pow_of_le_one hw.le hw1 (Nat.one_le_of_lt hi0)) (abs_nonneg _)
      _ = _ := by rw [Finset.sum_mul]
  · unfold Pd
    calc |∑ i ∈ Finset.range k, a i * ((i : ℝ) * w ^ (i - 1))| ≤ ∑ i ∈ Finset.range k, |a i * ((i : ℝ) * w ^ (i - 1))| :=
          Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ i ∈ Finset.range k, |a i| * i := by
          refine Finset.sum_le_sum fun i hi => ?_
          rw [abs_mul, abs_mul, abs_of_nonneg (Nat.cast_nonneg i : (0 : ℝ) ≤ i), abs_of_pos (pow_pos hw _)]
          have : w ^ (i - 1) ≤ 1 := pow_le_one₀ hw.le hw1
          have h0 : 0 ≤ |a i| * i := by positivity
          nlinarith [mul_nonneg h0 (sub_nonneg.2 this)]


/-- **The tail of the slow series is O(w^(k+1)).** For the series of `echoA` with |N − j| ≥ c j (j ≥ 2) and 0 < w ≤ ρ/2:
|ψ₀(w) − P(w) − a_k w^k| ≤ (2 B/ρ^k) w^(k+1), P = Σ_(i<k) a_i w^i, B = `slowB N`, ρ = `slowRho n N c`. -/
theorem tail_bound {n N c w : ℝ} {k : ℕ} (hc : 0 < c) (hN : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hw : 0 < w) (hwρ : w ≤ slowRho n N c / 2) :
    |ev (ser (echoA n N)) w - Pv k (echoA n N) w - echoA n N k * w ^ k| ≤ (2 * slowB N / slowRho n N c ^ k) * w ^ (k + 1) := by
  have hρ := slowRho_pos (n := n) hc hN
  have hB := slowB_pos hN
  have hcoef : ∀ j, |echoA n N j| * slowRho n N c ^ j ≤ slowB N * slowRho n N c := fun j => by
    have := slow_bound (n := n) hc hN hden j
    have h2 : |echoA n N j| * slowRho n N c ^ j ≤ ∑ l ∈ Finset.range (j + 2), |echoA n N l| * slowRho n N c ^ l :=
      Finset.single_le_sum (f := fun l => |echoA n N l| * slowRho n N c ^ l) (fun l _ => by positivity)
        (Finset.mem_range.mpr (by omega))
    linarith
  have hsum : Summable fun i => echoA n N i * w ^ i := by
    have := (slow_ok (n := n) hc hN hden).summable (x := w) (by rw [abs_of_pos hw]; linarith)
    simpa [ser] using this
  have hsplit := hsum.sum_add_tsum_nat_add (k + 1)
  have e1 : ∑ i ∈ Finset.range (k + 1), echoA n N i * w ^ i = Pv k (echoA n N) w + echoA n N k * w ^ k := by
    rw [Finset.sum_range_succ]; rfl
  have e2 : ev (ser (echoA n N)) w = ∑' i, echoA n N i * w ^ i := by simp [ev, ser]
  have hdiff : ev (ser (echoA n N)) w - Pv k (echoA n N) w - echoA n N k * w ^ k =
      ∑' i, echoA n N (i + (k + 1)) * w ^ (i + (k + 1)) := by
    rw [e2, ← hsplit, e1]; ring
  rw [hdiff]
  set C : ℝ := slowB N * slowRho n N c / slowRho n N c ^ (k + 1) * w ^ (k + 1) with hC
  have hgeo : HasSum (fun i : ℕ => C * (1 / 2 : ℝ) ^ i) (C * 2) := by
    have := (hasSum_geometric_two).mul_left C
    simpa using this
  have hbd : ∀ i : ℕ, ‖echoA n N (i + (k + 1)) * w ^ (i + (k + 1))‖ ≤ C * (1 / 2 : ℝ) ^ i := by
    intro i
    rw [Real.norm_eq_abs, abs_mul, abs_of_pos (pow_pos hw _)]
    have h1 := hcoef (i + (k + 1))
    have hρp : 0 < slowRho n N c ^ (i + (k + 1)) := pow_pos hρ _
    have h2 : |echoA n N (i + (k + 1))| ≤ slowB N * slowRho n N c / slowRho n N c ^ (i + (k + 1)) := by
      rw [le_div_iff₀ hρp]; exact h1
    have h3 : (w / slowRho n N c) ^ i ≤ (1 / 2) ^ i := by
      apply pow_le_pow_left₀ (by positivity)
      rw [div_le_iff₀ hρ]; linarith
    calc |echoA n N (i + (k + 1))| * w ^ (i + (k + 1)) ≤ slowB N * slowRho n N c / slowRho n N c ^ (i + (k + 1)) * w ^ (i + (k + 1)) := by
          gcongr
      _ = slowB N * slowRho n N c / slowRho n N c ^ (k + 1) * w ^ (k + 1) * (w / slowRho n N c) ^ i := by
          rw [div_pow]; field_simp; ring
      _ ≤ C * (1 / 2) ^ i := by rw [hC]; gcongr
  have := tsum_of_norm_bounded hgeo hbd
  rw [Real.norm_eq_abs] at this
  refine this.trans (le_of_eq ?_)
  rw [hC]
  field_simp
  ring


/-- The coefficient a_j(N) of the slow series is continuous in N at N₀ > 1 when N₀ is not one of 2, …, j. -/
theorem echoA_cont_le {n N₀ : ℝ} (hN1 : 1 < N₀) (j : ℕ) (hint : ∀ i : ℕ, 2 ≤ i → i ≤ j → N₀ ≠ i) :
    ContinuousAt (fun N => echoA n N j) N₀ := by
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    match j with
    | 0 => exact continuousAt_const
    | 1 =>
      simp only [echoA_one]
      exact continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith)
    | j + 2 =>
      have e : (fun N => echoA n N (j + 2)) = fun N => stepA n N (echoA n N) (j + 2) :=
        funext fun N => echoA_eq_step n N (j + 1)
      rw [e]
      simp only [stepA]
      refine ContinuousAt.div ?_ (continuousAt_const.mul (continuousAt_id.sub continuousAt_const)) ?_
      · exact DSS.EchoFreeSlowCont.Rj_cont (a := fun i N => echoA n N i) (by omega)
          (fun i hi => ih i (by omega) (fun i' h2 h3 => hint i' h2 (by omega)))
      · have := hint (j + 2) (by omega) le_rfl
        show 2 * (N₀ - ((j + 2 : ℕ) : ℝ)) ≠ 0
        intro h; apply this; linarith


/-- The constant M₅ of `EPhi_abstract` and the constant L of `pow_bound`, as functions of the data, for the pole. -/
def M5 (Mres κ Mp Mp' c0 c1 N : ℝ) : ℝ :=
  Mres + (1 + κ * (1 + Mp) ^ 2) * c1 + 2 * |N| * c0 + 2 * κ * (1 + Mp) * c0 * (Mp' + c1) + κ * c0 ^ 2 * (Mp' + c1)


/-- The bound of `pole_one`. -/
def Bpole (n N : ℝ) (K : ℕ) (wd Tb Mp Mp' Mres RR : ℝ) : ℝ :=
      (1 + ((1 + (Mp + 2 * RR)) * (wd / 2) ^ (-((K : ℝ) + 1 / 4))) ^ 2) *
        Real.exp (2 * (((N + 2 * N * kap n N * (1 + (Mp + 2 * RR)) ^ 2 + kap n N * (Mp' + RR / 2 * (1 + 4 * |N|)) *
          (2 * (1 + (Mp + 2 * RR)) + 1 / 2)) / 2 + (2 * N * kap n N + kap n N * (Mp' + RR / 2 * (1 + 4 * |N|)) / 2) / 2 *
          (2 * Tb + 2 * (Mp + 2 * RR) ^ 2)) / ((n - 1) / (2 * (n + 1))) * (wd / 2) ^ ((n - 1) / (2 * (n + 1)))) +
          4 * (M5 Mres (kap n N) Mp Mp' (2 * RR) (RR / 2 * (1 + 4 * |N|)) N / 2) * (wd / 2) ^ (1 / 4 : ℝ))

set_option maxHeartbeats 1000000 in
theorem pole_one {n N : ℝ} {K : ℕ} {a x₁ wd Tb Mp Mp' Mres RR : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hK : 2 ≤ K)
    (hNK : N ≠ K) (hτ : |N - K| ≤ 1 / 4) (hNn : n / 2 < N) (hN1 : 1 < N)
    (hv : ValidCenter n N a x₁ χ) (hg : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y))
    (hwd : 0 < wd) (hwd1 : wd ≤ 1) (hwdb : wd ≤ yc n a x₁ - 1)
    (hT : ∀ w ∈ Ioc 0 wd, (1 - χ (1 + w)) ^ 2 ≤ Tb * w ^ (1 + (n - 1) / (2 * (n + 1))))
    (hMp : ∑ i ∈ Finset.range K, |echoA n N i| ≤ Mp) (hMp' : ∑ i ∈ Finset.range K, |echoA n N i| * i ≤ Mp')
    (hMres : ∑ j ∈ Finset.Ico (K + 1) (3 * K), |coeff j (Eser n N (trunc' K (echoA n N)))| ≤ Mres)
    (hR : |Rj n N (echoA n N) K| ≤ RR) (hMp0 : 0 ≤ Mp) (hRR : 0 ≤ RR) (hTb : 0 ≤ Tb) :
    (Cc n N + echoA n N K) ^ 2 ≤ Bpole n N K wd Tb Mp Mp' Mres RR := by
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  set ε : ℝ := (n - 1) / (2 * (n + 1)) with hε
  have hε0 : 0 < ε := by rw [hε]; have : 0 < n - 1 := by linarith
                         positivity
  have hε1 : ε ≤ 1 := by rw [hε, div_le_one (by positivity)]; linarith
  have hκ0 : 0 ≤ kap n N := by
    unfold kap; rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hint : ∀ j : ℕ, N ≠ j := by
    intro j hj
    have h1 : |(j : ℝ) - K| ≤ 1 / 4 := by rw [← hj]; exact hτ
    have hjK : j = K := by
      by_contra hne
      rcases lt_or_gt_of_ne hne with h | h
      · have : (j : ℝ) + 1 ≤ K := by exact_mod_cast h
        have := (abs_le.mp h1).1
        linarith
      · have : (K : ℝ) + 1 ≤ j := by exact_mod_cast h
        have := (abs_le.mp h1).2
        linarith
    apply hNK; rw [hj, hjK]
  have hv' := hv
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst₁, hb₁, hd₁, hc₁⟩ := hv
  have hcone : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y) :=
    fun y hy => ⟨(hc₁ y hy).1, (hc₁ y hy).2, hg y hy⟩
  set aK : ℝ := echoA n N K with haKdef
  set R : ℝ := Rj n N (echoA n N) K with hRdef
  have haK : 2 * (N - K) * aK = R := echoA_spec n N hK hNK
  have hτ0 : N - K ≠ 0 := sub_ne_zero.2 hNK
  set c0 : ℝ := 2 * RR with hc0def
  set c1 : ℝ := RR / 2 * (1 + 4 * |N|) with hc1def
  have hc0 : 0 ≤ c0 := by positivity
  have hc1 : 0 ≤ c1 := by positivity
  set Φ : ℝ → ℝ := fun w => Pv K (echoA n N) w + theta R N K w with hΦ
  set Φ' : ℝ → ℝ := fun w => Pd K (echoA n N) w + theta' R N K w with hΦ'
  have hΦd : ∀ w ∈ Ioo 0 wd, HasDerivAt Φ (Φ' w) w := fun w hw => (Pv_deriv K (echoA n N) w).add (theta_deriv R N K hw.1)
  set Eph : ℝ → ℝ := fun w => (w * (w + 2) + kap n N * (w + Φ w) ^ 2) * Φ' w - 2 * N * ((1 + w) * Φ w - w) with hEph
  have hfacts : ∀ w ∈ Ioc 0 wd, 1 ≤ w ^ (-(1 / 2 : ℝ)) ∧ w * (w ^ (-(1 / 2 : ℝ))) ^ 2 = 1 ∧ 0 < w ^ (K - 1) ∧
      w ^ (K - 1) ≤ w ∧ w ^ K = w * w ^ (K - 1) ∧ w ^ (K + 1) = w ^ 2 * w ^ (K - 1) ∧
      |theta R N K w| ≤ c0 * (w * w ^ (K - 1)) * w ^ (-(1 / 2 : ℝ)) ∧
      |theta' R N K w| ≤ c1 * w ^ (K - 1) * w ^ (-(1 / 2 : ℝ)) ∧ w ^ (K - 1) * w ^ (-(1 / 2 : ℝ)) ≤ 1 := by
    intro w hw
    have hw0 : 0 < w := hw.1
    have hw1 : w ≤ 1 := hw.2.trans hwd1
    set s : ℝ := w ^ (-(1 / 2 : ℝ)) with hsdef
    have hs1 : 1 ≤ s := Real.one_le_rpow_of_pos_of_le_one_of_nonpos hw0 hw1 (by norm_num)
    have hws : w * s ^ 2 = 1 := by
      rw [hsdef, ← Real.rpow_natCast, ← Real.rpow_mul hw0.le]
      norm_num
      rw [Real.rpow_neg_one]; field_simp
    have ha0' : 0 < w ^ (K - 1) := pow_pos hw0 _
    have haw : w ^ (K - 1) ≤ w := by
      have := pow_le_pow_of_le_one hw0.le hw1 (show 1 ≤ K - 1 by omega)
      simpa using this
    have hwK : w ^ K = w * w ^ (K - 1) := by rw [← pow_succ']; congr 1; omega
    have hwK1 : w ^ (K + 1) = w ^ 2 * w ^ (K - 1) := by
      rw [pow_succ, hwK]; ring
    have hτ' : |N - K| ≤ 1 / 4 := hτ
    have hθ := theta_bound (R := R) hNK hτ' hw0 hw1
    have hθ' := theta'_bound (R := R) (by omega : 1 ≤ K) hNK hτ' hw0 hw1
    have hθ1 : |theta R N K w| ≤ c0 * (w * w ^ (K - 1)) * s := by
      rw [← hwK]
      calc |theta R N K w| ≤ 2 * |R| * w ^ K * s := hθ
        _ ≤ c0 * w ^ K * s := by
            rw [hc0def]; gcongr
    have hθ1' : |theta' R N K w| ≤ c1 * w ^ (K - 1) * s := by
      calc |theta' R N K w| ≤ |R| / 2 * (1 + 4 * |N|) * w ^ (K - 1) * s := hθ'
        _ ≤ c1 * w ^ (K - 1) * s := by rw [hc1def]; gcongr
    have has : w ^ (K - 1) * s ≤ 1 := by
      have hs2 : s ≤ s ^ 2 := by nlinarith
      have h1 : w * s ≤ 1 := by
        calc w * s ≤ w * s ^ 2 := mul_le_mul_of_nonneg_left hs2 hw0.le
          _ = 1 := hws
      calc w ^ (K - 1) * s ≤ w * s := mul_le_mul_of_nonneg_right haw (by linarith)
        _ ≤ 1 := h1
    exact ⟨hs1, hws, ha0', haw, hwK, hwK1, hθ1, hθ1', has⟩
  have hM5 : ∀ w ∈ Ioc 0 wd, |Eph w| ≤ M5 Mres (kap n N) Mp Mp' c0 c1 N * (w ^ 2 * w ^ (K - 1)) * w ^ (-(1 / 2 : ℝ)) := by
    intro w hw
    have hw0 : 0 < w := hw.1
    have hw1 : w ≤ 1 := hw.2.trans hwd1
    obtain ⟨hs1, hws, ha0', haw, hwK, hwK1, hθ1, hθ1', -⟩ := hfacts w hw
    obtain ⟨hPv, hPd⟩ := Pv_bound K (echoA n N) (echoA_zero n N) hw0 hw1
    have hres := Epoly_resid (n := n) (N := N) hK hN1.ne' (fun i hi => by
        have : (i : ℝ) < K - 1 / 4 := by
          have : (i : ℝ) + 1 ≤ K := by exact_mod_cast hi
          linarith
        have := (abs_le.mp hτ).1
        intro h; linarith) (echoA n N) (echoA_zero n N) rfl hw0 hw1
    have hres' : |(w * (w + 2) + kap n N * (w + Pv K (echoA n N) w) ^ 2) * Pd K (echoA n N) w -
        2 * N * ((1 + w) * Pv K (echoA n N) w - w) - R * (w * w ^ (K - 1))| ≤ Mres * (w ^ 2 * w ^ (K - 1)) := by
      rw [← hwK, ← hwK1]
      refine hres.trans ?_
      exact mul_le_mul_of_nonneg_right hMres (pow_pos hw0 _).le
    have hres0 : R * (w * w ^ (K - 1)) + 2 * w * theta' R N K w - 2 * N * theta R N K w = 0 := by
      rw [← hwK]; exact theta_resonance (by omega) hNK hw0
    have := EPhi_abstract (w := w) (a := w ^ (K - 1)) (s := w ^ (-(1 / 2 : ℝ))) (κ := kap n N) (N := N) (R := R) (Mp := Mp) (Mp' := Mp')
      (Mres := Mres) (c0 := c0) (c1 := c1) (P := Pv K (echoA n N) w) (P' := Pd K (echoA n N) w)
      (θ := theta R N K w) (θ' := theta' R N K w)
      (Eres := (w * (w + 2) + kap n N * (w + Pv K (echoA n N) w) ^ 2) * Pd K (echoA n N) w -
        2 * N * ((1 + w) * Pv K (echoA n N) w - w))
      hw0 hw1 ha0' haw hs1 hws hκ0 (le_trans (Finset.sum_nonneg fun _ _ => abs_nonneg _) hMres) hMp0 hc0 hc1
      (hPv.trans (mul_le_mul_of_nonneg_right hMp hw0.le)) (hPd.trans hMp') hθ1 hθ1' rfl hres' hres0
    exact this
  have hκ0' : 0 ≤ 2 * N / n - 1 := hκ0
  obtain ⟨hΨd, hΨe, hΨpos⟩ := plane_from_cone (κ := 2 * N / n - 1) (N := N) (b := yc n a x₁) (w2 := wd) hκ0' hwdb hd₁ hcone
  set M0 : ℝ := Mp + 2 * RR with hM0def
  set M' : ℝ := Mp' + c1 with hM'def
  set S : ℝ := 2 * Tb + 2 * M0 ^ 2 with hSdef
  set Lbd : ℝ := (N + 2 * N * kap n N * (1 + M0) ^ 2 + kap n N * M' * (2 * (1 + M0) + 1 / 2)) / 2 +
    (2 * N * kap n N + kap n N * M' / 2) / 2 * S with hLbd
  have hM0 : 0 ≤ M0 := by positivity
  have hM' : 0 ≤ M' := by
    have : 0 ≤ Mp' := le_trans (Finset.sum_nonneg fun i _ => by positivity) hMp'
    positivity
  have hS : 0 ≤ S := by positivity
  have hΦb : ∀ w ∈ Ioc 0 wd, |Φ w| ≤ M0 * w := by
    intro w hw
    have hw0 : 0 < w := hw.1
    have hw1 : w ≤ 1 := hw.2.trans hwd1
    obtain ⟨hs1, hws, ha0', haw, hwK, hwK1, hθ1, hθ1', has⟩ := hfacts w hw
    obtain ⟨hPv, hPd⟩ := Pv_bound K (echoA n N) (echoA_zero n N) hw0 hw1
    have h1 : |theta R N K w| ≤ c0 * w := by
      refine hθ1.trans ?_
      have : w * (w ^ (K - 1) * w ^ (-(1 / 2 : ℝ))) ≤ w * 1 := mul_le_mul_of_nonneg_left has hw0.le
      calc c0 * (w * w ^ (K - 1)) * w ^ (-(1 / 2 : ℝ)) = c0 * (w * (w ^ (K - 1) * w ^ (-(1 / 2 : ℝ)))) := by ring
        _ ≤ c0 * (w * 1) := mul_le_mul_of_nonneg_left this hc0
        _ = c0 * w := by ring
    calc |Φ w| ≤ |Pv K (echoA n N) w| + |theta R N K w| := abs_add_le _ _
      _ ≤ Mp * w + c0 * w := add_le_add (hPv.trans (mul_le_mul_of_nonneg_right hMp hw0.le)) h1
      _ = M0 * w := by rw [hM0def, hc0def]; ring
  have hΦ'b : ∀ w ∈ Ioc 0 wd, |Φ' w| ≤ M' := by
    intro w hw
    have hw0 : 0 < w := hw.1
    have hw1 : w ≤ 1 := hw.2.trans hwd1
    obtain ⟨hs1, hws, ha0', haw, hwK, hwK1, hθ1, hθ1', has⟩ := hfacts w hw
    obtain ⟨hPv, hPd⟩ := Pv_bound K (echoA n N) (echoA_zero n N) hw0 hw1
    have h1 : |theta' R N K w| ≤ c1 := by
      refine hθ1'.trans ?_
      calc c1 * w ^ (K - 1) * w ^ (-(1 / 2 : ℝ)) = c1 * (w ^ (K - 1) * w ^ (-(1 / 2 : ℝ))) := by ring
        _ ≤ c1 * 1 := mul_le_mul_of_nonneg_left has hc1
        _ = c1 := by ring
    calc |Φ' w| ≤ |Pd K (echoA n N) w| + |theta' R N K w| := abs_add_le _ _
      _ ≤ Mp' + c1 := add_le_add (hPd.trans hMp') h1
  have hHb : ∀ w ∈ Ioo 0 wd, |(2 * N * (1 + w) - (2 * N / n - 1) * (2 * (w + Φ w) + ((1 - χ (1 + w)) - Φ w)) * Φ' w) /
      (w * (w + 2) + (2 * N / n - 1) * ((w + Φ w) + ((1 - χ (1 + w)) - Φ w)) ^ 2) - N / w| ≤ Lbd * w ^ (ε - 1) := by
    intro w hw
    have hw0 : 0 < w := hw.1
    have hw1 : w ≤ 1 := hw.2.le.trans hwd1
    have hwm : w ∈ Ioc 0 wd := ⟨hw0, hw.2.le⟩
    have hu0 : |w + Φ w| ≤ (1 + M0) * w := by
      calc |w + Φ w| ≤ |w| + |Φ w| := abs_add_le _ _
        _ ≤ w + M0 * w := by rw [abs_of_pos hw0]; linarith [hΦb w hwm]
        _ = (1 + M0) * w := by ring
    have hz2 : ((1 - χ (1 + w)) - Φ w) ^ 2 ≤ S * w ^ (1 + ε) := by
      have h1 := hT w hwm
      have h2 : Φ w ^ 2 ≤ M0 ^ 2 * w ^ 2 := by
        rw [← sq_abs]
        calc |Φ w| ^ 2 ≤ (M0 * w) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) (hΦb w hwm) 2
          _ = M0 ^ 2 * w ^ 2 := by ring
      have hrp : w ^ (1 + ε) = w * w ^ ε := by rw [Real.rpow_add hw0, Real.rpow_one]
      have hwε : w ≤ w ^ ε := by
        have := Real.rpow_le_rpow_of_exponent_ge hw0 hw1 hε1
        simpa using this
      have hw2' : w ^ 2 ≤ w ^ (1 + ε) := by
        rw [hrp]
        calc w ^ 2 = w * w := by ring
          _ ≤ w * w ^ ε := mul_le_mul_of_nonneg_left hwε hw0.le
      have hsq : ((1 - χ (1 + w)) - Φ w) ^ 2 ≤ 2 * (1 - χ (1 + w)) ^ 2 + 2 * Φ w ^ 2 := by
        have := sq_nonneg ((1 - χ (1 + w)) + Φ w)
        linarith [this]
      have hq : M0 ^ 2 * w ^ 2 ≤ M0 ^ 2 * w ^ (1 + ε) := mul_le_mul_of_nonneg_left hw2' (sq_nonneg _)
      rw [hSdef]
      linarith [hsq, h1, h2, hq]
    have := pow_bound (κ := 2 * N / n - 1) (N := N) (M0 := M0) (M' := M') (w := w) (u0 := w + Φ w)
      (z := (1 - χ (1 + w)) - Φ w) (ψ0' := Φ' w) (ε := ε) (S := S) hκ0' hN0 hw0 hw1 hε1 hM0 hM' hS hu0 hz2 (hΦ'b w hwm)
    exact this
  -- the equation for q = (ψ_c − Φ)/w^N
  set ψc : ℝ → ℝ := fun w => 1 - χ (1 + w) with hψc
  set q : ℝ → ℝ := fun w => (ψc w - Φ w) / w ^ N with hq
  set hfun : ℝ → ℝ := fun w => (2 * N * (1 + w) - (2 * N / n - 1) * (2 * (w + Φ w) + ((1 - χ (1 + w)) - Φ w)) * Φ' w) /
      (w * (w + 2) + (2 * N / n - 1) * ((w + Φ w) + ((1 - χ (1 + w)) - Φ w)) ^ 2) - N / w with hhfun
  set ffun : ℝ → ℝ := fun w => -Eph w / ((w * (w + 2) + (2 * N / n - 1) * (w + ψc w) ^ 2) * w ^ N) with hffun
  have hqd : ∀ w ∈ Ioo 0 wd, HasDerivAt q (hfun w * q w + ffun w) w := by
    intro w hw
    have hw0 : 0 < w := hw.1
    have hD1 : 0 < w * (w + 2) + (2 * N / n - 1) * (w + ψc w) ^ 2 := by positivity
    have := rderiv_forced (κ := 2 * N / n - 1) (N := N) (w := w) (E := Eph w) (ψ0 := Φ) (ψ0' := Φ') (ψ := ψc)
      (ψ' := fun w => -fld (2 * N / n - 1) N (1 + w) (χ (1 + w))) hw0 (hΦd w hw) (by simp only [hEph, kap]; ring)
      (hΨd w hw) (hΨe w hw) hD1
    refine (this.congr_deriv ?_)
    simp only [hhfun, hffun, hq, hψc]
    ring
  have hfb : ∀ w ∈ Ioo 0 wd, |ffun w| ≤ M5 Mres (kap n N) Mp Mp' c0 c1 N / 2 * w ^ (-(3 / 4 : ℝ)) := by
    intro w hw
    have hw0 : 0 < w := hw.1
    have hwm : w ∈ Ioc 0 wd := ⟨hw0, hw.2.le⟩
    have hw1 : w ≤ 1 := hw.2.le.trans hwd1
    obtain ⟨hs1, hws, ha0', haw, hwK, hwK1, hθ1, hθ1', has⟩ := hfacts w hwm
    have hE := hM5 w hwm
    have hA : 0 < w ^ N := Real.rpow_pos_of_pos hw0 N
    have hD : 2 * w ≤ w * (w + 2) + (2 * N / n - 1) * (w + ψc w) ^ 2 := by
      have := mul_nonneg hκ0' (sq_nonneg (w + ψc w)); nlinarith
    have hτ1 : w ^ N * w ^ (-(N - K)) = w ^ K := by
      rw [← Real.rpow_add hw0, show N + -(N - K) = (K : ℝ) by ring, Real.rpow_natCast]
    have hwτ : w ^ (-(N - K)) ≤ w ^ (-(1 / 4 : ℝ)) :=
      Real.rpow_le_rpow_of_exponent_ge hw0 hw1 (by have := (abs_le.mp hτ).1; have := (abs_le.mp hτ).2; linarith)
    have hM50 : 0 ≤ M5 Mres (kap n N) Mp Mp' c0 c1 N := by
      have : 0 ≤ Mres := le_trans (Finset.sum_nonneg fun _ _ => abs_nonneg _) hMres
      unfold M5; positivity
    have hDpos : 0 < (w * (w + 2) + (2 * N / n - 1) * (w + ψc w) ^ 2) * w ^ N := by
      have : 0 < w * (w + 2) + (2 * N / n - 1) * (w + ψc w) ^ 2 := by positivity
      positivity
    simp only [hffun]
    rw [abs_div, abs_neg, abs_of_pos hDpos, div_le_iff₀ hDpos]
    have hs0 : 0 < w ^ (-(1 / 2 : ℝ)) := Real.rpow_pos_of_pos hw0 _
    have hEq : M5 Mres (kap n N) Mp Mp' c0 c1 N * (w ^ 2 * w ^ (K - 1)) * w ^ (-(1 / 2 : ℝ)) =
        M5 Mres (kap n N) Mp Mp' c0 c1 N * (w * (w ^ N * w ^ (-(N - K)))) * w ^ (-(1 / 2 : ℝ)) := by
      rw [hτ1, hwK]; ring
    have hrpow : w ^ (-(3 / 4 : ℝ)) = w ^ (-(1 / 2 : ℝ)) * w ^ (-(1 / 4 : ℝ)) := by
      rw [← Real.rpow_add hw0]; norm_num
    calc |Eph w| ≤ M5 Mres (kap n N) Mp Mp' c0 c1 N * (w ^ 2 * w ^ (K - 1)) * w ^ (-(1 / 2 : ℝ)) := hE
      _ = M5 Mres (kap n N) Mp Mp' c0 c1 N * (w * (w ^ N * w ^ (-(N - K)))) * w ^ (-(1 / 2 : ℝ)) := hEq
      _ ≤ M5 Mres (kap n N) Mp Mp' c0 c1 N * (w * (w ^ N * w ^ (-(1 / 4 : ℝ)))) * w ^ (-(1 / 2 : ℝ)) := by
          gcongr
      _ = (2 * w * w ^ N) * (M5 Mres (kap n N) Mp Mp' c0 c1 N / 2 * w ^ (-(3 / 4 : ℝ))) := by rw [hrpow]; ring
      _ ≤ ((w * (w + 2) + (2 * N / n - 1) * (w + ψc w) ^ 2) * w ^ N) *
            (M5 Mres (kap n N) Mp Mp' c0 c1 N / 2 * w ^ (-(3 / 4 : ℝ))) := by
          have : 0 ≤ M5 Mres (kap n N) Mp Mp' c0 c1 N / 2 * w ^ (-(3 / 4 : ℝ)) := by positivity
          exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right hD hA.le) this
      _ = _ := mul_comm _ _
  -- the bound for q at u = wd/2 and the forced bound
  set u : ℝ := wd / 2 with hu
  have hu0 : 0 < u := by positivity
  have hu1 : u ≤ 1 := by rw [hu]; linarith
  have huwd : u < wd := by rw [hu]; linarith
  have hqu : |q u| ≤ (1 + M0) * u ^ (-((K : ℝ) + 1 / 4)) := by
    have humem : u ∈ Ioc 0 wd := ⟨hu0, huwd.le⟩
    have hA : 0 < u ^ N := Real.rpow_pos_of_pos hu0 N
    have hψ1 : |ψc u| ≤ 1 := by
      have := hΨpos u ⟨hu0, huwd⟩
      have h2 : ψc u < 1 := by
        have := (hc₁ (1 + u) ⟨by linarith, by linarith⟩).1
        simp only [hψc]; linarith
      rw [abs_of_pos this]; exact h2.le
    have hΦu : |Φ u| ≤ M0 := by
      refine (hΦb u humem).trans ?_
      calc M0 * u ≤ M0 * 1 := mul_le_mul_of_nonneg_left hu1 hM0
        _ = M0 := mul_one _
    have hnum : |ψc u - Φ u| ≤ 1 + M0 := (abs_sub _ _).trans (by linarith)
    have hlow : u ^ ((K : ℝ) + 1 / 4) ≤ u ^ N :=
      Real.rpow_le_rpow_of_exponent_ge hu0 hu1 (by have := (abs_le.mp hτ).2; linarith)
    simp only [hq]
    rw [abs_div, abs_of_pos hA, Real.rpow_neg hu0.le, div_eq_mul_inv]
    refine mul_le_mul hnum ?_ (by positivity) (by linarith)
    exact inv_anti₀ (Real.rpow_pos_of_pos hu0 _) hlow
  have hforced := forced_bound (q := q) (h := hfun) (f := ffun) (v := wd) (L := Lbd)
    (M := M5 Mres (kap n N) Mp Mp' c0 c1 N / 2) (ε := ε) hε0 (by rw [hLbd]; positivity)
    (by
      have : 0 ≤ Mres := le_trans (Finset.sum_nonneg fun _ _ => abs_nonneg _) hMres
      unfold M5; positivity)
    hqd (fun w hw => hHb w hw) hfb u ⟨hu0, huwd⟩
  have hqsq : ∀ w ∈ Ioo 0 u, q w ^ 2 ≤ (1 + ((1 + M0) * u ^ (-((K : ℝ) + 1 / 4))) ^ 2) *
      Real.exp (2 * (Lbd / ε * u ^ ε) + 4 * (M5 Mres (kap n N) Mp Mp' c0 c1 N / 2) * u ^ (1 / 4 : ℝ)) := by
    intro w hw
    refine (hforced w hw).trans ?_
    have hqu2 : q u ^ 2 ≤ ((1 + M0) * u ^ (-((K : ℝ) + 1 / 4))) ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) hqu 2
    exact mul_le_mul_of_nonneg_right (by linarith) (Real.exp_pos _).le
  -- the limit of q at 0⁺ is C + a_K
  have hCc : Tendsto (rr n N χ) (𝓝[>] 0) (𝓝 (Cc n N)) := Cc_spec hn hNn hN1 hint a x₁ χ hv'
  obtain ⟨c, hc, hgap⟩ := exists_gap hN1 hint
  have hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j| := fun j _ => hgap j
  have hρ : 0 < slowRho n N c := slowRho_pos hc hN1
  set tl : ℝ → ℝ := fun w => (ev (ser (echoA n N)) w - Pv K (echoA n N) w - aK * w ^ K) / w ^ N with htl
  have htl0 : Tendsto tl (𝓝[>] 0) (𝓝 0) := by
    have hex : 0 < (K : ℝ) + 1 - N := by have := (abs_le.mp hτ).2; linarith
    have hlim : Tendsto (fun w : ℝ => (2 * slowB N / slowRho n N c ^ K) * w ^ ((K : ℝ) + 1 - N)) (𝓝[>] 0) (𝓝 0) := by
      have h := (Real.continuousAt_rpow_const 0 ((K : ℝ) + 1 - N) (Or.inr hex.le)).tendsto
      rw [Real.zero_rpow hex.ne'] at h
      have := (h.const_mul (2 * slowB N / slowRho n N c ^ K)).mono_left (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
      simpa using this
    refine squeeze_zero_norm' ?_ hlim
    filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < slowRho n N c / 2 by positivity)] with w hw
    have hw0 : 0 < w := hw.1
    have hb := tail_bound (n := n) (k := K) hc hN1 hden hw0 hw.2.le
    have hA : 0 < w ^ N := Real.rpow_pos_of_pos hw0 N
    rw [Real.norm_eq_abs, htl]
    simp only
    rw [abs_div, abs_of_pos hA, div_le_iff₀ hA]
    refine hb.trans (le_of_eq ?_)
    rw [mul_assoc, ← Real.rpow_add hw0, show (K : ℝ) + 1 - N + N = ((K + 1 : ℕ) : ℝ) by push_cast; ring,
      Real.rpow_natCast]
  have hqlim : Tendsto q (𝓝[>] 0) (𝓝 (Cc n N + aK)) := by
    have := (hCc.add htl0).add_const aK
    rw [add_zero] at this
    refine this.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with w hw
    have hw0 : 0 < w := hw
    have hA : 0 < w ^ N := Real.rpow_pos_of_pos hw0 N
    have hθ : theta R N K w = aK * (w ^ K - w ^ N) := by
      unfold theta
      have : R / (2 * (N - K)) = aK := by rw [← haK]; field_simp
      rw [this]
    simp only [hq, htl, rr, hΦ, hψc, hθ]
    field_simp
    ring
  have hfin : (Cc n N + aK) ^ 2 ≤ (1 + ((1 + M0) * u ^ (-((K : ℝ) + 1 / 4))) ^ 2) *
      Real.exp (2 * (Lbd / ε * u ^ ε) + 4 * (M5 Mres (kap n N) Mp Mp' c0 c1 N / 2) * u ^ (1 / 4 : ℝ)) := by
    refine le_of_tendsto ((hqlim.pow 2)) ?_
    filter_upwards [Ioo_mem_nhdsGT hu0] with w hw
    exact hqsq w hw
  unfold Bpole
  exact hfin


theorem coeff_trunc_high {n N : ℝ} {K j : ℕ} (hKj : K ≤ j) (hj : 2 ≤ j) (a : ℕ → ℝ) (ha0 : a 0 = 0) :
    coeff j (Eser n N (trunc' K a)) = Rj n N (trunc' K a) j := by
  have hb0 : trunc' K a 0 = 0 := by simp [trunc', ha0]
  obtain ⟨-, -, hg⟩ := coeff_ser (n := n) (N := N) hb0
  rw [hg j hj]
  have e1 : trunc' K a j = 0 := by simp [trunc', show ¬ j < K by omega]
  unfold Rj
  rw [e1]; ring

/-- The constants of the pole (sums of |a_i|, of i |a_i|, of the residual's coefficients, and R_K) are continuous in N at K. -/
theorem pole_consts_cont {n : ℝ} {K : ℕ} (hK : 2 ≤ K) :
    ContinuousAt (fun N => ∑ i ∈ Finset.range K, |echoA n N i|) (K : ℝ) ∧
    ContinuousAt (fun N => ∑ i ∈ Finset.range K, |echoA n N i| * i) (K : ℝ) ∧
    ContinuousAt (fun N => ∑ j ∈ Finset.Ico (K + 1) (3 * K), |coeff j (Eser n N (trunc' K (echoA n N)))|) (K : ℝ) ∧
    ContinuousAt (fun N => Rj n N (echoA n N) K) (K : ℝ) := by
  have hK1 : (1 : ℝ) < K := by have : (2 : ℝ) ≤ K := by exact_mod_cast hK
                               linarith
  have hecA : ∀ i < K, ContinuousAt (fun N => echoA n N i) (K : ℝ) := fun i hi =>
    echoA_cont_le hK1 i (fun i' h2 h3 h => by
      have : K = i' := by exact_mod_cast h
      omega)
  have cfs : ∀ (s : Finset ℕ) (f : ℕ → ℝ → ℝ), (∀ i ∈ s, ContinuousAt (f i) (K : ℝ)) →
      ContinuousAt (fun y => ∑ i ∈ s, f i y) (K : ℝ) := fun s f h => tendsto_finsetSum s h
  have htr : ∀ i, ContinuousAt (fun N => trunc' K (echoA n N) i) (K : ℝ) := by
    intro i
    by_cases hi : i < K
    · simpa [trunc', hi] using hecA i hi
    · have : (fun N => trunc' K (echoA n N) i) = fun _ => 0 := by funext N; simp [trunc', hi]
      rw [this]; exact continuousAt_const
  refine ⟨cfs _ _ fun i hi => (hecA i (Finset.mem_range.1 hi)).abs,
    cfs _ _ fun i hi => (hecA i (Finset.mem_range.1 hi)).abs.mul continuousAt_const, ?_,
    DSS.EchoFreeSlowCont.Rj_cont (a := fun i N => echoA n N i) (by omega) (fun i hi => hecA i hi)⟩
  have e : (fun N => ∑ j ∈ Finset.Ico (K + 1) (3 * K), |coeff j (Eser n N (trunc' K (echoA n N)))|) =
      fun N => ∑ j ∈ Finset.Ico (K + 1) (3 * K), |Rj n N (fun i => trunc' K (echoA n N) i) j| := by
    funext N
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [Finset.mem_Ico] at hj
    rw [coeff_trunc_high (by omega) (by omega) (echoA n N) (echoA_zero n N)]
  rw [e]
  refine cfs _ _ fun j hj => ?_
  rw [Finset.mem_Ico] at hj
  exact (DSS.EchoFreeSlowCont.Rj_cont (a := fun i N => trunc' K (echoA n N) i) (by omega) (fun i _ => htr i)).abs

theorem Bpole_cont {n N₀ : ℝ} {K : ℕ} {wd Tb Mp Mp' Mres RR : ℝ} :
    ContinuousAt (fun N => Bpole n N K wd Tb Mp Mp' Mres RR) N₀ := by
  unfold Bpole M5 kap
  fun_prop


/-- **|C(N) + a_K(N)| is bounded near a whole K ≥ 2.** (a_K = R_K(N)/(2 (N − K)) is the coefficient of w^K of the slow series; the
reference curve P + a_K (w^K − w^N) is regular at N = K and the center's curve is within a bounded multiple of w^N of it.) -/
theorem pole_bound_at {n : ℝ} {K : ℕ} (hn : 1 < n) (hK : 2 ≤ K) (hKn : n / 2 < K) :
    ∃ M δ : ℝ, 0 < δ ∧ ∀ N : ℝ, N ≠ K → |N - K| < δ → |Cc n N + echoA n N K| ≤ M := by
  have hK2 : (2 : ℝ) ≤ K := by exact_mod_cast hK
  have hK0 : (0 : ℝ) < K := by linarith
  have hn0 : 0 < n := by linarith
  set ε : ℝ := (n - 1) / (2 * (n + 1)) with hε
  have hε0 : 0 < ε := by rw [hε]; have : 0 < n - 1 := by linarith
                         positivity
  obtain ⟨hA0, h2A0, hNA0, -⟩ := aof_spec hn hKn
  obtain ⟨δc, x₁, hδc, hx₁, hst, hycont, hchicont⟩ := DSS.EchoFreeCont.center_start_unif hn hA0
  have haofc : ContinuousAt (aof n) (K : ℝ) := aof_cont hn hKn
  have hY : ContinuousAt (fun N => yc n (aof n N) x₁) (K : ℝ) := hycont.comp haofc
  have hY0 : 1 < yc n (aof n K) x₁ := by
    obtain ⟨-, -, hst'⟩ := hst (aof n K) (by simpa using hδc)
    obtain ⟨hxc, -⟩ := hst' x₁ ⟨hx₁, le_rfl⟩
    unfold yc; rw [lt_div_iff₀ hx₁]; linarith
  set Ymin : ℝ := (1 + yc n (aof n K) x₁) / 2 with hYmin
  have hYminlt : Ymin < yc n (aof n K) x₁ := by rw [hYmin]; linarith
  have hYmin1 : 1 < Ymin := by rw [hYmin]; linarith
  obtain ⟨cMp, cMp', cMres, cR⟩ := pole_consts_cont (n := n) hK
  set Mp : ℝ := (∑ i ∈ Finset.range K, |echoA n K i|) + 1 with hMp
  set Mp' : ℝ := (∑ i ∈ Finset.range K, |echoA n K i| * i) + 1 with hMp'
  set Mres : ℝ := (∑ j ∈ Finset.Ico (K + 1) (3 * K), |coeff j (Eser n K (trunc' K (echoA n K)))|) + 1 with hMres
  set RR : ℝ := |Rj n K (echoA n K) K| + 1 with hRR
  have hMp0 : 0 ≤ Mp := by positivity
  have hRR0 : 0 ≤ RR := by positivity
  set κhi : ℝ := 2 * (2 * (K : ℝ)) / n - 1 with hκhi
  obtain ⟨wd0, hwd0, hwd01, hsm⟩ := exists_small (n := n) (N := (K : ℝ) / 2) (κ := κhi) hn (by positivity)
  set wd : ℝ := min wd0 (Ymin - 1) with hwd
  have hwd_pos : 0 < wd := lt_min hwd0 (by linarith)
  have hwd1 : wd ≤ 1 := (min_le_left _ _).trans hwd01
  have hwd_Y : wd ≤ Ymin - 1 := min_le_right _ _
  set Yc : ℝ := 4 * n * (n + 1) / ((2 * n + 1) * (n - 1)) with hYc
  set Tb : ℝ := max (2 / wd ^ ε) (Yc ^ 2) with hTb
  have hTb0 : 0 ≤ Tb := le_trans (by positivity) (le_max_left _ _)
  set Bbar : ℝ := Bpole n K K wd Tb Mp Mp' Mres RR + 1 with hBbar
  have hgood : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), n / 2 < N ∧ (K : ℝ) / 2 < N ∧ N < 2 * K ∧ |aof n N - aof n K| < δc ∧
      Ymin < yc n (aof n N) x₁ ∧ |N - K| < 1 / 4 ∧
      ∑ i ∈ Finset.range K, |echoA n N i| ≤ Mp ∧ ∑ i ∈ Finset.range K, |echoA n N i| * i ≤ Mp' ∧
      ∑ j ∈ Finset.Ico (K + 1) (3 * K), |coeff j (Eser n N (trunc' K (echoA n N)))| ≤ Mres ∧
      |Rj n N (echoA n N) K| ≤ RR ∧ Bpole n N K wd Tb Mp Mp' Mres RR ≤ Bbar := by
    have e1 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), n / 2 < N := lt_mem_nhds hKn
    have e2 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), (K : ℝ) / 2 < N := lt_mem_nhds (by linarith)
    have e3 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), N < 2 * K := gt_mem_nhds (by linarith)
    have e4 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), |aof n N - aof n K| < δc :=
      (haofc.sub continuousAt_const).abs.eventually (gt_mem_nhds (by simpa using hδc))
    have e5 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), Ymin < yc n (aof n N) x₁ := hY.eventually (lt_mem_nhds hYminlt)
    have e6 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), |N - K| < 1 / 4 :=
      ((continuousAt_id.sub continuousAt_const).abs).eventually (gt_mem_nhds (by simp))
    have e7 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), ∑ i ∈ Finset.range K, |echoA n N i| ≤ Mp :=
      (cMp.eventually (gt_mem_nhds (by rw [hMp]; linarith))).mono fun N h => h.le
    have e8 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), ∑ i ∈ Finset.range K, |echoA n N i| * i ≤ Mp' :=
      (cMp'.eventually (gt_mem_nhds (by rw [hMp']; linarith))).mono fun N h => h.le
    have e9 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), ∑ j ∈ Finset.Ico (K + 1) (3 * K), |coeff j (Eser n N (trunc' K (echoA n N)))| ≤ Mres :=
      (cMres.eventually (gt_mem_nhds (by rw [hMres]; linarith))).mono fun N h => h.le
    have e10 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), |Rj n N (echoA n N) K| ≤ RR :=
      ((cR.abs).eventually (gt_mem_nhds (by rw [hRR]; linarith))).mono fun N h => h.le
    have e11 : ∀ᶠ N : ℝ in 𝓝 (K : ℝ), Bpole n N K wd Tb Mp Mp' Mres RR ≤ Bbar :=
      ((Bpole_cont (n := n) (N₀ := (K : ℝ)) (K := K) (wd := wd) (Tb := Tb) (Mp := Mp) (Mp' := Mp') (Mres := Mres) (RR := RR)).eventually
        (gt_mem_nhds (by rw [hBbar]; linarith))).mono fun N h => h.le
    exact e1.and (e2.and (e3.and (e4.and (e5.and (e6.and (e7.and (e8.and (e9.and (e10.and e11)))))))))
  have hex : ∀ N : ℝ, (n / 2 < N ∧ |aof n N - aof n K| < δc) → ∃ χ : ℝ → ℝ,
      ValidCenter n N (aof n N) x₁ χ ∧ ∀ y ∈ Ioc 1 (yc n (aof n N) x₁), 0 < gg y (χ y) := by
    intro N ⟨hNn, hNδ⟩
    obtain ⟨hapos, hρ, hst'⟩ := hst (aof n N) hNδ
    obtain ⟨-, h2a, -, -⟩ := aof_spec hn hNn
    exact valid_of_start hn hNn hapos h2a hx₁ hρ hst'
  choose! χ hχ using hex
  obtain ⟨δ', hδ', hall⟩ := Metric.eventually_nhds_iff.mp hgood
  refine ⟨Real.sqrt Bbar, δ', hδ', fun N hNK hNδ => ?_⟩
  have hNdist : dist N (K : ℝ) < δ' := by rw [Real.dist_eq]; exact hNδ
  obtain ⟨hNn, hNlo, hNhi, hNa, hNY, hN14, hs1, hs2, hs3, hs4, hs5⟩ := hall hNdist
  have hN1 : 1 < N := by linarith
  obtain ⟨hv, hg⟩ := hχ N ⟨hNn, hNa⟩
  have hv' := hv
  obtain ⟨-, -, -, -, -, -, hd, hc⟩ := hv
  have hT : ∀ w ∈ Ioc 0 wd, (1 - χ N (1 + w)) ^ 2 ≤ Tb * w ^ (1 + ε) := fun w hw =>
    decay_unif (n := n) (Nlo := (K : ℝ) / 2) (Nhi := 2 * K) (wd0 := wd0) (b := yc n (aof n N) x₁) hn
      hNlo.le hNhi.le hNn hsm hwd_pos (min_le_left _ _) hwd1 (by linarith) hd
      (fun y hy => ⟨(hc y hy).1, (hc y hy).2, hg y hy⟩) w hw
  have hone := pole_one (n := n) (N := N) (K := K) (a := aof n N) (x₁ := x₁) (wd := wd) (Tb := Tb) (Mp := Mp)
    (Mp' := Mp') (Mres := Mres) (RR := RR) (χ := χ N) hn hK hNK hN14.le hNn hN1 hv' hg hwd_pos hwd1 (by linarith) hT hs1 hs2 hs3 hs4 hMp0 hRR0 hTb0
  exact Real.abs_le_sqrt (hone.trans hs5)


/-- **The pole of the center's constant at a whole K ≥ 2.** C(N) (N − K) → −R_K/2 as N → K (N ≠ K), R_K = `Rk n K`. -/
theorem pole_limit {n : ℝ} (hn : 1 < n) (h4 : n < 4) {K : ℕ} (hK : 2 ≤ K) :
    Tendsto (fun N => Cc n N * (N - K)) (𝓝[≠] (K : ℝ)) (𝓝 (-(DSS.EchoFreeZero.Rk n K) / 2)) := by
  have hK2 : (2 : ℝ) ≤ K := by exact_mod_cast hK
  have hKn : n / 2 < K := by linarith
  obtain ⟨M, δ, hδ, hM⟩ := pole_bound_at hn hK hKn
  obtain ⟨-, -, -, cR⟩ := pole_consts_cont (n := n) hK
  have hR : Tendsto (fun N => Rj n N (echoA n N) K) (𝓝[≠] (K : ℝ)) (𝓝 (DSS.EchoFreeZero.Rk n K)) :=
    cR.tendsto.mono_left nhdsWithin_le_nhds
  have hsq : Tendsto (fun N => Cc n N * (N - K) + Rj n N (echoA n N) K / 2) (𝓝[≠] (K : ℝ)) (𝓝 0) := by
    have hlin : Tendsto (fun N : ℝ => |M| * |N - K|) (𝓝[≠] (K : ℝ)) (𝓝 0) := by
      have h : ContinuousAt (fun N : ℝ => |M| * |N - K|) (K : ℝ) :=
        continuousAt_const.mul (continuousAt_id.sub continuousAt_const).abs
      have h0 : |M| * |(K : ℝ) - K| = 0 := by simp
      have := h.tendsto.mono_left (nhdsWithin_le_nhds (s := ({(K : ℝ)}ᶜ : Set ℝ)))
      rw [h0] at this
      exact this
    refine squeeze_zero_norm' ?_ hlin
    filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds (Metric.ball_mem_nhds (K : ℝ) hδ)] with N hNK hNball
    have hNK' : N ≠ K := hNK
    have hb := hM N hNK' (by simpa [Metric.mem_ball, Real.dist_eq] using hNball)
    have haK : 2 * (N - K) * echoA n N K = Rj n N (echoA n N) K := echoA_spec n N hK hNK'
    have e : Cc n N * (N - K) + Rj n N (echoA n N) K / 2 = (N - K) * (Cc n N + echoA n N K) := by
      rw [← haK]; ring
    rw [Real.norm_eq_abs, e, abs_mul]
    calc |N - K| * |Cc n N + echoA n N K| ≤ |N - K| * M := mul_le_mul_of_nonneg_left hb (abs_nonneg _)
      _ ≤ |N - K| * |M| := mul_le_mul_of_nonneg_left (le_abs_self M) (abs_nonneg _)
      _ = |M| * |N - K| := mul_comm _ _
  have h2 := hsq.sub (hR.div_const 2)
  have h3 : (fun N => Cc n N * (N - K) + Rj n N (echoA n N) K / 2 - Rj n N (echoA n N) K / 2) =
      fun N => Cc n N * (N - K) := by funext N; ring
  have h4 : (0 : ℝ) - DSS.EchoFreeZero.Rk n K / 2 = -(DSS.EchoFreeZero.Rk n K) / 2 := by ring
  rw [h3, h4] at h2
  exact h2

/-- **`NormalFormData` for the center's constant** (row 57's hypothesis, now a theorem): for 1 < n < 4 and k₀ ≥ 2, C = `Cc n` is
continuous on every (k, k + 1) with k ≥ k₀, and near k it has step 3's form C(N) = ξ₀^(−N) η(N) − ρ(N) ξ₀^(k−N)/(2 (k − N)) with
ξ₀ = 1, η = 0, ρ(N) = 2 (N − k) C(N) (N ≠ k), ρ(k) = −R_k, continuous at k by `pole_limit`. -/
theorem normalFormData_Cc {n : ℝ} (hn : 1 < n) (h4 : n < 4) {k₀ : ℕ} (hk₀ : 2 ≤ k₀) :
    DSS.EchoFreeZero.NormalFormData n (Cc n) k₀ := by
  refine ⟨fun k hk => Cc_continuousOn_gap hn h4 (by omega), fun k hk => ?_⟩
  have hpole := pole_limit hn h4 (K := k) (by omega)
  refine ⟨1, 0, fun _ => 0, fun N => if N = k then -(DSS.EchoFreeZero.Rk n k) else 2 * (N - k) * Cc n N, one_pos, ?_, ?_,
    Filter.Eventually.of_forall fun _ => by simp, ?_⟩
  · rw [continuousAt_iff_punctured_nhds]
    have hq : (if (k : ℝ) = k then -(DSS.EchoFreeZero.Rk n k) else 2 * ((k : ℝ) - k) * Cc n k) =
        -(DSS.EchoFreeZero.Rk n k) := by simp
    rw [hq]
    have : Tendsto (fun N : ℝ => 2 * (N - k) * Cc n N) (𝓝[≠] (k : ℝ)) (𝓝 (-(DSS.EchoFreeZero.Rk n k))) := by
      have h := hpole.const_mul 2
      have e : (fun N : ℝ => 2 * (Cc n N * (N - k))) = fun N : ℝ => 2 * (N - k) * Cc n N := by funext N; ring
      have e2 : 2 * (-(DSS.EchoFreeZero.Rk n k) / 2) = -(DSS.EchoFreeZero.Rk n k) := by ring
      rw [e, e2] at h
      exact h
    refine this.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with N hN
    have : N ≠ k := hN
    simp [this]
  · simp
  · filter_upwards [self_mem_nhdsWithin] with N hN
    have hNk : N ≠ k := hN
    have hτ : (k : ℝ) - N ≠ 0 := sub_ne_zero.2 (Ne.symm hNk)
    simp only [hNk, ↓reduceIte, Real.one_rpow, mul_zero, zero_sub, mul_one]
    field_simp
    ring

/-- **Theorem 1 (b) for the center's constant, no hypothesis left:** for every real n with 1 < n < 4 and k₀ > 1, k₀ > 2/(4 − n),
the constant C(N) = `Cc n N` of the center's curve at the node has a zero in every (k, k + 1), k ≥ k₀: infinitely many N,
strictly increasing and unbounded. -/
theorem echoFree_zeros_center {n : ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀) (hk : 2 / (4 - n) < k₀) :
    ∃ N : ℕ → ℝ, StrictMono N ∧ Tendsto N atTop atTop ∧
      ∀ j : ℕ, Cc n (N j) = 0 ∧ ((k₀ + j : ℕ) : ℝ) < N j ∧ N j < ((k₀ + j : ℕ) : ℝ) + 1 :=
  DSS.EchoFreeZero.echoFree_zeros h1 h4 hk1 hk (normalFormData_Cc h1 h4 (by omega))


end

end DSS.EchoFreeUnif
