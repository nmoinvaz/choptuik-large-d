import DSS.NKSmoothFin
import Mathlib.Analysis.Calculus.ContDiff.Bounds

/-!
# Smoothness in `(u, θ)` together (proof/A_all.md §2, §6; proof/FORMAL.md row 73; #1329)

From `Σ |f_{jμ}| s^j (1+|μ|)^k < ∞` for every `k` (`WFin s k f`, `NKSmoothFin.lean`) the real function of two variables
`(u, θ) ↦ Σ f_{jμ} u^j e^{iμθ}` is `C^∞` on `|u| < s`: `contDiffOn_series`.

The proof avoids derivatives of `u^j`: the series is `L_u (g_θ)` with `g_θ = Σ f_{jμ} e^{iμθ} δ_{jμ} ∈ 𝒜_s` (a `C^∞` curve in
`θ`, the terms have derivatives `|f||μ|^n s^j`) and `L_u = Σ_j u^j λ_j` where `λ_j(g) = Σ_μ g_{jμ}` is a functional of norm
`≤ s^{-j}`: a power series in `u` with values in the dual, of radius `≥ s`, hence analytic.

* `contDiffOn_series`: for `f` with `WFin s k f` for every `k`: `ContDiffOn ℝ ⊤ (fun q : ℝ × ℝ => evT (q.1 : ℂ) q.2 f) {q | |q.1| < s}`.
* `contDiffOn_series_re`, `contDiffOn_series_im`: the real and imaginary parts.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Filter Topology UniformSpace Metric

local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

section Lam

variable {s : ℝ} [Fact (0 < s)]

theorem wt_s_apply (j : ℕ) (μ : ℤ) : wt s 0 (j, μ) = s ^ j := by simp [wt_apply]

theorem summable_mu (g : S s) (j : ℕ) : Summable fun μ : ℤ => ‖Alg.coef (j, μ) g‖ := by
  have hs : 0 < s := Fact.out
  have h : Summable fun μ : ℤ => ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) :=
    (Alg.summable_coef g).comp_injective (f := fun p => ‖Alg.coef p g‖ * wt s 0 p) (i := fun μ : ℤ => ((j, μ) : Idx))
      (fun a b hab => by simpa using hab)
  have h2 := h.mul_left ((s ^ j)⁻¹)
  refine h2.congr fun μ => ?_
  rw [wt_s_apply]
  field_simp

theorem tsum_mu_norm_le (g : S s) (j : ℕ) : s ^ j * ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ ≤ ‖g‖ := by
  have h : Summable fun μ : ℤ => ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) :=
    (Alg.summable_coef g).comp_injective (f := fun p => ‖Alg.coef p g‖ * wt s 0 p) (i := fun μ : ℤ => ((j, μ) : Idx))
      (fun a b hab => by simpa using hab)
  have h2 : ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) ≤ ∑' p : Idx, ‖Alg.coef p g‖ * wt s 0 p :=
    tsum_comp_le_tsum_of_inj (f := fun p => ‖Alg.coef p g‖ * wt s 0 p) (Alg.summable_coef g)
      (fun p => mul_nonneg (norm_nonneg _) (Weight.pos (w := wt s 0) p).le)
      (i := fun μ : ℤ => ((j, μ) : Idx)) (fun a b hab => by simpa using hab)
  have h3 : ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ * wt s 0 (j, μ) = s ^ j * ∑' μ : ℤ, ‖Alg.coef (j, μ) g‖ := by
    rw [← tsum_mul_left]
    refine tsum_congr fun μ => ?_
    rw [wt_s_apply]; ring
  rw [← h3]
  exact h2.trans (Alg.tsum_le_norm g)

/-- `λ_j(g) = Σ_μ g_{jμ}`, a functional of norm at most `s^{-j}`. -/
noncomputable def lamR (j : ℕ) : S s →L[ℝ] ℂ :=
  LinearMap.mkContinuous
    { toFun := fun g => ∑' μ : ℤ, Alg.coef (j, μ) g
      map_add' := fun g h => by
        simp only [map_add]
        exact Summable.tsum_add (Summable.of_norm (summable_mu g j)) (Summable.of_norm (summable_mu h j))
      map_smul' := fun r g => by
        simp only [RingHom.id_apply]
        rw [← tsum_const_smul'']
        refine tsum_congr fun μ => ?_
        have hc : Alg.coef (j, μ) (r • g) = (r : ℂ) * Alg.coef (j, μ) g := by
          rw [← Complex.coe_smul, map_smul, smul_eq_mul]
        rw [hc, Complex.real_smul] }
    ((s ^ j)⁻¹) (fun g => by
      have hs : 0 < s ^ j := pow_pos Fact.out _
      show ‖∑' μ : ℤ, Alg.coef (j, μ) g‖ ≤ (s ^ j)⁻¹ * ‖g‖
      refine (norm_tsum_le_tsum_norm (summable_mu g j)).trans ?_
      rw [← div_eq_inv_mul, le_div_iff₀ hs]
      linarith [tsum_mu_norm_le g j])

theorem lamR_apply (j : ℕ) (g : S s) : lamR j g = ∑' μ : ℤ, Alg.coef (j, μ) g := rfl

theorem norm_lamR_le (j : ℕ) : ‖(lamR j : S s →L[ℝ] ℂ)‖ ≤ (s ^ j)⁻¹ :=
  LinearMap.mkContinuous_norm_le _ (inv_nonneg.2 (pow_nonneg (Fact.out : 0 < s).le _)) _

end Lam

section Generic

variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [CompleteSpace F]

/-- **A vector power series with `‖c_n‖ s^n ≤ 1` is `C^∞` on `|u| < s`**, and its terms are summable there. -/
theorem contDiffOn_powerSeries {s : ℝ} (hs : 0 < s) (c : ℕ → F) (hc : ∀ n, ‖c n‖ * s ^ n ≤ 1) :
    ContDiffOn ℝ C∞ (fun u : ℝ => ∑' n, u ^ n • c n) (ball (0 : ℝ) s) ∧
      ∀ u ∈ ball (0 : ℝ) s, Summable fun n : ℕ => ‖u ^ n • c n‖ := by
  let p : FormalMultilinearSeries ℝ ℝ F := fun n => ContinuousMultilinearMap.mkPiRing ℝ (Fin n) (c n)
  have hnorm : ∀ n, ‖p n‖ = ‖c n‖ := fun n => ContinuousMultilinearMap.norm_mkPiRing (c n)
  have hrad : ENNReal.ofReal s ≤ p.radius := by
    have h := p.le_radius_of_bound 1 (r := s.toNNReal) (fun n => by
      rw [hnorm, Real.coe_toNNReal _ hs.le]
      exact hc n)
    simpa [ENNReal.ofReal] using h
  have hpos : 0 < p.radius := lt_of_lt_of_le (ENNReal.ofReal_pos.2 hs) hrad
  have hp := p.hasFPowerSeriesOnBall hpos
  have hmem : ∀ u ∈ ball (0 : ℝ) s, u ∈ Metric.eball (0 : ℝ) p.radius := fun u hu => by
    refine Metric.eball_subset_eball hrad ?_
    rw [Metric.mem_eball, edist_dist, Real.dist_eq, sub_zero]
    rw [mem_ball_zero_iff] at hu
    exact (ENNReal.ofReal_lt_ofReal_iff hs).2 hu
  have hsum : ∀ u : ℝ, p.sum u = ∑' n, u ^ n • c n := fun u => by
    unfold FormalMultilinearSeries.sum
    refine tsum_congr fun n => ?_
    simp [p, ContinuousMultilinearMap.mkPiRing_apply, Finset.prod_const]
  refine ⟨?_, fun u hu => ?_⟩
  · have : (fun u : ℝ => ∑' n, u ^ n • c n) = p.sum := funext fun u => (hsum u).symm
    rw [this]
    intro u hu
    exact ((hp.analyticAt_of_mem (hmem u hu)).contDiffAt).contDiffWithinAt
  · have := p.summable_norm_apply (hmem u hu)
    refine this.congr fun n => ?_
    simp [p, ContinuousMultilinearMap.mkPiRing_apply, Finset.prod_const]

end Generic

section Eval

variable {s : ℝ} [Fact (0 < s)]

theorem norm_lamR_mul_le (n : ℕ) : ‖(lamR n : S s →L[ℝ] ℂ)‖ * s ^ n ≤ 1 := by
  have hs : 0 < s := Fact.out
  calc ‖(lamR n : S s →L[ℝ] ℂ)‖ * s ^ n ≤ (s ^ n)⁻¹ * s ^ n := mul_le_mul_of_nonneg_right (norm_lamR_le n) (pow_nonneg hs.le _)
    _ = 1 := inv_mul_cancel₀ (pow_pos hs _).ne'

theorem contDiffOn_dual :
    ContDiffOn ℝ C∞ (fun u : ℝ => ∑' n, u ^ n • (lamR n : S s →L[ℝ] ℂ)) (ball (0 : ℝ) s) :=
  (contDiffOn_powerSeries Fact.out _ norm_lamR_mul_le).1

/-- **`Σ_j u^j λ_j` evaluates the series**: `(Σ_n u^n λ_n)(g) = Σ_p g_p u^j` for `|u| < s`. -/
theorem dual_series_apply {u : ℝ} (hu : u ∈ ball (0 : ℝ) s) (g : S s) :
    (∑' n, u ^ n • (lamR n : S s →L[ℝ] ℂ)) g = ∑' p : Idx, Alg.coef p g * (u : ℂ) ^ p.1 := by
  have hs : 0 < s := Fact.out
  have hsn := (contDiffOn_powerSeries (F := S s →L[ℝ] ℂ) hs (fun n => (lamR n : S s →L[ℝ] ℂ)) norm_lamR_mul_le).2 u hu
  have hsum : Summable fun n : ℕ => u ^ n • (lamR n : S s →L[ℝ] ℂ) := Summable.of_norm hsn
  have hu' : |u| < s := by rwa [mem_ball_zero_iff, Real.norm_eq_abs] at hu
  have h1 : (∑' n, u ^ n • (lamR n : S s →L[ℝ] ℂ)) g = ∑' n, (u ^ n • (lamR n : S s →L[ℝ] ℂ)) g :=
    ((ContinuousLinearMap.apply ℝ ℂ g).map_tsum hsum)
  rw [h1]
  have hf : Summable fun p : Idx => Alg.coef p g * (u : ℂ) ^ p.1 :=
    Summable.of_norm_bounded (Alg.summable_coef g) fun p => by
      rw [norm_mul, norm_pow, Complex.norm_real, Real.norm_eq_abs, wt_apply, pow_zero, mul_one]
      exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (abs_nonneg _) hu'.le _) (norm_nonneg _)
  have h2 : ∑' p : Idx, Alg.coef p g * (u : ℂ) ^ p.1 = ∑' n : ℕ, ∑' μ : ℤ, Alg.coef (n, μ) g * (u : ℂ) ^ n :=
    by
      have hfib : ∀ n : ℕ, Summable fun μ : ℤ => Alg.coef (n, μ) g * (u : ℂ) ^ n := fun n =>
        (Summable.of_norm (summable_mu g n)).mul_right _
      exact Summable.tsum_prod' (f := fun p : ℕ × ℤ => Alg.coef p g * (u : ℂ) ^ p.1) hf hfib
  rw [h2]
  refine tsum_congr fun n => ?_
  rw [tsum_mul_right, smul_apply, lamR_apply, Complex.real_smul]
  push_cast
  ring

end Eval

section Curve

variable {s : ℝ} [Fact (0 < s)]

/-- The unit vector `u^j e^{iμθ}` of `𝒜_s`. -/
noncomputable def delta (p : Idx) : S s := ((Fin1.single p 1 : Fin1 (wt s 0)) : S s)

theorem norm_delta (p : Idx) : ‖(delta p : S s)‖ = s ^ p.1 := by
  unfold delta
  rw [Alg.norm_ofFin, Fin1.norm_single]
  simp [wt_apply]

theorem coef_delta (p q : Idx) : Alg.coef q (delta p : S s) = if p = q then 1 else 0 := by
  unfold delta
  rw [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]

/-- The `θ`-dependent coefficient family `a_p e^{iμθ}`. -/
noncomputable def rotC (a : Idx → ℂ) (θ : ℝ) (p : Idx) : ℂ := a p * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))

theorem norm_rotC (a : Idx → ℂ) (θ : ℝ) (p : Idx) : ‖rotC a θ p‖ = ‖a p‖ := by
  unfold rotC; rw [norm_mul, norm_exp_I, mul_one]

/-- The curve `θ ↦ Σ a_p e^{iμθ} δ_p ∈ 𝒜_s`. -/
noncomputable def curveG (a : Idx → ℂ) (θ : ℝ) : S s := ∑' p : Idx, (rotC a θ p) • (delta p : S s)

theorem summable_curve (a : Idx → ℂ) (ha : Summable fun p : Idx => ‖a p‖ * wt s 0 p) (θ : ℝ) :
    Summable fun p : Idx => (rotC a θ p) • (delta p : S s) :=
  Summable.of_norm (by
    refine ha.congr fun p => ?_
    rw [norm_smul, norm_delta, norm_rotC, wt_s_apply])

theorem coef_curveG (a : Idx → ℂ) (ha : Summable fun p : Idx => ‖a p‖ * wt s 0 p) (θ : ℝ) (q : Idx) :
    Alg.coef q (curveG a θ : S s) = rotC a θ q := by
  unfold curveG
  rw [(Alg.coef q).map_tsum (summable_curve a ha θ)]
  simp only [map_smul, coef_delta, smul_eq_mul, mul_ite, mul_one, mul_zero]
  rw [tsum_eq_single q]
  · simp
  · intro p hp
    simp [hp]

theorem contDiff_rotC (a : Idx → ℂ) (p : Idx) : ContDiff ℝ C∞ (fun θ : ℝ => rotC a θ p) := by
  unfold rotC
  exact contDiff_const.mul (contDiff_cexp_real _)

theorem norm_iteratedFDeriv_rotC (a : Idx → ℂ) (p : Idx) (n : ℕ) (θ : ℝ) :
    ‖iteratedFDeriv ℝ n (fun θ : ℝ => rotC a θ p) θ‖ ≤ ‖a p‖ * (1 + |(p.2 : ℝ)|) ^ n := by
  have hform : (fun θ : ℝ => rotC a θ p) = fun θ : ℝ => a p * Complex.exp ((Complex.I * (p.2 : ℂ)) * (θ : ℂ)) := by
    funext θ; unfold rotC; ring_nf
  rw [hform, norm_iteratedFDeriv_eq_norm_iteratedDeriv,
    iteratedDeriv_const_mul _ ((contDiff_cexp_real _).contDiffAt.of_le (by exact_mod_cast (le_top : (n : ℕ∞) ≤ ⊤))),
    iteratedDeriv_cexp_real]
  simp only [norm_mul, norm_pow, Complex.norm_I, one_mul, Complex.norm_intCast, norm_cexp_I_mul, mul_one]
  have h1 : |(p.2 : ℝ)| ^ n ≤ (1 + |(p.2 : ℝ)|) ^ n := pow_le_pow_left₀ (abs_nonneg _) (by linarith) n
  exact mul_le_mul_of_nonneg_left h1 (norm_nonneg _)

/-- **The curve `θ ↦ Σ a_p e^{iμθ} δ_p` is `C^N`** when `Σ |a_p| s^j (1+|μ|)^k < ∞` for every `k ≤ N` (`N = ⊤`: `C^∞`). -/
theorem contDiff_curveG_N (a : Idx → ℂ) (N : ℕ∞) (ha : ∀ k : ℕ, (k : ℕ∞) ≤ N → Summable fun p : Idx => ‖a p‖ * wt s k p) :
    ContDiff ℝ N (curveG a : ℝ → S s) := by
  have hL : ∀ p : Idx, ∃ L : ℂ →L[ℝ] S s, (∀ z, L z = z • (delta p : S s)) ∧ ‖L‖ ≤ s ^ p.1 := fun p => by
    refine ⟨((1 : ℂ →L[ℂ] ℂ).smulRight (delta p : S s)).restrictScalars ℝ, fun z => by simp, ?_⟩
    refine ContinuousLinearMap.opNorm_le_bound _ (pow_nonneg (Fact.out : 0 < s).le _) fun z => ?_
    simp [norm_smul, norm_delta, mul_comm]
  choose L hL1 hL2 using hL
  have hle : ((N : ℕ∞) : WithTop ℕ∞) ≤ C∞ := by exact_mod_cast le_top
  have hfun : ∀ p : Idx, (fun θ : ℝ => (rotC a θ p) • (delta p : S s)) = (L p) ∘ (fun θ : ℝ => rotC a θ p) := fun p => by
    funext θ; simp [hL1]
  refine contDiff_tsum (v := fun n p => ‖a p‖ * wt s n p) (fun p => ?_) ha (fun n p θ hn => ?_)
  · rw [hfun p]
    exact (L p).contDiff.comp ((contDiff_rotC a p).of_le hle)
  · rw [hfun p]
    have hn' : ((n : ℕ) : WithTop ℕ∞) ≤ ((N : ℕ∞) : WithTop ℕ∞) := by exact_mod_cast hn
    refine ((L p).norm_iteratedFDeriv_comp_left (((contDiff_rotC a p).of_le hle).contDiffAt) hn').trans ?_
    calc ‖L p‖ * ‖iteratedFDeriv ℝ n (fun θ : ℝ => rotC a θ p) θ‖ ≤ s ^ p.1 * (‖a p‖ * (1 + |(p.2 : ℝ)|) ^ n) :=
          mul_le_mul (hL2 p) (norm_iteratedFDeriv_rotC a p n θ) (norm_nonneg _) (pow_nonneg (Fact.out : 0 < s).le _)
      _ = ‖a p‖ * wt s n p := by simp only [wt_apply]; ring

/-- **The curve `θ ↦ Σ a_p e^{iμθ} δ_p` is `C^∞`** when `Σ |a_p| s^j (1+|μ|)^k < ∞` for every `k`. -/
theorem contDiff_curveG (a : Idx → ℂ) (ha : ∀ k : ℕ, Summable fun p : Idx => ‖a p‖ * wt s k p) :
    ContDiff ℝ C∞ (curveG a : ℝ → S s) :=
  contDiff_curveG_N a ⊤ fun k _ => ha k

end Curve

section Final

variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]

/-- **The series is `C^∞` in `(u, θ)` on `|u| < s`.** `a` is a coefficient family with `Σ |a_p| s^j (1+|μ|)^k < ∞` for all `k`. -/
theorem contDiffOn_series (a : Idx → ℂ) (ha : ∀ k : ℕ, Summable fun p : Idx => ‖a p‖ * wt s k p) :
    ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => ∑' p : Idx, a p * chi (q.1 : ℂ) q.2 p) {q : ℝ × ℝ | |q.1| < s} := by
  have hs : 0 < s := Fact.out
  have h1 : ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => ∑' n, q.1 ^ n • (lamR n : S s →L[ℝ] ℂ)) {q : ℝ × ℝ | |q.1| < s} :=
    contDiffOn_dual.comp contDiff_fst.contDiffOn (fun q hq => by simpa [mem_ball_zero_iff] using hq)
  have h2 : ContDiff ℝ C∞ (fun q : ℝ × ℝ => (curveG a q.2 : S s)) := (contDiff_curveG a ha).comp contDiff_snd
  have h3 := h1.clm_apply h2.contDiffOn
  refine h3.congr fun q hq => ?_
  have hq' : q.1 ∈ ball (0 : ℝ) s := by simpa [mem_ball_zero_iff] using hq
  rw [dual_series_apply hq']
  refine tsum_congr fun p => ?_
  rw [coef_curveG a (ha 0 |>.congr fun p => by simp [wt_apply]) q.2 p]
  unfold rotC chi
  ring

/-- **`evT` is `C^∞` in `(u, θ)` on `|u| < s`** when `Y` has every weight at radius `s`. -/
theorem contDiffOn_evT {f : S ρ} (hf : ∀ k : ℕ, WFin s k f) :
    ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => evT (q.1 : ℂ) q.2 f) {q : ℝ × ℝ | |q.1| < s} :=
  contDiffOn_series (s := s) (fun p => Alg.coef p f) hf

theorem contDiffOn_evT_re {f : S ρ} (hf : ∀ k : ℕ, WFin s k f) :
    ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s} :=
  Complex.reCLM.contDiff.comp_contDiffOn (contDiffOn_evT hf)

end Final

section Solution

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The solution of a zero is `C^∞` in `(u, θ)` for `|u| < s < ρ`**, `y, E, c, z, cz` (the real parts; the imaginary parts vanish
by `RealSolution`). At `e > 0` this needs `EfixReg` (the regularity of the field `E`, proved from `q < 1` in `NKEfixIFT.lean`,
`smooth_realSolution_q`); at `e = 0` (`smooth_realSolution_inf`) nothing. -/
theorem smooth_realSolution {e : ℝ} (he : 0 ≤ e) {x : EOdd ρ} (h : RealSolution ρ e x)
    (hz : Fodd ρ e (parityPres e) x = 0) (hE : ∀ (ω : ℝ) (Y : S ρ), ω ≠ 0 → thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) → EfixReg e (ω : ℂ) Y) :
    ∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
      ∀ f ∈ ({Y, Efix ρ e (ω : ℂ) Y, cOf ρ (Efix ρ e (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y),
        Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)} : Set (S ρ)),
        (∀ k : ℕ, WFin s k f) ∧ ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s} := by
  obtain ⟨ω, Y, E, hω, hx, -⟩ := h
  refine ⟨ω, Y, hω, hx, fun s hs hsρ f hf => ?_⟩
  have hF1 : (Fmap ρ e (Y, (ω : ℂ))).1 = 0 := by
    have h1 : (Fx ρ e (x : XP ρ)) = 0 := congrArg Subtype.val hz
    have h2 : thetaX ρ (Fx ρ e (x : XP ρ)) = Fmap ρ e (thetaX ρ (x : XP ρ)) := by simp [Fx]
    rw [h1, map_zero, hx] at h2
    simpa using congrArg Prod.fst h2.symm
  have : Fact (0 < s) := ⟨hs⟩
  have hall : ∀ k : ℕ, WFin s k f := fun k => by
    have hk := regFields_of_zero he hω hF1 (hE ω Y hω hx) hs hsρ k
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hf
    rcases hf with rfl | rfl | rfl | rfl | rfl
    exacts [hk.1, hk.2.1, hk.2.2.1, hk.2.2.2.1, hk.2.2.2.2]
  exact ⟨hall, contDiffOn_evT_re hall⟩

/-- **At `D = ∞` the solution is `C^∞` in `(u, θ)`**, no hypothesis (`EfixReg` holds at `e = 0`). -/
theorem smooth_realSolution_inf {x : EOdd ρ} (h : RealSolution ρ 0 x) (hz : Fodd ρ 0 (parityPres 0) x = 0) :
    ∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
      ∀ f ∈ ({Y, Efix ρ 0 (ω : ℂ) Y, cOf ρ (Efix ρ 0 (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y),
        Gof ρ (ω : ℂ) Y (Efix ρ 0 (ω : ℂ) Y)} : Set (S ρ)),
        (∀ k : ℕ, WFin s k f) ∧ ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s} :=
  smooth_realSolution le_rfl h hz (fun _ _ _ _ => efixReg_zero _ _)

end Solution

end DSS.NKAlgebra
