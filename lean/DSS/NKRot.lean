import DSS.NKSmoothJoint

/-!
# The rotation `θ ↦ θ + t` on the algebra (proof/A_all.md §6; proof/FORMAL.md row 73; #1329)

`rotS t : S s →+* S s` multiplies the coefficient `(j, μ)` by `e^{iμt}`. It is a ring homomorphism and an isometry of every weighted
algebra, it commutes with `∫`, `B(ω)`, `A_e(ω)`, `H`, `u·`, `exp`, and so with `Φ` (`rotS_Phi`): `Φ(E; Y)` rotated is
`Φ(E rotated; Y rotated)`.

* `coef_rotS`: `coef p (rotS t f) = e^{iμt} coef p f`; `norm_rotS`.
* `rotS_Phi`: the equivariance of `Φ`.
* `contDiff_rotS`: if `f` has `WFin s k`, then `t ↦ rotS t f` is `C^k` as a curve in `𝒜_s` (`k = 0`: continuous, for every `f`);
  conversely (`wfin_of_contDiff`) a `C^k` curve gives `WFin s k` (for the `|μ|^k` part).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Filter Topology UniformSpace

section Rot

variable {s : ℝ} [Fact (0 < s)]

/-- The character `(j, μ) ↦ e^{iμt}`. -/
noncomputable def chr (t : ℝ) (p : Idx) : ℂ := Complex.exp (Complex.I * (p.2 : ℂ) * (t : ℂ))

theorem chr_add (t : ℝ) (p q : Idx) : chr t (p + q) = chr t p * chr t q := by
  unfold chr
  simp only [Prod.snd_add, Int.cast_add]
  rw [show Complex.I * ((p.2 : ℂ) + (q.2 : ℂ)) * (t : ℂ) =
    Complex.I * (p.2 : ℂ) * (t : ℂ) + Complex.I * (q.2 : ℂ) * (t : ℂ) by ring, Complex.exp_add]

theorem chr_zero (t : ℝ) : chr t 0 = 1 := by simp [chr]

theorem norm_chr (t : ℝ) (p : Idx) : ‖chr t p‖ = 1 := norm_exp_I p.2 t

theorem chr_ne_zero (t : ℝ) (p : Idx) : chr t p ≠ 0 := Complex.exp_ne_zero _

theorem chr_succ (t : ℝ) (j : ℕ) (μ : ℤ) : chr t (j + 1, μ) = chr t (j, μ) := rfl

namespace Fin1

/-- The rotation of finitely supported families. -/
noncomputable def rot (t : ℝ) (f : Fin1 (wt s 0)) : Fin1 (wt s 0) :=
  mk (Finsupp.onFinset f.cf.support (fun p => chr t p * f.cf p) (fun p hp => by
    simpa [Finsupp.mem_support_iff] using right_ne_zero_of_mul hp))

@[simp] theorem cf_rot (t : ℝ) (f : Fin1 (wt s 0)) (q : Idx) : (rot t f).cf q = chr t q * f.cf q := rfl

theorem rot_single (t : ℝ) (p : Idx) (a : ℂ) : rot t (single p a : Fin1 (wt s 0)) = single p (chr t p * a) := by
  refine ext fun q => ?_
  rw [cf_rot, cf_single, cf_single, Finsupp.single_apply, Finsupp.single_apply]
  by_cases h : p = q
  · subst h; simp
  · simp [h]

theorem rot_add (t : ℝ) (f g : Fin1 (wt s 0)) : rot t (f + g) = rot t f + rot t g := by
  refine ext fun q => ?_
  simp [mul_add]

theorem rot_zero (t : ℝ) : rot t (0 : Fin1 (wt s 0)) = 0 := by
  refine ext fun q => ?_
  simp

theorem rot_one (t : ℝ) : rot t (1 : Fin1 (wt s 0)) = 1 := by
  rw [one_eq, rot_single, chr_zero]; simp

theorem rot_mul (t : ℝ) (a b : Fin1 (wt s 0)) : rot t (a * b) = rot t a * rot t b := by
  refine induction_linear (motive := fun a => rot t (a * b) = rot t a * rot t b) a ?_ ?_ ?_
  · simp [rot_zero]
  · intro a₁ a₂ h₁ h₂; rw [add_mul, rot_add, h₁, h₂, rot_add, add_mul]
  · intro p x
    refine induction_linear (motive := fun b => rot t (single p x * b) = rot t (single p x) * rot t b) b ?_ ?_ ?_
    · simp [rot_zero]
    · intro b₁ b₂ h₁ h₂; rw [mul_add, rot_add, h₁, h₂, rot_add, mul_add]
    · intro q y
      rw [single_mul_single, rot_single, rot_single, rot_single, single_mul_single, chr_add]
      congr 1
      ring

theorem norm_rot (t : ℝ) (f : Fin1 (wt s 0)) : ‖rot t f‖ = ‖f‖ := by
  classical
  rw [norm_eq_sum (rot t f) f.cf.support (fun q hq => by
    simp only [Finsupp.mem_support_iff, cf_rot] at hq ⊢
    exact right_ne_zero_of_mul hq), norm_eq_sum f f.cf.support subset_rfl]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [cf_rot, norm_mul, norm_chr, one_mul]

end Fin1

/-- The rotation of finitely supported families, as a ring homomorphism. -/
noncomputable def rotRH (t : ℝ) : Fin1 (wt s 0) →+* Fin1 (wt s 0) where
  toFun := Fin1.rot t
  map_one' := Fin1.rot_one t
  map_mul' := Fin1.rot_mul t
  map_zero' := Fin1.rot_zero t
  map_add' := Fin1.rot_add t

theorem continuous_rotRH (t : ℝ) : Continuous (rotRH (s := s) t) := by
  refine continuous_of_continuousAt_zero (rotRH (s := s) t).toAddMonoidHom ?_
  rw [ContinuousAt, map_zero, tendsto_iff_norm_sub_tendsto_zero]
  simpa [rotRH, Fin1.norm_rot] using tendsto_norm_zero

/-- **The rotation `θ ↦ θ + t`**: a ring homomorphism of the algebra. -/
noncomputable def rotS (t : ℝ) : S s →+* S s := Completion.mapRingHom (rotRH t) (continuous_rotRH t)

theorem rotS_coe (t : ℝ) (g : Fin1 (wt s 0)) : rotS t (g : S s) = ((Fin1.rot t g : Fin1 (wt s 0)) : S s) :=
  Completion.mapRingHom_coe (continuous_rotRH t) g

theorem continuous_rotS (t : ℝ) : Continuous (rotS (s := s) t) := Completion.continuous_map

theorem coef_rotS (t : ℝ) (f : S s) (p : Idx) : Alg.coef p (rotS t f) = chr t p * Alg.coef p f := by
  refine Alg.induction_on (motive := fun f => Alg.coef p (rotS t f) = chr t p * Alg.coef p f) ?_ f fun g => ?_
  · exact isClosed_eq ((Alg.coef p).continuous.comp (continuous_rotS t)) (continuous_const.mul (Alg.coef p).continuous)
  · rw [rotS_coe, Alg.coef_coe, Alg.coef_coe, Fin1.cf_rot]

theorem rotS_zero (f : S s) : rotS 0 f = f := Alg.ext_coef fun p => by simp [coef_rotS, chr]

theorem rotS_add (t u : ℝ) (f : S s) : rotS t (rotS u f) = rotS (t + u) f :=
  Alg.ext_coef fun p => by
    simp only [coef_rotS, chr]
    rw [← mul_assoc, ← Complex.exp_add]
    congr 2
    push_cast; ring

theorem norm_rotS (t : ℝ) (f : S s) : ‖rotS t f‖ = ‖f‖ := by
  refine Alg.induction_on (motive := fun f => ‖rotS t f‖ = ‖f‖) ?_ f fun g => ?_
  · exact isClosed_eq (continuous_norm.comp (continuous_rotS t)) continuous_norm
  · rw [rotS_coe, Alg.norm_ofFin, Alg.norm_ofFin, Fin1.norm_rot]

theorem rotS_smul (t : ℝ) (a : ℂ) (f : S s) : rotS t (a • f) = a • rotS t f :=
  Alg.ext_coef fun p => by simp [coef_rotS]; ring

theorem rotS_integ (t : ℝ) (f : S s) : rotS t (integ s 0 f) = integ s 0 (rotS t f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_rotS, coef_integ_zero, coef_integ_zero]; simp
  · rw [coef_rotS, coef_integ, coef_integ, coef_rotS, chr_succ]; ring

theorem rotS_Bop (t : ℝ) {ω : ℂ} (hω : ω.re ≠ 0) (f : S s) : rotS t (Bop s 0 ω f) = Bop s 0 ω (rotS t f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_rotS, coef_Bop s 0 ω hω, coef_Bop s 0 ω hω, coef_rotS, chr_succ]; ring

theorem rotS_Hop (t : ℝ) {e : ℝ} (he : 0 ≤ e ∧ e < 1) (f : S s) : rotS t (Hop s 0 e f) = Hop s 0 e (rotS t f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_rotS, coef_Hop s 0 e he, coef_Hop s 0 e he, coef_rotS]; ring

theorem rotS_exp (t : ℝ) (a : S s) : rotS t (NormedSpace.exp a) = NormedSpace.exp (rotS t a) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (rotS t) (continuous_rotS t) a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S s)).symm ▸ edist_lt_top _ _)

theorem rotS_uEl (t : ℝ) : rotS t (uEl s) = uEl s := by
  unfold uEl
  rw [rotS_coe, Fin1.rot_single]
  simp [chr]

theorem rotS_cOf (t : ℝ) (E : S s) : rotS t (cOf s E) = cOf s (rotS t E) := by
  unfold cOf
  rw [rotS_exp, rotS_smul, rotS_integ]

theorem rotS_Wof (t : ℝ) (Y E : S s) : rotS t (Wof s Y E) = Wof s (rotS t Y) (rotS t E) := by
  unfold Wof; rw [map_mul, rotS_cOf]

theorem rotS_Zof (t : ℝ) {ω : ℂ} (hω : ω.re ≠ 0) (Y E : S s) : rotS t (Zof s ω Y E) = Zof s ω (rotS t Y) (rotS t E) := by
  unfold Zof; rw [rotS_Bop t hω, rotS_Wof]

theorem rotS_Pof (t : ℝ) {ω : ℂ} (hω : ω.re ≠ 0) (e : ℝ) (Y E : S s) :
    rotS t (Pof s e ω Y E) = Pof s e ω (rotS t Y) (rotS t E) := by
  unfold Pof
  rw [rotS_smul, map_add, map_mul, rotS_smul, map_mul, map_mul, rotS_uEl, rotS_Zof t hω]

/-- **`Φ` commutes with the rotation.** -/
theorem rotS_Phi (t : ℝ) {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℂ} (hω : ω.re ≠ 0) (Y E : S s) :
    rotS t (Phi s e ω Y E) = Phi s e ω (rotS t Y) (rotS t E) := by
  unfold Phi
  rw [rotS_Hop t he, map_add, rotS_smul, map_mul, rotS_uEl, map_mul, map_sub, rotS_Pof t hω]

end Rot

section Curve

variable {s : ℝ} [Fact (0 < s)]

theorem rotS_eq_curveG (f : S s) (t : ℝ) : rotS t f = curveG (fun p => Alg.coef p f) t :=
  Alg.ext_coef fun q => by
    rw [coef_rotS, coef_curveG _ (Alg.summable_coef f) t q]
    unfold rotC chr
    ring

/-- **`t ↦ rotS t f` is `C^N` when `f` has `WFin s k` for `k ≤ N`** (`N = 0`: continuous, for every `f`). -/
theorem contDiff_rotS_curve (f : S s) (N : ℕ∞) (hf : ∀ k : ℕ, (k : ℕ∞) ≤ N → WFin s k f) :
    ContDiff ℝ N (fun t : ℝ => rotS t f) := by
  have : (fun t : ℝ => rotS t f) = curveG (fun p => Alg.coef p f) := funext (rotS_eq_curveG f)
  rw [this]
  exact contDiff_curveG_N _ N hf

theorem continuous_rotS_curve (f : S s) : Continuous (fun t : ℝ => rotS t f) := by
  have h := contDiff_rotS_curve f 0 (fun k hk => by
    have : k = 0 := Nat.le_zero.1 (by exact_mod_cast hk)
    subst this
    exact Alg.summable_coef f)
  exact h.continuous

/-- **A `C^k` curve `t ↦ rotS t f` at `0` gives the `k`-th moment**: `Σ |f_p| |μ|^k s^j < ∞`. -/
theorem moment_of_contDiffAt (f : S s) {k : ℕ} (hf : ContDiffAt ℝ k (fun t : ℝ => rotS t f) 0) :
    Summable fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| ^ k * wt s 0 p) := by
  set v : S s := iteratedDeriv k (fun t : ℝ => rotS t f) 0 with hv
  have hcoef : ∀ p : Idx, Alg.coef p v = (Complex.I * (p.2 : ℂ)) ^ k * Alg.coef p f := fun p => by
    set c : S s →L[ℝ] ℂ := (Alg.coef p).restrictScalars ℝ with hc
    have h1 : iteratedFDeriv ℝ k (c ∘ (fun t : ℝ => rotS t f)) 0 =
        c.compContinuousMultilinearMap (iteratedFDeriv ℝ k (fun t : ℝ => rotS t f) 0) :=
      ContinuousLinearMap.iteratedFDeriv_comp_left c hf le_rfl
    have h2 : iteratedDeriv k (c ∘ (fun t : ℝ => rotS t f)) 0 = c v := by
      rw [iteratedDeriv_eq_iteratedFDeriv, h1, hv, iteratedDeriv_eq_iteratedFDeriv]
      rfl
    have h3 : (c ∘ (fun t : ℝ => rotS t f)) = fun t : ℝ => Alg.coef p f * Complex.exp ((Complex.I * (p.2 : ℂ)) * (t : ℂ)) := by
      funext t
      simp only [hc, Function.comp, ContinuousLinearMap.coe_restrictScalars', coef_rotS, chr]
      ring_nf
    rw [h3, iteratedDeriv_const_mul _ ((contDiff_cexp_real _).contDiffAt.of_le (by exact_mod_cast le_top)),
      iteratedDeriv_cexp_real] at h2
    have h4 : c v = Alg.coef p v := rfl
    rw [← h4, ← h2]
    simp
    ring
  refine (Alg.summable_coef v).congr fun p => ?_
  rw [hcoef p, norm_mul, norm_pow, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast]
  ring

theorem one_add_pow_le (x : ℝ) (hx : 0 ≤ x) (k : ℕ) : (1 + x) ^ k ≤ 2 ^ k * (1 + x ^ k) := by
  rcases le_total x 1 with h | h
  · calc (1 + x) ^ k ≤ 2 ^ k := pow_le_pow_left₀ (by linarith) (by linarith) k
      _ ≤ 2 ^ k * (1 + x ^ k) := le_mul_of_one_le_right (by positivity) (by linarith [pow_nonneg hx k])
  · calc (1 + x) ^ k ≤ (2 * x) ^ k := pow_le_pow_left₀ (by linarith) (by linarith) k
      _ = 2 ^ k * x ^ k := mul_pow _ _ _
      _ ≤ 2 ^ k * (1 + x ^ k) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)

/-- **`WFin s k` from the weights `0` and the moment `|μ|^k`.** -/
theorem wfin_of_moment {f : S s} {k : ℕ} (hk : Summable fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| ^ k * wt s 0 p)) :
    WFin s k f := by
  have h0 := Alg.summable_coef f
  have hs := (h0.add hk).mul_left (2 ^ k)
  refine Summable.of_nonneg_of_le (fun p => ?_) (fun p => ?_) hs
  · have := (Weight.pos (w := wt s k) p); positivity
  · simp only [wt_apply, pow_zero, mul_one]
    have hp : 0 ≤ s ^ p.1 := pow_nonneg (Fact.out : 0 < s).le _
    have := one_add_pow_le |(p.2 : ℝ)| (abs_nonneg _) k
    nlinarith [norm_nonneg (Alg.coef p f), mul_le_mul_of_nonneg_left this (mul_nonneg (norm_nonneg (Alg.coef p f)) hp)]

end Curve

end DSS.NKAlgebra
